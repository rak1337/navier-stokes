//! WP1: first- and second-order shifts of plain CLI's double λ = −1 in the tilted channel of
//! `perturb::tilted_channel`, against dense spectra.
//! Arguments: n height rise offset tau a (a is the step in target peak speed).
//! cargo run --release --no-default-features --features f64 --target-dir target/f64 --example wp1_channel_shift -- 16 7.3 5 0.3137 0.8 0.005
use navier_stokes::benchmark::Walls;
use navier_stokes::lbm::WallScheme;
use navier_stokes::linalg::{eigenvalues, C64};
use navier_stokes::perturb::*;
use navier_stokes::spectrum::jacobian;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let get = |i: usize, d: f64| args.get(i).map_or(d, |s| s.parse().unwrap());
    let n = get(1, 16.0) as usize;
    let (height, rise, offset, tau, a) = (get(2, 7.3), get(3, 5.0) as usize, get(4, 0.3137), get(5, 0.8), get(6, 0.005));
    let jac = |u: f64| {
        let (mut l, peak) = tilted_channel(n, rise, height, offset, tau, u, Walls::CliDamped);
        l.set_wall_scheme(WallScheme::Cli);
        let (j, d) = jacobian(&l);
        (j, d, peak)
    };
    let us = [0.0, a, -a, 2.0 * a, -2.0 * a];
    let js: Vec<(Vec<f64>, usize, f64)> = us.iter().map(|&u| jac(u)).collect();
    let dim = js[0].1;
    let ratio = js[1].2 / a;
    println!("n={n} height={height} rise={rise} offset={offset} tau={tau} unknowns={dim} peak/target={ratio:.6}");
    let space = eigenspace(&js[0].0, dim, -1.0, 1e-8);
    println!("eigenspace m={} gram_min_pivot={:.3e}", space.right.len(), space.gram_min_pivot);
    let (j1, j2) = expansion([&js[0].0, &js[1].0, &js[2].0, &js[3].0, &js[4].0], a);
    let sh = shift(&js[0].0, &j1, &j2, dim, &space);
    let fmt = |v: &[f64]| v.iter().map(|x| format!("{x:+.6e}")).collect::<Vec<_>>().join(" ");
    println!("M1 (per unit target u) = [{}]  eig {:?}", fmt(&sh.m1), eigenvalues(&sh.m1, sh.m));
    println!("M2 (per u^2) = [{}]  eig {:?}", fmt(&sh.m2), eigenvalues(&sh.m2, sh.m));
    println!("u_target, predicted rates, dense staggered rates (top 2)");
    for u in [0.01, 0.02, 0.04, -0.02] {
        let p = predicted(&space, &sh, u);
        let (j, d, peak) = jac(u);
        let mut e: Vec<C64> = eigenvalues(&j, d).into_iter().filter(|z| z.arg().abs() > 0.9 * std::f64::consts::PI && z.abs() > 0.99).collect();
        e.sort_by(|x, y| y.abs().partial_cmp(&x.abs()).unwrap());
        let ps: Vec<String> = p.iter().map(|z| format!("{:+.5e}", z.abs().ln())).collect();
        let ds: Vec<String> = e.iter().take(2).map(|z| format!("{:+.5e}", z.abs().ln())).collect();
        println!("  {u:+}: peak {peak:.5} predicted [{}] dense [{}]", ps.join(", "), ds.join(", "));
    }
}
