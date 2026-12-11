//! WP4: flow through a periodic bed of random disks, for the four curved-wall rules.
//!
//! cargo run --release --no-default-features --features f64 --target-dir target/f64 --example wp4_porous -- <mode> ...
//!
//! run   <phi> <L> <tau> <re> <wall> [k0] [max_steps]   one forced run from rest; prints a CSV row
//! sweep <phi> <L> <tau> <re,re,...> <wall,...> [k0] [max_steps]   the same over a grid
//! hist  <phi> <L> <tau> <re> <wall> [k0] [max_steps]   residual and staggered amplitude per check
//! arnoldi <phi> <L> <tau> <re> [k0] [krylov]   damped-CLI steady state, then plain CLI's
//!       staggered mode about it, and the decay rate of the damped run's slowest transient
//! pack  <phi> [L]                                       the bed: centres, gap, grid porosity
//!
//! The bed is 16 disks, minimum gap r/4, 2000 Monte Carlo sweeps, seed 1. k0 is a k/d² estimate
//! used only to choose the force for a target Re (default 0.0036 at φ = 0.5, 0.03 at φ = 0.7).
use navier_stokes::arnoldi::{staggered_mode, ArnoldiOptions};
use navier_stokes::benchmark::Walls;
use navier_stokes::lbm::{Collision, WallScheme};
use navier_stokes::porous::{drive, force_for, permeability, setup, Drive, Outcome, Pack};

const LAMBDA: f64 = 3.0 / 16.0;

fn wall(s: &str) -> Walls {
    match s {
        "staircase" => Walls::Staircase,
        "bouzidi" => Walls::Bouzidi,
        "cli" => Walls::Cli,
        "cli-damped" => Walls::CliDamped,
        "mguli" => Walls::Mguli,
        "mgdli" => Walls::Mgdli,
        "mgli" => Walls::Mgli,
        _ => panic!("unknown wall rule {s}"),
    }
}

fn pack(phi: f64) -> Pack {
    let seed = std::env::var("NSIM_PACK_SEED").ok().and_then(|s| s.parse().ok()).unwrap_or(1);
    Pack::random(phi, 4, 0.25, 2000, seed)
}

fn default_k0(phi: f64) -> f64 {
    if phi < 0.6 {
        0.0036
    } else {
        0.03
    }
}

fn settings(force: f64, l: usize, tau: f64, max_steps: u64) -> Drive {
    // Viscous time over the box: the ramp is a few diffusion times of a pore.
    let nu = (tau - 0.5) / 3.0;
    let pore = l as f64 / 8.0;
    let ramp = ((pore * pore / nu) as u64).clamp(2000, 200_000) / 2 * 2;
    Drive { force, ramp, tol: 1e-10, max_steps, check: 200 }
}

#[allow(clippy::too_many_arguments)]
fn one(p: &Pack, phi: f64, l: usize, tau: f64, re: f64, w: Walls, k0: f64, max_steps: u64) -> (Outcome, f64, f64) {
    let force = force_for(p, l, tau, re, k0);
    let mut lbm = setup(p, l, w, Collision::Trt { magic: LAMBDA as _ }, tau);
    let d = settings(force, l, tau, max_steps);
    let o = drive(&mut lbm, &d);
    let _ = phi;
    let k = permeability(p, l, tau, force, o.u_s);
    let nu = (tau - 0.5) / 3.0;
    let re_out = o.u_s * p.diameter(l) / nu;
    (o, k, re_out)
}

const HEADER: &str = "phi,L,d,tau,re_target,wall,force,steps,converged,healthy,residual,min_residual,stagger,residual_steps,seed,u_s,u_max,re,k_over_d2,seconds,mlups";

#[allow(clippy::too_many_arguments)]
fn row(phi: f64, l: usize, p: &Pack, tau: f64, re: f64, w: Walls, k0: f64, o: &Outcome, k: f64, re_out: f64) -> String {
    let force = force_for(p, l, tau, re, k0);
    let mlups = (l * l) as f64 * o.steps as f64 / o.seconds / 1e6;
    format!(
        "{phi},{l},{:.3},{tau},{re},{},{force:.6e},{},{},{},{:.3e},{:.3e},{:.3e},{},{:.3e},{:.6e},{:.5},{re_out:.5},{k:.8e},{:.1},{mlups:.1}",
        p.diameter(l),
        w.name(),
        o.steps,
        o.converged,
        o.healthy,
        o.residual,
        o.min_residual,
        o.stagger,
        o.residual_steps.map_or("none".to_string(), |s| s.to_string()),
        o.seed,
        o.u_s,
        o.u_max,
        o.seconds
    )
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let f = |i: usize| -> f64 { a[i].parse().unwrap() };
    let mode = a.get(1).map(String::as_str).unwrap_or("pack");
    match mode {
        "pack" => {
            let phi = f(2);
            let p = pack(phi);
            println!("r = {:.6}, porosity = {:.6}, min gap = {:.4} r", p.r, p.porosity(), p.min_gap());
            for c in &p.centres {
                println!("{:.6},{:.6}", c[0], c[1]);
            }
            if let Some(l) = a.get(3).map(|s| s.parse::<usize>().unwrap()) {
                let inside = p.inside(l);
                let solid = (0..l * l).filter(|&k| inside((k % l) as f64 + 0.5, (k / l) as f64 + 0.5)).count();
                println!("L = {l}: d = {:.2} cells, grid porosity {:.5}", p.diameter(l), 1.0 - solid as f64 / (l * l) as f64);
            }
        }
        "run" | "sweep" | "hist" => {
            let (phi, l, tau) = (f(2), a[3].parse::<usize>().unwrap(), f(4));
            let res: Vec<f64> = a[5].split(',').map(|s| s.parse().unwrap()).collect();
            let walls: Vec<Walls> = a[6].split(',').map(wall).collect();
            let k0 = a.get(7).map_or(default_k0(phi), |s| s.parse().unwrap());
            let max_steps = a.get(8).map_or(2_000_000, |s| s.parse().unwrap());
            let p = pack(phi);
            if mode != "hist" {
                println!("{HEADER}");
            }
            for &re in &res {
                for &w in &walls {
                    let (o, k, re_out) = one(&p, phi, l, tau, re, w, k0, max_steps);
                    if mode == "hist" {
                        println!("step,residual,stagger");
                        for (s, r, g) in &o.history {
                            println!("{s},{r:.4e},{g:.4e}");
                        }
                        println!("# {HEADER}");
                    }
                    println!("{}", row(phi, l, &p, tau, re, w, k0, &o, k, re_out));
                }
            }
        }
        "arnoldi" => {
            let (phi, l, tau, re) = (f(2), a[3].parse::<usize>().unwrap(), f(4), f(5));
            let k0 = a.get(6).map_or(default_k0(phi), |s| s.parse().unwrap());
            let krylov = a.get(7).map_or(200, |s| s.parse().unwrap());
            let p = pack(phi);
            let force = force_for(&p, l, tau, re, k0);
            let mut lbm = setup(&p, l, Walls::CliDamped, Collision::Trt { magic: LAMBDA as _ }, tau);
            let d = Drive { tol: 1e-12, ..settings(force, l, tau, 2_000_000) };
            let o = drive(&mut lbm, &d);
            // Slowest transient of the damped run: the residual's decay per step over the last
            // half of the post-ramp history.
            let tail: Vec<&(u64, f64, f64)> = o.history.iter().filter(|h| h.0 > d.ramp).collect();
            let decay = if tail.len() >= 4 {
                let (a0, a1) = (tail[tail.len() / 2], tail[tail.len() - 1]);
                (a1.1 / a0.1).ln() / (a1.0 - a0.0) as f64
            } else {
                f64::NAN
            };
            let nu = (tau - 0.5) / 3.0;
            eprintln!("damped base: steps {}, residual {:.2e}, re {:.4}, u_max {:.4}", o.steps, o.residual, o.u_s * p.diameter(l) / nu, o.u_max);
            lbm.set_wall_scheme(WallScheme::Cli);
            let m = staggered_mode(&lbm, &ArnoldiOptions { krylov, ..Default::default() });
            println!("phi,L,tau,re,u_max,base_residual,transient_decay,stag_rate,stag_arg_off,mode_residual,matvecs");
            println!(
                "{phi},{l},{tau},{:.5},{:.5},{:.2e},{decay:.4e},{:.5e},{:.3e},{:.2e},{}",
                o.u_s * p.diameter(l) / nu,
                o.u_max,
                o.residual,
                m.lambda.abs().ln(),
                std::f64::consts::PI - m.lambda.arg().abs(),
                m.residual,
                m.matvecs
            );
        }
        _ => panic!("unknown mode {mode}"),
    }
}
