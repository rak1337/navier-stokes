//! WP1, W1.5: does plain CLI grow along a straight wall whose cut fraction varies?
//! cargo run --release --no-default-features --features f64 --target-dir target/f64 --example wp1_tilted -- 16 7.3 0.8
use navier_stokes::benchmark::Walls;
use navier_stokes::lbm::WallScheme;
use navier_stokes::linalg::{eigenvalues, C64};
use navier_stokes::perturb::tilted_channel;
use navier_stokes::spectrum::jacobian;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let n: usize = args.get(1).map_or(16, |s| s.parse().unwrap());
    let height: f64 = args.get(2).map_or(7.3, |s| s.parse().unwrap());
    let tau: f64 = args.get(3).map_or(0.8, |s| s.parse().unwrap());
    let offset: f64 = args.get(5).map_or(0.3137, |s| s.parse().unwrap());
    let rises: Vec<usize> = args.get(4).map_or(vec![0, 5, n], |s| s.split(',').map(|x| x.parse().unwrap()).collect());
    println!("rise,u_target,u_max,unknowns,near_minus1_at_rest,stag_rate,stag_off,rate_over_u2");
    for &rise in &rises {
        for u in [0.0, 0.01, 0.02, 0.04] {
            let (mut l, peak) = tilted_channel(n, rise, height, offset, tau, u, Walls::CliDamped);
            l.set_wall_scheme(WallScheme::Cli);
            let (j, d) = jacobian(&l);
            let e = eigenvalues(&j, d);
            let near = e.iter().filter(|z| (**z + C64::new(1.0, 0.0)).abs() < 1e-8).count();
            let st = e
                .iter()
                .copied()
                .filter(|z| z.arg().abs() > 0.9 * std::f64::consts::PI)
                .max_by(|a, b| a.abs().partial_cmp(&b.abs()).unwrap())
                .unwrap();
            let rate = st.abs().ln();
            println!(
                "{rise},{u},{peak:.6},{d},{near},{rate:.5e},{:.3e},{:.5}",
                std::f64::consts::PI - st.arg().abs(),
                if peak > 0.0 { rate / (peak * peak) } else { f64::NAN }
            );
        }
    }
}
