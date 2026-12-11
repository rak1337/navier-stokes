//! Plane Couette flow beside an edge wall moving at U, started at the exact profile plus 1%
//! noise, for each collision. Prints the largest deviation from the exact profile, in units of
//! U, after `steps` steps. Reproduces the known issue of the regularized collision near τ = ½.
//!
//!     cargo run --release --example moving_wall_rbgk -- [nu] [steps]
// Casts from `Real` are needed with the `f64` feature; they are no-ops in the f32 build.
#![allow(clippy::unnecessary_cast)]
use navier_stokes::lbm::{Boundary, Collision, Edges, Lbm};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let nus: Vec<f64> = match args.get(1) {
        Some(s) => s.split(',').map(|v| v.parse().unwrap()).collect(),
        None => vec![0.0015, 0.003, 0.006, 0.02],
    };
    let steps: usize = args.get(2).map_or(500, |s| s.parse().unwrap());
    let (nx, ny, u) = (64usize, 32usize, 0.05f64);
    println!("{:>8} {:>8} {:>12} {:>12} {:>12}", "nu", "tau", "bgk", "rbgk", "trt");
    for &nu in &nus {
        let mut row = format!("{nu:>8} {:>8.4}", 3.0 * nu + 0.5);
        for col in ["bgk", "rbgk", "trt"] {
            let e = Edges {
                left: Boundary::Periodic,
                right: Boundary::Periodic,
                top: Boundary::Wall,
                bottom: Boundary::MovingWall { ux: u as _, uy: 0.0 },
            };
            let mut s = Lbm::new(nx, ny, nu as _, e);
            s.collision = Collision::parse(col).unwrap();
            let mut seed = 12345u64;
            let mut rnd = || {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                ((seed >> 33) as f64 / (1u64 << 31) as f64) - 0.5
            };
            let exact = |y: usize| u * (y as f64 + 0.5) / ny as f64;
            s.init(|_, y| (1.0, (exact(y) + 0.02 * u * rnd()) as _, (0.02 * u * rnd()) as _));
            for _ in 0..steps {
                s.step();
            }
            let mut err = 0.0f64;
            for y in 0..ny {
                for x in 0..nx {
                    let k = s.idx(x, y);
                    let d = ((s.ux[k] as f64 - exact(y)).powi(2) + (s.uy[k] as f64).powi(2)).sqrt();
                    err = err.max(if d.is_finite() { d } else { f64::INFINITY });
                }
            }
            row += &format!(" {:>12.3e}", err / u);
        }
        println!("{row}");
    }
}
