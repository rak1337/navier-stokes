//! Growth factor per step of the least-damped mode of the linearised step, about uniform flow
//! at U between two edge walls sliding at U (periodic in x), by power iteration on two steps.
//! Uniform flow at the wall speed is an exact steady state of every collision, so a factor
//! above 1 is an instability. With `PERIODIC=1` the walls are replaced by a periodic box.
//! `SHOW=1` prints the mode's density and momentum per cell. Use the f64 build:
//!
//!     cargo run --release --no-default-features --features f64 --example moving_wall_spectrum -- <nu> <U> <collision> [nx] [ny]
// Casts from `Real` are needed with the `f64` feature; they are no-ops in the f32 build.
#![allow(clippy::unnecessary_cast)]
use navier_stokes::lattice::{CXR, CYR, Q};
use navier_stokes::lbm::{Boundary, Collision, Edges, Lbm};

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let nu: f64 = a[1].parse().unwrap();
    let u: f64 = a[2].parse().unwrap();
    let col = &a[3];
    let nx: usize = a.get(4).map_or(4, |v| v.parse().unwrap());
    let ny: usize = a.get(5).map_or(8, |v| v.parse().unwrap());
    let mw = Boundary::MovingWall { ux: u as _, uy: 0.0 };
    let e = if std::env::var("PERIODIC").is_ok() {
        Edges::periodic()
    } else {
        Edges { left: Boundary::Periodic, right: Boundary::Periodic, top: mw, bottom: mw }
    };
    let mut s = Lbm::new(nx, ny, nu as _, e);
    s.collision = Collision::parse(col).unwrap();
    s.init(|_, _| (1.0, u as _, 0.0));
    s.step();
    let base = s.state();
    let n = base.len();
    let mut seed = 7u64;
    let mut v: Vec<f64> = (0..n)
        .map(|_| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            ((seed >> 33) as f64) / 2f64.powi(31) - 0.5
        })
        .collect();
    let eps = 1e-7;
    let mut growth = 0.0;
    for _ in 0..4000 {
        let nrm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        let st: Vec<f64> = base.iter().zip(&v).map(|(b, d)| b + eps * d / nrm).collect();
        s.set_state(&st);
        s.step();
        s.step();
        v = s.state().iter().zip(&base).map(|(o, b)| (o - b) / eps).collect();
        growth = v.iter().map(|x| x * x).sum::<f64>().sqrt();
    }
    println!("{col} nu={nu} U={u} {nx}x{ny}: growth per step {:.6}", growth.sqrt());
    if std::env::var("SHOW").is_ok() {
        let nrm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        for y in 0..ny {
            let mut line = format!("y={y:2}");
            for x in 0..nx {
                let g = &v[(y * nx + x) * Q..(y * nx + x + 1) * Q];
                let rho: f64 = g.iter().sum();
                let mx: f64 = (0..Q).map(|i| CXR[i] as f64 * g[i]).sum();
                let my: f64 = (0..Q).map(|i| CYR[i] as f64 * g[i]).sum();
                line += &format!(" [{:+.2} {:+.2} {:+.2}]", rho / nrm, mx / nrm, my / nrm);
            }
            println!("{line}");
        }
    }
}
