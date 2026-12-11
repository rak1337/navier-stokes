//! Flux the `racecar` inlet delivers, with the inlet density pinned at 1 or floating with the
//! interior. The pinned inlet passes 0.99 of the flux even at 39% blockage; the floating one
//! makes the channel a quarter-wave resonator, and its flux swings with the mode
//! (docs/verification.md §11).
//!
//! cargo run --release --example racecar_inlet            (default 10% blockage)
//! SIZE=0.8 cargo run --release --example racecar_inlet   (39% blockage)
// Casts from `Real` are needed with the `f64` feature; they are no-ops in the f32 build.
#![allow(clippy::unnecessary_cast)]
use navier_stokes::lattice::{CY, Q};
use navier_stokes::scenarios::{build, Params};

fn main() {
    let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|s| s.parse().ok()).unwrap_or(d);
    let size = env("SIZE", 0.2);
    let detail = env("DETAIL", 0.667);
    let flows = env("FLOWS", 6.0);
    for floating in [false, true] {
        let p = Params { size: Some(size), detail: Some(detail), les: Some(0.17 * detail), ..Default::default() };
        let mut sim = build("racecar", &p).unwrap();
        sim.lbm.inlet_local_density = floating;
        let (nx, ny) = (sim.lbm.nx, sim.lbm.ny);
        let u = sim.u_ref as f64;
        let through = (sim.l_ref as f64 / u).round() as usize;
        // Rows clear of the inlet sponge, upstream of the nose and far downstream.
        let rows = [ny / 8, ny - ny / 8];
        let flux = |sim: &navier_stokes::sim::Sim, y: usize| -> f64 {
            let mut s = 0.0;
            for x in 0..nx {
                if sim.lbm.is_solid(x, y) {
                    continue;
                }
                let f = sim.lbm.populations(x, y);
                s += (0..Q).map(|i| f[i] as f64 * CY[i] as f64).sum::<f64>();
            }
            s / (nx as f64 * u)
        };
        print!("{} inlet, size {size}, {nx}x{ny}:", if floating { "floating" } else { "pinned  " });
        for k in 1..=(flows as usize) {
            for _ in 0..through {
                sim.step();
            }
            print!("  t={k} [{:.3} {:.3}]", flux(&sim, rows[0]), flux(&sim, rows[1]));
        }
        println!();
    }
}
