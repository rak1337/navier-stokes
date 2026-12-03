//! Solver-only throughput: the CPU kernel without rendering or output.
//! cargo run --release --no-default-features --example kernel_bench -- [nx] [ny] [steps] [reps]
//!
//! A channel (inlet, outflow, free-slip sides) with a staircase cylinder, regularized BGK with
//! Smagorinsky LES: the configuration of the default runs. Prints MLUPS per repetition and the
//! median. `CS=<C_s>` sets the Smagorinsky constant (0 disables LES), `BGK=1` selects plain
//! BGK, and `RAYON_NUM_THREADS` the thread count. The printed obstacle force must not change
//! with a kernel optimisation.
use navier_stokes::lbm::{Edges, Lbm};
use std::time::Instant;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let arg = |k: usize, d: usize| a.get(k).map_or(d, |s| s.parse().unwrap());
    let (nx, ny, steps, reps) = (arg(1, 1600), arg(2, 850), arg(3, 400), arg(4, 7));
    let mut lbm = Lbm::new(nx, ny, 0.002, Edges::channel_x(0.05));
    lbm.smagorinsky = std::env::var("CS").map_or(0.17, |s| s.parse().unwrap());
    if std::env::var("BGK").is_ok() { lbm.collision = navier_stokes::lbm::Collision::Bgk; }
    let (cx, cy, r) = (nx as f64 / 4.0, ny as f64 / 2.0, ny as f64 / 10.0);
    let mask = (0..nx * ny)
        .map(|k| {
            let (x, y) = ((k % nx) as f64 + 0.5, (k / nx) as f64 + 0.5);
            (x - cx).hypot(y - cy) < r
        })
        .collect();
    lbm.set_solid_mask(mask);
    for _ in 0..100 {
        lbm.step();
    }
    let mut v = Vec::new();
    for _ in 0..reps {
        let t = Instant::now();
        for _ in 0..steps {
            lbm.step();
        }
        let m = (nx * ny * steps) as f64 / t.elapsed().as_secs_f64() / 1e6;
        print!("{m:.1} ");
        v.push(m);
    }
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    assert!(lbm.is_healthy());
    println!("\nmedian {:.1} MLUPS ({}x{}, {} steps x {} reps), force {:?}", v[reps / 2], nx, ny, steps, reps, lbm.obstacle_force);
}
