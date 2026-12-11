//! Rayleigh–Bénard convection against Clever & Busse (1974): steady 2D rolls at Pr = 0.71 and
//! wavenumber α = 3.117 (one roll pair in a periodic box of width 2π/α = 2.016 H). Prints, for
//! each grid, the Nusselt number over the end of the run two ways: the solver's volume average
//! 1 + ⟨w T⟩ H/(κ ΔT), with its mean, standard deviation and range, and the conduction through
//! the two plates.
//!
//!     cargo run --release --example rb_clever_busse -- <Ra> <rows,rows,..> [free-fall times]
//!
//! Environment: COLLISION (default rbgk); ASPECT, a box width in layer heights instead of 2π/α
//! (4 is the `rayleigh-benard` scenario's default); STEPS, a step count instead of free-fall
//! times; WINDOW, the fraction of the run averaged (default 0.25, the last quarter); U, the
//! free-fall velocity in lattice units (default 0.05).
// Casts from `Real` are needed with the `f64` feature; they are no-ops in the f32 build.
#![allow(clippy::unnecessary_cast)]
use navier_stokes::scenarios::{rayleigh_benard, Params};

fn env<T: std::str::FromStr>(k: &str) -> Option<T> {
    std::env::var(k).ok().and_then(|s| s.parse().ok())
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let ra: f64 = a.get(1).map_or(5e4, |s| s.parse().unwrap());
    let rows: Vec<usize> = a.get(2).map_or("32,64,128".into(), |s| s.clone()).split(',').map(|v| v.parse().unwrap()).collect();
    let t_ff: f64 = a.get(3).map_or(300.0, |s| s.parse().unwrap());
    let col = std::env::var("COLLISION").unwrap_or_else(|_| "rbgk".into());
    let aspect: f64 = env("ASPECT").unwrap_or(2.0 * std::f64::consts::PI / 3.117);
    let window: f64 = env("WINDOW").unwrap_or(0.25);
    let uff: f64 = env("U").unwrap_or(0.05);
    for &ny in &rows {
        let h = ny as f64; // the plates are the walls at y = -1/2 and ny - 1/2
        let nx = (aspect * h).round() as usize;
        let p = Params { ny: Some(ny), nx: Some(nx), ra: Some(ra), pr: Some(0.71), u: Some(uff), ..Default::default() };
        let mut s = rayleigh_benard(&p);
        s.lbm.collision = navier_stokes::lbm::Collision::parse(&col).unwrap();
        let steps: u64 = env("STEPS").unwrap_or((t_ff * h / uff) as u64);
        let from = steps - (window * steps as f64) as u64;
        let t0 = std::time::Instant::now();
        let (mut vol, mut plate) = (Vec::new(), Vec::new());
        for k in 0..steps {
            s.step();
            if k >= from && k % 50 == 0 {
                vol.push(s.nusselt().unwrap());
                plate.push(plates(&s, nx, ny));
            }
        }
        let n = vol.len() as f64;
        let mean = vol.iter().sum::<f64>() / n;
        let sd = (vol.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / n).sqrt();
        let (lo, hi) = vol.iter().fold((f64::MAX, f64::MIN), |(l, h), &v| (l.min(v), h.max(v)));
        let pm = plate.iter().sum::<f64>() / n;
        println!(
            "Ra={ra:.0e} {col} u={uff} {nx}x{ny} steps={steps} Nu={mean:.4} sd {sd:.4} (min {lo:.4}, max {hi:.4}) plates {pm:.4}  {:.0}s",
            t0.elapsed().as_secs_f64()
        );
    }
}

/// Mean conduction Nusselt number of the two plates. The plate temperatures are held on the walls
/// half a cell outside the edge rows, so the gradient there comes from the wall value and the
/// first two rows: dT/dy at y = −½ is (−8 T_w + 9 T₀ − T₁)/3.
fn plates(s: &navier_stokes::sim::Sim, nx: usize, ny: usize) -> f64 {
    let th = s.thermal.as_ref().unwrap();
    let [t_lo, t_hi] = th.field.wall_y.unwrap();
    let row = |y: usize| (0..nx).map(|x| th.field.c[y * nx + x] as f64).sum::<f64>() / nx as f64;
    let scale = th.height as f64 / (th.delta_t as f64);
    let lo = (-8.0 * t_lo as f64 + 9.0 * row(0) - row(1)) / 3.0;
    let hi = (8.0 * t_hi as f64 - 9.0 * row(ny - 1) + row(ny - 2)) / 3.0;
    0.5 * (lo + hi) * scale
}
