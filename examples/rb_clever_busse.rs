//! Rayleigh–Bénard convection against Clever & Busse (1974): steady 2D rolls at Pr = 0.71 and
//! wavenumber α = 3.117 (one roll pair in a periodic box of width 2π/α = 2.016 H). Prints the
//! Nusselt number averaged over the last quarter of the run, and its spread, for each grid.
//!
//!     cargo run --release --example rb_clever_busse -- <Ra> <rows,rows,..> [free-fall times]
use navier_stokes::scenarios::{rayleigh_benard, Params};

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let ra: f64 = a.get(1).map_or(5e4, |s| s.parse().unwrap());
    let rows: Vec<usize> = a.get(2).map_or("32,64,128".into(), |s| s.clone()).split(',').map(|v| v.parse().unwrap()).collect();
    let t_ff: f64 = a.get(3).map_or(300.0, |s| s.parse().unwrap());
    let col = std::env::var("COLLISION").unwrap_or_else(|_| "rbgk".into());
    for &ny in &rows {
        let h = (ny - 1) as f64;
        let nx = (2.0 * std::f64::consts::PI / 3.117 * h).round() as usize;
        let p = Params { ny: Some(ny), nx: Some(nx), ra: Some(ra), pr: Some(0.71), u: Some(0.05), ..Default::default() };
        let mut s = rayleigh_benard(&p);
        s.lbm.collision = navier_stokes::lbm::Collision::parse(&col).unwrap();
        let steps = (t_ff * h / 0.05) as u64;
        let t0 = std::time::Instant::now();
        let mut tail = Vec::new();
        for k in 0..steps {
            s.step();
            if k >= steps * 3 / 4 && k % 50 == 0 {
                tail.push(s.nusselt().unwrap());
            }
        }
        let n = tail.len() as f64;
        let mean = tail.iter().sum::<f64>() / n;
        let (lo, hi) = tail.iter().fold((f64::MAX, f64::MIN), |(l, h), &v| (l.min(v), h.max(v)));
        println!("Ra={ra:.0e} {col} {nx}x{ny} steps={steps} Nu={mean:.4} (min {lo:.4}, max {hi:.4})  {:.0}s", t0.elapsed().as_secs_f64());
    }
}
