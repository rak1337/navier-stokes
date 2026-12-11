//! Does the Schäfer–Turek 2D-2 inlet, whose density floats with the interior, ring the channel
//! as `racecar`'s did before 0.6.1 (docs/verification.md §11)? Runs 2D-2 with the density
//! floating and pinned at 1 and reports the benchmark values, the inlet flux and the drag's
//! amplitude at the channel's quarter-wave frequency c_s/(4 n_x) and its odd harmonics.
//!
//! cargo run --release --example benchmark_inlet          (D = 20 and 40, Bouzidi walls)
use navier_stokes::benchmark::{coefficients, ramp, setup, Case, Walls};
use navier_stokes::lattice::{CX, Q};

/// Amplitude of the component at frequency f (cycles per sample), by a single DFT bin.
fn amp(v: &[f64], f: f64) -> f64 {
    let m = v.iter().sum::<f64>() / v.len() as f64;
    let (mut re, mut im) = (0.0, 0.0);
    for (k, x) in v.iter().enumerate() {
        let a = 2.0 * std::f64::consts::PI * f * k as f64;
        re += (x - m) * a.cos();
        im += (x - m) * a.sin();
    }
    2.0 * (re * re + im * im).sqrt() / v.len() as f64
}

fn main() {
    let ds: Vec<usize> = std::env::var("D").ok().map_or(vec![20, 40], |s| s.split(',').map(|x| x.parse().unwrap()).collect());
    for d in ds {
        let u_mean = 0.06 * 10.0 / d as f64;
        for floating in [true, false] {
            let c = Case { d, re: 100.0, u_mean, walls: Walls::Bouzidi, collision: navier_stokes::lbm::Collision::Regularized };
            let mut s = setup(&c);
            s.lbm.inlet_local_density = floating;
            let (nx, ny) = (s.lbm.nx, s.lbm.ny);
            let t_conv = d as f64 / u_mean;
            let warm = s.ramp + (10.0 * t_conv) as u64;
            let total = warm + (12.0 * t_conv) as u64;
            let (mut drag, mut lift, mut flux) = (Vec::new(), Vec::new(), Vec::new());
            while s.lbm.time < total {
                s.lbm.step();
                ramp(&mut s);
                if s.lbm.time > warm {
                    let (cd, cl) = coefficients(&s);
                    drag.push(cd);
                    lift.push(cl);
                    if s.lbm.time.is_multiple_of(50) {
                        // Flux through the column a quarter of the way down the channel.
                        let x = nx / 4;
                        let q: f64 = (0..ny)
                            .map(|y| {
                                let f = s.lbm.populations(x, y);
                                (0..Q).map(|i| f[i] as f64 * CX[i] as f64).sum::<f64>()
                            })
                            .sum();
                        flux.push(q / (u_mean * ny as f64));
                    }
                }
            }
            let max = |v: &[f64]| v.iter().cloned().fold(f64::MIN, f64::max);
            let st = navier_stokes::diagnostics::dominant_frequency(&lift).map(|f| f * t_conv).unwrap_or(0.0);
            let fa = (1.0 / 3f64).sqrt() / (4.0 * nx as f64);
            let ac: Vec<String> = [1.0, 3.0, 5.0].iter().map(|h| format!("{:.1e}", amp(&drag, h * fa))).collect();
            // A reference bin away from shedding and the organ pipe, for the noise floor.
            let floor = amp(&drag, 2.0 * fa);
            let fmean = flux.iter().sum::<f64>() / flux.len() as f64;
            let fdev = flux.iter().map(|q| (q - fmean).abs()).fold(0.0, f64::max);
            println!(
                "D={d} {:8} C_d,max {:.4}  C_l,max {:.4}  St {:.4}  flux {:.4} (±{:.4})  drag at f_a,3f_a,5f_a: {}  at 2f_a: {:.1e}",
                if floating { "floating" } else { "pinned" },
                max(&drag),
                max(&lift),
                st,
                fmean,
                fdev,
                ac.join(" "),
                floor
            );
        }
    }
}
