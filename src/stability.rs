//! Linear stability probe for wall boundary schemes.
//!
//! A closed square box of fluid, at rest, is given a small random perturbation and stepped
//! with no force. Every physical mode of a box a few cells wide is damped within a few thousand
//! steps, so whatever is left after that is the least-damped mode of the discrete operator,
//! including its boundary rule. The deviation from rest is rescaled after each window (power
//! iteration), and the mean growth rate per step over the second half of the probe is reported: negative is
//! stable, positive is a growing mode.
//!
//! Each wall of the box sits a fraction q of a link from the centre of the first fluid cell,
//! with its own q per side, so a corner cell sees two cut axis links (as in a concave pocket
//! of a curved wall).

use crate::benchmark::Walls;
use crate::lbm::{Collision, Edges, Lbm};
use crate::Real;

/// Wall distances of the four sides: left, right, bottom, top.
#[derive(Clone, Copy, Debug)]
pub struct BoxWalls {
    pub left: f64,
    pub right: f64,
    pub bottom: f64,
    pub top: f64,
}

#[derive(Clone, Copy, Debug)]
pub struct Growth {
    /// ln(growth) per step, averaged over the second half of the probe.
    pub rate: f64,
    /// Rate over the last quarter minus the rate over the third; small means converged.
    pub drift: f64,
}

/// Solid margin around the box.
const M: usize = 2;

/// The closed box of `l × l` fluid cells with wall distances `q`, uninitialised.
pub fn box_lbm(l: usize, q: BoxWalls, walls: Walls, collision: Collision, tau: f64) -> Lbm {
    let m = M;
    let n = l + 2 * m;
    let (x_lo, x_hi) = (m as f64 + 0.5 - q.left, (m + l - 1) as f64 + 0.5 + q.right);
    let (y_lo, y_hi) = (m as f64 + 0.5 - q.bottom, (m + l - 1) as f64 + 0.5 + q.top);
    let inside = move |x: f64, y: f64| !(x > x_lo && x < x_hi && y > y_lo && y < y_hi);
    let nu = (tau - 0.5) / 3.0;
    let mut lbm = Lbm::new(n, n, nu as Real, Edges::periodic());
    lbm.collision = collision;
    let mask: Vec<bool> = (0..n * n).map(|k| inside((k % n) as f64 + 0.5, (k / n) as f64 + 0.5)).collect();
    lbm.set_solid_mask(mask);
    if walls != Walls::Staircase {
        lbm.set_curved_walls(inside);
        lbm.set_wall_scheme(walls.scheme());
        lbm.apply_cli_lag_env();
    }
    lbm
}

/// Growth rate of the least-damped mode in a closed box of `l × l` fluid cells.
pub fn box_growth(l: usize, q: BoxWalls, walls: Walls, collision: Collision, tau: f64, steps: u64) -> Growth {
    let m = M;
    let mut lbm = box_lbm(l, q, walls, collision, tau);
    // Deterministic pseudo-random start.
    let mut seed = 0x2545F4914F6CDD1Du64;
    let mut rnd = move || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5
    };
    lbm.init(|_, _| ((1.0 + 1e-3 * rnd()) as Real, (1e-3 * rnd()) as Real, (1e-3 * rnd()) as Real));
    let amp = 1e-8;
    let first = lbm.scale_deviation(1.0);
    lbm.scale_deviation(amp / first);
    let window = 500u64;
    // ln(growth) of every window. Near-equal complex modes make single windows beat, so the
    // rate is the mean over the second half of the probe, and the drift compares its quarters.
    let mut logs = Vec::new();
    let mut done = 0;
    while done < steps {
        for _ in 0..window {
            lbm.step();
        }
        done += window;
        let norm = lbm.scale_deviation(1.0);
        logs.push((norm / amp).ln());
        lbm.scale_deviation(amp / norm);
    }
    let mean = |s: &[f64]| s.iter().sum::<f64>() / (s.len() as f64 * window as f64);
    let n = logs.len();
    let (rate, last) = if n >= 4 {
        (mean(&logs[n / 2..]), mean(&logs[n / 2..3 * n / 4]))
    } else {
        (logs.last().map_or(f64::NAN, |l| l / window as f64), f64::NAN)
    };
    let rate_late = if n >= 4 { mean(&logs[3 * n / 4..]) } else { rate };
    if std::env::var_os("NSIM_STAB_DUMP").is_some() {
        // Print δρ, jx, jy, and the populations' checkerboard parity per fluid row.
        for what in 0..3 {
            eprintln!("{}", ["drho (x1e9)", "jx (x1e9)", "jy (x1e9)"][what]);
            for y in (m..m + l).rev() {
                let mut row = String::new();
                for x in m..m + l {
                    let f = lbm.populations(x, y);
                    let rho: f64 = f.iter().map(|&v| v as f64).sum();
                    let jx: f64 = (0..9).map(|i| f[i] as f64 * crate::lattice::CX[i] as f64).sum();
                    let jy: f64 = (0..9).map(|i| f[i] as f64 * crate::lattice::CY[i] as f64).sum();
                    let v = [rho - 1.0, jx, jy][what];
                    row += &format!("{:7.2}", v * 1e9);
                }
                eprintln!("{row}");
            }
        }
    }
    Growth { rate, drift: rate_late - last }
}
