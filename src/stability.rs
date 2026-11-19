//! Linear stability probe for wall boundary schemes.
//!
//! A closed square box of fluid, at rest, is given a small random perturbation and stepped
//! with no force. Every physical mode of a box a few cells wide is damped within a few thousand
//! steps, so whatever is left after that is the least-damped mode of the discrete operator,
//! including its boundary rule. The deviation from rest is rescaled after each window (power
//! iteration), and the growth rate per step of the last window is reported: negative is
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
    /// ln(growth) per step over the last window.
    pub rate: f64,
    /// Change of the rate between the last two windows; small means converged.
    pub drift: f64,
}

/// Growth rate of the least-damped mode in a closed box of `l × l` fluid cells.
pub fn box_growth(l: usize, q: BoxWalls, walls: Walls, collision: Collision, tau: f64, steps: u64) -> Growth {
    let m = 2usize; // solid margin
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
        if let Some(b) = std::env::var("NSIM_CLI_LAG").ok().and_then(|s| s.parse().ok()) {
            lbm.set_cli_lag(b);
        }
    }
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
    let (mut rate, mut last) = (f64::NAN, f64::NAN);
    let mut done = 0;
    while done < steps {
        for _ in 0..window {
            lbm.step();
        }
        done += window;
        let norm = lbm.scale_deviation(1.0);
        last = rate;
        rate = (norm / amp).ln() / window as f64;
        lbm.scale_deviation(amp / norm);
    }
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
    Growth { rate, drift: rate - last }
}
