//! Exact linearised spectra of one time step, for wall boundary schemes.
//!
//! The stability probe in [`crate::stability`] finds the least-damped mode by power iteration,
//! which converges slowly when two modes have nearly equal moduli and says nothing about the
//! rest of the spectrum. This module takes the Jacobian of the actual step map
//! (populations of the fluid cells plus the lagged wall history, see [`Lbm::state`]) about a
//! steady base state by central differences, and computes all its eigenvalues with
//! [`crate::linalg::eigenvalues`]. Because the step is linear in the populations apart from the
//! collision's quadratic velocity terms, the differences are exact up to O(h²) ≈ 1e-12 in the
//! 64-bit build. Use that build: in 32 bits the differences are dominated by round-off.
//!
//! Two geometries are offered. The channel has two flat walls normal to x, a fraction q of a
//! link from the first and last fluid cell centres, and is three cells long and periodic in y,
//! so it carries the y-uniform modes (and wavenumbers ±2π/3) of a flat wall exactly; a body
//! force along y gives a planar Poiseuille base flow. The box is the closed square of
//! [`crate::stability::box_growth`].

use crate::benchmark::Walls;
use crate::lbm::{Collision, Edges, Lbm};
use crate::linalg::{eigenvalues, C64};
use crate::stability::{box_lbm, BoxWalls};
use crate::Real;
use rayon::prelude::*;

/// Solid cells on each side of the fluid.
const MARGIN: usize = 2;

/// A channel of `width` fluid cells between two flat walls normal to x, at wall distance `q`
/// on both sides, three cells long and periodic in y, at rest.
pub fn channel_lbm(width: usize, q: f64, walls: Walls, collision: Collision, tau: f64) -> Lbm {
    channel_lbm_period(width, q, walls, collision, tau, 3)
}

/// [`channel_lbm`] with `ny` cells along the walls, so that the modes with wavenumber 2πm/ny
/// along the walls are present.
pub fn channel_lbm_period(width: usize, q: f64, walls: Walls, collision: Collision, tau: f64, ny: usize) -> Lbm {
    let nx = width + 2 * MARGIN;
    let (x_lo, x_hi) = (MARGIN as f64 + 0.5 - q, (MARGIN + width - 1) as f64 + 0.5 + q);
    let inside = move |x: f64, _y: f64| !(x > x_lo && x < x_hi);
    let nu = (tau - 0.5) / 3.0;
    let mut lbm = Lbm::new(nx, ny, nu as Real, Edges::periodic());
    lbm.collision = collision;
    let mask: Vec<bool> = (0..nx * ny).map(|k| inside((k % nx) as f64 + 0.5, 0.5)).collect();
    lbm.set_solid_mask(mask);
    if walls != Walls::Staircase {
        lbm.set_curved_walls(inside);
        lbm.set_wall_scheme(walls.scheme());
        lbm.apply_cli_lag_env();
    }
    lbm.init(|_, _| (1.0, 0.0, 0.0));
    lbm
}

/// Distance between the two walls of [`channel_lbm`].
pub fn channel_height(width: usize, q: f64) -> f64 {
    width as f64 - 1.0 + 2.0 * q
}

/// Drive the channel with the body force that gives a planar Poiseuille flow of peak speed
/// `u_max` along y, and step until the populations stop changing. Returns the steps taken.
pub fn drive_poiseuille(lbm: &mut Lbm, height: f64, u_max: f64) -> u64 {
    let nu = lbm.viscosity() as f64;
    lbm.force = [0.0, (8.0 * nu * u_max / (height * height)) as Real];
    settle(lbm, 1e-14, 2_000_000)
}

/// Step until the largest change of any state entry over one step falls below `tol`, or
/// `max_steps` pass. Always takes at least two steps, so the lagged wall history exists.
pub fn settle(lbm: &mut Lbm, tol: f64, max_steps: u64) -> u64 {
    lbm.step();
    let mut s = lbm.state();
    let mut n = 1;
    while n < max_steps {
        lbm.step();
        n += 1;
        let t = lbm.state();
        let d = s.iter().zip(&t).fold(0.0f64, |m, (a, b)| m.max((a - b).abs()));
        s = t;
        if d < tol {
            break;
        }
    }
    n
}

/// Jacobian of one step about the current state of `base`, row-major, with its dimension.
pub fn jacobian(base: &Lbm) -> (Vec<f64>, usize) {
    let x0 = base.state();
    let n = x0.len();
    let h = 1e-6;
    let cols: Vec<Vec<f64>> = (0..n)
        .into_par_iter()
        .map(|c| {
            let run = |sign: f64| {
                let mut a = base.clone();
                let mut x = x0.clone();
                x[c] += sign * h;
                a.set_state(&x);
                a.step();
                a.state()
            };
            let (p, m) = (run(1.0), run(-1.0));
            p.iter().zip(&m).map(|(a, b)| (a - b) / (2.0 * h)).collect()
        })
        .collect();
    let mut j = vec![0.0; n * n];
    for (c, col) in cols.iter().enumerate() {
        for r in 0..n {
            j[r * n + c] = col[r];
        }
    }
    (j, n)
}

/// Eigenvalues of the step's Jacobian about `base`, largest modulus first.
/// Empty if the state is not finite.
pub fn spectrum(base: &Lbm) -> Vec<C64> {
    if !base.state().iter().all(|v| v.is_finite()) {
        return Vec::new();
    }
    let (j, n) = jacobian(base);
    let mut e = eigenvalues(&j, n);
    e.sort_by(|a, b| b.abs().partial_cmp(&a.abs()).unwrap());
    e
}

/// Split off the mass mode: the real eigenvalue nearest 1, within 10⁻³. At rest it is exactly 1
/// (the rest state at any uniform density is a fixed point of every wall rule here). With flow,
/// interpolated walls do not conserve mass, and it moves off 1. Returns it and the leading
/// eigenvalue of the rest. `e` must be sorted by modulus, largest first.
pub fn split_mass_mode(e: &[C64]) -> (Option<C64>, C64) {
    let one = C64::new(1.0, 0.0);
    let m = e
        .iter()
        .enumerate()
        .filter(|(_, z)| z.im.abs() < 1e-9 && (**z - one).abs() < 1e-3)
        .min_by(|a, b| (*a.1 - one).abs().partial_cmp(&(*b.1 - one).abs()).unwrap())
        .map(|(k, _)| k);
    let lead = e.iter().enumerate().find(|(k, _)| Some(*k) != m).map_or(C64::default(), |(_, &z)| z);
    (m.map(|k| e[k]), lead)
}

/// The largest-modulus eigenvalue with |arg λ| > 0.9π: the period-2 (staggered) branch.
pub fn staggered(e: &[C64]) -> Option<C64> {
    e.iter().copied().filter(|z| z.arg().abs() > 0.9 * std::f64::consts::PI).max_by(|a, b| a.abs().partial_cmp(&b.abs()).unwrap())
}

/// One row of the spectrum study.
#[derive(Clone, Debug)]
pub struct SpectrumRow {
    pub n: usize,
    /// Peak speed of the base flow, measured.
    pub u_max: f64,
    pub settle_steps: u64,
    /// The mass mode (see [`split_mass_mode`]), if found.
    pub mass: Option<C64>,
    /// Leading eigenvalue other than the mass mode.
    pub lead: C64,
    /// Leading eigenvalue of the period-2 branch (see [`staggered`]).
    pub stag: Option<C64>,
    /// The next few eigenvalues, by modulus.
    pub next: Vec<C64>,
}

/// Spectrum of the channel, at rest (`u_max` = 0) or about a planar Poiseuille flow.
pub fn channel_spectrum(width: usize, q: f64, walls: Walls, collision: Collision, tau: f64, u_max: f64) -> SpectrumRow {
    let mut lbm = channel_lbm(width, q, walls, collision, tau);
    let steps = if u_max > 0.0 { drive_poiseuille(&mut lbm, channel_height(width, q), u_max) } else { settle(&mut lbm, 1e-14, 10) };
    row(&lbm, steps)
}

/// Spectrum of the closed box of [`crate::stability::box_growth`], at rest.
pub fn box_spectrum(l: usize, q: BoxWalls, walls: Walls, collision: Collision, tau: f64) -> SpectrumRow {
    let mut lbm = box_lbm(l, q, walls, collision, tau);
    lbm.init(|_, _| (1.0, 0.0, 0.0));
    let steps = settle(&mut lbm, 1e-14, 10);
    row(&lbm, steps)
}

fn row(lbm: &Lbm, settle_steps: u64) -> SpectrumRow {
    let e = spectrum(lbm);
    let (mass, lead) = split_mass_mode(&e);
    let k = e.iter().position(|&z| z == lead).unwrap_or(0);
    let next = e.iter().skip(k + 1).filter(|&&z| Some(z) != mass).take(3).copied().collect();
    let u_max = lbm.max_speed() as f64;
    SpectrumRow { n: e.len(), u_max, settle_steps, mass, lead, stag: staggered(&e), next }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The Jacobian's spectral radius must agree with the power-iteration probe on the same
    /// box: both see the same least-damped mode.
    #[test]
    #[cfg_attr(not(feature = "f64"), ignore = "needs the 64-bit build")]
    fn spectrum_matches_power_iteration() {
        let q = BoxWalls { left: 0.3, right: 0.5, bottom: 0.3, top: 0.5 };
        let c = Collision::Trt { magic: 3.0 / 16.0 };
        let r = box_spectrum(6, q, Walls::Bouzidi, c, 0.8);
        let g = crate::stability::box_growth(6, q, Walls::Bouzidi, c, 0.8, 20000);
        let rate = r.lead.abs().ln();
        assert!((rate - g.rate).abs() < 1e-4, "spectrum {rate:.6e}, probe {:.6e}", g.rate);
    }

    /// MGULI, MGDLI and their split share CLI's steady state: the same planar Poiseuille
    /// populations to the solver tolerance.
    #[test]
    #[cfg_attr(not(feature = "f64"), ignore = "needs the 64-bit build")]
    fn mgli_family_has_cli_steady_state() {
        let c = Collision::Trt { magic: 3.0 / 16.0 };
        for (q, tau) in [(0.2, 0.8), (0.3, 1.4), (0.7, 0.8)] {
            let run = |w: Walls| {
                let mut l = channel_lbm(8, q, w, c, tau);
                drive_poiseuille(&mut l, channel_height(8, q), 0.05);
                l.ux.iter().zip(&l.uy).map(|(&a, &b)| (a as f64, b as f64)).collect::<Vec<_>>()
            };
            let cli = run(Walls::Cli);
            for w in [Walls::Mguli, Walls::Mgdli, Walls::Mgli] {
                let d = run(w).iter().zip(&cli).fold(0.0f64, |m, (a, b)| m.max((a.1 - b.1).abs()).max((a.0 - b.0).abs()));
                assert!(d < 1e-10, "{w:?} q={q} tau={tau}: max |Δu| = {d:e}");
            }
        }
    }

    /// The split MGLI damps the staggered mode at rest, where plain CLI leaves it neutral.
    #[test]
    #[cfg_attr(not(feature = "f64"), ignore = "needs the 64-bit build")]
    fn mgli_damps_staggered_mode_at_rest() {
        for q in [0.1, 0.3, 0.7, 0.9] {
            let r = channel_spectrum(6, q, Walls::Mgli, Collision::Trt { magic: 3.0 / 16.0 }, 0.8, 0.0);
            assert!(r.lead.abs() < 1.0 - 1e-4, "q={q}: {:?}", r.lead);
        }
    }

    /// Plain CLI at rest leaves the staggered mode neutral: λ = −1 to rounding.
    #[test]
    #[cfg_attr(not(feature = "f64"), ignore = "needs the 64-bit build")]
    fn cli_at_rest_has_neutral_staggered_mode() {
        let r = channel_spectrum(6, 0.3, Walls::Cli, Collision::Trt { magic: 3.0 / 16.0 }, 0.8, 0.0);
        assert!((r.lead.abs() - 1.0).abs() < 1e-8, "{:?}", r.lead);
    }

    /// The default damped-CLI lag keeps the narrow-gap acoustic modes damped near τ = ½ on
    /// links with q > ½, where the uncapped lag min(¼, 2q) makes them grow.
    #[test]
    #[cfg_attr(not(feature = "f64"), ignore = "needs the 64-bit build")]
    fn damped_cli_gap_modes_stay_damped_near_half() {
        let c = Collision::Trt { magic: 3.0 / 16.0 };
        for (w, q, tau) in [(3, 0.8, 0.502), (4, 0.9, 0.505), (4, 0.99, 0.5005), (8, 0.99, 0.505)] {
            let r = channel_spectrum(w, q, Walls::CliDamped, c, tau, 0.0);
            assert!(r.lead.abs() < 1.0, "width {w}, q={q}, tau={tau}: {:?}", r.lead);
        }
    }
}
