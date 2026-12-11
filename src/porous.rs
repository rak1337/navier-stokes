//! Flow through a periodic bed of random disks, for permeability and convergence studies of the
//! curved-wall rules (WP4 of `paper/research-plan.md`).
//!
//! The bed is `n` equal, non-overlapping disks in a unit periodic square, at a given porosity. The
//! disks start on a square lattice and are randomised by hard-disk Monte Carlo moves that keep
//! every surface gap at least `gap`·r, so the narrowest pore is resolved at every grid size. The
//! same seed gives the same bed, which is then sampled on an L × L periodic grid. The flow starts
//! from rest and is driven along x by a body force F, ramped up over `ramp` steps. Every
//! `check` steps the run records the residual ‖u(t) − u(t − check)‖/‖u‖ and the staggered
//! amplitude ‖u(t) − u(t − 1)‖/‖u‖, both over fluid cells.
//!
//! The superficial (Darcy) velocity is u_s = Σ_fluid u_x / L², and the permeability is
//! k = ν u_s / F (ρ = 1). It is reported as k/d², with d = 2r the disk diameter, so that
//! resolutions compare directly. The pore Reynolds number is Re = u_s d / ν.
//!
//! Interpolated bounce-back does not conserve mass exactly, and the domain is closed, so the
//! initial mass is restored after every step ([`Lbm::add_mass`]).

use crate::benchmark::Walls;
use crate::lbm::{Collision, Edges, Lbm};
use crate::Real;
use std::time::Instant;

/// Steps between mass corrections. Every step: a correction every few steps is a periodic
/// kick whose period-2 component the residual over an even interval cannot see.
fn correct_every() -> u64 {
    std::env::var("NSIM_MASS_EVERY").ok().and_then(|s| s.parse().ok()).unwrap_or(1)
}

/// A bed of equal disks in the unit periodic square.
#[derive(Clone, Debug)]
pub struct Pack {
    /// Disk centres in [0, 1)².
    pub centres: Vec<[f64; 2]>,
    /// Disk radius, in box lengths.
    pub r: f64,
}

/// xorshift64*, for repeatable beds.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        (self.0.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// Periodic difference in the unit box, in [−½, ½).
fn wrap(d: f64) -> f64 {
    d - d.round()
}

impl Pack {
    /// `m²` disks at porosity `porosity`, every surface gap at least `gap`·r, randomised by
    /// `sweeps` Monte Carlo sweeps from seed `seed`.
    pub fn random(porosity: f64, m: usize, gap: f64, sweeps: usize, seed: u64) -> Pack {
        let n = m * m;
        let r = ((1.0 - porosity) / (n as f64 * std::f64::consts::PI)).sqrt();
        let dmin = 2.0 * r + gap * r;
        assert!(dmin < 1.0 / m as f64, "porosity too low for this gap on a square start");
        let mut c: Vec<[f64; 2]> = (0..n).map(|k| [((k % m) as f64 + 0.5) / m as f64, ((k / m) as f64 + 0.5) / m as f64]).collect();
        let mut rng = Rng(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1);
        // Step size: a fraction of the free space around a disk on the starting lattice.
        let step = 0.5 * (1.0 / m as f64 - dmin).max(0.1 * r);
        for _ in 0..sweeps {
            for i in 0..n {
                let t = [c[i][0] + step * (2.0 * rng.next() - 1.0), c[i][1] + step * (2.0 * rng.next() - 1.0)];
                let ok = (0..n).all(|j| j == i || wrap(t[0] - c[j][0]).hypot(wrap(t[1] - c[j][1])) >= dmin);
                if ok {
                    c[i] = [t[0].rem_euclid(1.0), t[1].rem_euclid(1.0)];
                }
            }
        }
        Pack { centres: c, r }
    }

    /// Exact porosity, 1 − nπr².
    pub fn porosity(&self) -> f64 {
        1.0 - self.centres.len() as f64 * std::f64::consts::PI * self.r * self.r
    }

    /// Smallest surface gap between two disks, in radii.
    pub fn min_gap(&self) -> f64 {
        let mut g = f64::INFINITY;
        for (i, a) in self.centres.iter().enumerate() {
            for b in &self.centres[i + 1..] {
                g = g.min(wrap(a[0] - b[0]).hypot(wrap(a[1] - b[1])) - 2.0 * self.r);
            }
        }
        g / self.r
    }

    /// Whether the point (x, y) of an L-cell grid is inside a disk.
    pub fn inside(&self, l: usize) -> impl Fn(f64, f64) -> bool + Sync + Copy + '_ {
        let s = 1.0 / l as f64;
        let r2 = self.r * self.r;
        move |x: f64, y: f64| {
            let (u, v) = (x * s, y * s);
            self.centres.iter().any(|c| {
                let (dx, dy) = (wrap(u - c[0]), wrap(v - c[1]));
                dx * dx + dy * dy < r2
            })
        }
    }

    /// Disk diameter on an L-cell grid, in cells.
    pub fn diameter(&self, l: usize) -> f64 {
        2.0 * self.r * l as f64
    }
}

/// The bed on an L × L periodic grid, at rest, with the given wall rule.
pub fn setup(pack: &Pack, l: usize, walls: Walls, collision: Collision, tau: f64) -> Lbm {
    let nu = (tau - 0.5) / 3.0;
    let mut lbm = Lbm::new(l, l, nu as Real, Edges::periodic());
    lbm.collision = collision;
    let inside = pack.inside(l);
    let mask: Vec<bool> = (0..l * l).map(|k| inside((k % l) as f64 + 0.5, (k / l) as f64 + 0.5)).collect();
    lbm.set_solid_mask(mask);
    if walls != Walls::Staircase {
        lbm.set_curved_walls(inside);
        lbm.set_wall_scheme(walls.scheme());
        lbm.apply_cli_lag_env();
    }
    lbm.init(|_, _| (1.0, 0.0, 0.0));
    lbm
}

/// Run settings for [`drive`].
#[derive(Clone, Copy, Debug)]
pub struct Drive {
    /// Body force along x at full strength.
    pub force: f64,
    /// Steps over which the force ramps linearly from 0.
    pub ramp: u64,
    /// Stop when the residual and the staggered amplitude are both below this (after the ramp).
    pub tol: f64,
    /// Step limit.
    pub max_steps: u64,
    /// Steps between residual checks (even, so the staggered mode does not alias).
    pub check: u64,
}

/// What [`drive`] found.
#[derive(Clone, Debug)]
pub struct Outcome {
    pub steps: u64,
    /// Whether the residual reached the tolerance.
    pub converged: bool,
    /// Whether the populations stayed finite and positive in density.
    pub healthy: bool,
    /// Last residual, and the smallest one seen after the ramp.
    pub residual: f64,
    pub min_residual: f64,
    /// Last staggered amplitude ‖u(t) − u(t − 1)‖/‖u‖.
    pub stagger: f64,
    /// First step after the ramp at which the residual alone was below the tolerance.
    pub residual_steps: Option<u64>,
    /// Staggered amplitude at the first check at or after the end of the ramp.
    pub seed: f64,
    /// Superficial velocity and largest speed at the end.
    pub u_s: f64,
    pub u_max: f64,
    pub seconds: f64,
    /// Residual and staggered amplitude at each check: (step, residual, stagger).
    pub history: Vec<(u64, f64, f64)>,
}

fn fluid_velocity(l: &Lbm) -> Vec<[f64; 2]> {
    let s = l.solid();
    (0..l.nx * l.ny).map(|k| if s[k] { [0.0; 2] } else { [l.ux[k] as f64, l.uy[k] as f64] }).collect()
}

fn rel_change(a: &[[f64; 2]], b: &[[f64; 2]]) -> f64 {
    let (mut num, mut den) = (0.0, 0.0);
    for (p, q) in a.iter().zip(b) {
        num += (p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2);
        den += p[0] * p[0] + p[1] * p[1];
    }
    if den == 0.0 {
        f64::INFINITY
    } else {
        (num / den).sqrt()
    }
}

/// Superficial velocity Σ_fluid u_x / (nx·ny).
pub fn superficial(l: &Lbm) -> f64 {
    let s = l.solid();
    let sum: f64 = (0..l.nx * l.ny).filter(|&k| !s[k]).map(|k| l.ux[k] as f64).sum();
    sum / (l.nx * l.ny) as f64
}

/// Step `l` under the ramped force until the residual reaches the tolerance, the run fails, or
/// the step limit. The force is left at full strength.
pub fn drive(l: &mut Lbm, d: &Drive) -> Outcome {
    assert!(d.check.is_multiple_of(2) && d.check >= 2);
    let t0 = Instant::now();
    let m0 = l.mass();
    let correct = correct_every();
    let mut prev = fluid_velocity(l);
    let (mut steps, mut residual, mut min_residual, mut stagger) = (0u64, f64::INFINITY, f64::INFINITY, f64::NAN);
    let mut history = Vec::new();
    let mut healthy = true;
    let (mut residual_steps, mut seed) = (None, f64::NAN);
    while steps < d.max_steps {
        let mut before = Vec::new();
        for k in 0..d.check {
            let t = steps + k;
            let ramp = if d.ramp == 0 { 1.0 } else { (t as f64 / d.ramp as f64).min(1.0) };
            l.force = [(d.force * ramp) as Real, 0.0];
            if k == d.check - 1 {
                before = fluid_velocity(l);
            }
            l.step();
            if (t + 1) % correct == 0 {
                let dm = m0 - l.mass();
                l.add_mass(dm);
            }
        }
        steps += d.check;
        if !l.is_healthy() {
            healthy = false;
            break;
        }
        let cur = fluid_velocity(l);
        residual = rel_change(&cur, &prev);
        stagger = rel_change(&cur, &before);
        history.push((steps, residual, stagger));
        prev = cur;
        if steps >= d.ramp {
            if seed.is_nan() {
                seed = stagger;
            }
            if residual < d.tol && residual_steps.is_none() {
                residual_steps = Some(steps);
            }
            min_residual = min_residual.min(residual);
            if residual < d.tol && stagger < d.tol {
                break;
            }
            // A run whose velocity changes by more than itself per check has blown up.
            if residual > 1.0 {
                break;
            }
        }
    }
    let converged = healthy && residual < d.tol && stagger < d.tol;
    Outcome {
        steps,
        converged,
        healthy,
        residual,
        min_residual,
        stagger,
        residual_steps,
        seed,
        u_s: superficial(l),
        u_max: l.max_speed() as f64,
        seconds: t0.elapsed().as_secs_f64(),
        history,
    }
}

/// Permeability over d², from a run's superficial velocity.
pub fn permeability(pack: &Pack, l: usize, tau: f64, force: f64, u_s: f64) -> f64 {
    let nu = (tau - 0.5) / 3.0;
    let d = pack.diameter(l);
    nu * u_s / force / (d * d)
}

/// Body force that gives pore Reynolds number `re` in the Darcy regime, from a permeability
/// estimate k/d²: u_s = Re ν/d and F = ν u_s/k.
pub fn force_for(pack: &Pack, l: usize, tau: f64, re: f64, k_over_d2: f64) -> f64 {
    let nu = (tau - 0.5) / 3.0;
    let d = pack.diameter(l);
    let u_s = re * nu / d;
    nu * u_s / (k_over_d2 * d * d)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pack_has_the_porosity_and_gap_asked_for() {
        let p = Pack::random(0.5, 4, 0.25, 500, 1);
        assert!((p.porosity() - 0.5).abs() < 1e-12);
        assert!(p.min_gap() >= 0.25 - 1e-12, "gap {}", p.min_gap());
        // Repeatable.
        let q = Pack::random(0.5, 4, 0.25, 500, 1);
        assert_eq!(p.centres, q.centres);
    }

    #[test]
    fn grid_porosity_converges_to_the_exact_one() {
        let p = Pack::random(0.7, 4, 0.25, 500, 3);
        let l = 256;
        let inside = p.inside(l);
        let solid = (0..l * l).filter(|&k| inside((k % l) as f64 + 0.5, (k / l) as f64 + 0.5)).count();
        let phi = 1.0 - solid as f64 / (l * l) as f64;
        assert!((phi - 0.7).abs() < 2e-3, "grid porosity {phi}");
    }
}
