//! D2Q9 lattice constants and the discrete equilibrium.
//!
//! Direction order: rest, E, S, W, N, SE, SW, NW, NE in a y-down (image) frame, i.e.
//! `CY = +1` points down the screen.

use crate::Real;

pub const Q: usize = 9;
pub const CX: [i32; Q] = [0, 1, 0, -1, 0, 1, -1, -1, 1];
pub const CY: [i32; Q] = [0, 0, 1, 0, -1, 1, 1, -1, -1];
pub const CXR: [Real; Q] = [0.0, 1.0, 0.0, -1.0, 0.0, 1.0, -1.0, -1.0, 1.0];
pub const CYR: [Real; Q] = [0.0, 0.0, 1.0, 0.0, -1.0, 1.0, 1.0, -1.0, -1.0];
pub const W: [Real; Q] = [
    4.0 / 9.0,
    1.0 / 9.0,
    1.0 / 9.0,
    1.0 / 9.0,
    1.0 / 9.0,
    1.0 / 36.0,
    1.0 / 36.0,
    1.0 / 36.0,
    1.0 / 36.0,
];
/// Opposite direction (bounce-back).
pub const OPP: [usize; Q] = [0, 3, 4, 1, 2, 7, 8, 5, 6];
/// Mirror across a vertical wall (cx → −cx).
pub const FLIP_X: [usize; Q] = [0, 3, 2, 1, 4, 6, 5, 8, 7];
/// Mirror across a horizontal wall (cy → −cy).
pub const FLIP_Y: [usize; Q] = [0, 1, 4, 3, 2, 8, 7, 6, 5];

/// Second-order Maxwell–Boltzmann equilibrium for direction `i` (c_s² = 1/3).
#[inline(always)]
pub fn feq(i: usize, rho: Real, ux: Real, uy: Real) -> Real {
    let cu = 3.0 * (CXR[i] * ux + CYR[i] * uy);
    W[i] * rho * (1.0 + cu + 0.5 * cu * cu - 1.5 * (ux * ux + uy * uy))
}

#[inline(always)]
pub fn equilibrium(rho: Real, ux: Real, uy: Real) -> [Real; Q] {
    let mut f = [0.0; Q];
    for (i, v) in f.iter_mut().enumerate() {
        *v = feq(i, rho, ux, uy);
    }
    f
}

/// The equilibrium minus its rest value w_i, f_eq,i − w_i, from the density deviation
/// δρ = ρ − 1. The solver stores populations shifted by w_i so that 32-bit floats spend their
/// digits on the deviation from rest; this form keeps them, since every term is small.
#[inline(always)]
pub fn feq_shifted(i: usize, drho: Real, ux: Real, uy: Real) -> Real {
    let cu = 3.0 * (CXR[i] * ux + CYR[i] * uy);
    let p = cu + 0.5 * cu * cu - 1.5 * (ux * ux + uy * uy);
    // (1 + δρ)·p, without rounding 1 + δρ.
    W[i] * (drho + p + drho * p)
}

/// [`feq_shifted`] for all nine directions.
#[inline(always)]
pub fn equilibrium_shifted(drho: Real, ux: Real, uy: Real) -> [Real; Q] {
    let mut f = [0.0; Q];
    for (i, v) in f.iter_mut().enumerate() {
        *v = feq_shifted(i, drho, ux, uy);
    }
    f
}

/// [`equilibrium_shifted`] from the momentum j = ρu as well as u, for the collision. The term
/// linear in u is written as 3c_i·j, so it carries the momentum exactly and the collision
/// conserves it, whatever the rounding of u = j/ρ; u enters only the quadratic terms.
#[inline(always)]
pub fn equilibrium_momentum(drho: Real, jx: Real, jy: Real, ux: Real, uy: Real) -> [Real; Q] {
    let usq = 1.5 * (jx * ux + jy * uy);
    let mut f = [0.0; Q];
    for (i, v) in f.iter_mut().enumerate() {
        let cj = 3.0 * (CXR[i] * jx + CYR[i] * jy);
        let cu = 3.0 * (CXR[i] * ux + CYR[i] * uy);
        *v = W[i] * (drho + cj + 0.5 * cj * cu - usq);
    }
    f
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn equilibrium_moments() {
        let (rho, ux, uy) = (1.03, 0.05, -0.02);
        let f = equilibrium(rho, ux, uy);
        let m0: Real = f.iter().sum();
        let mx: Real = (0..Q).map(|i| CXR[i] * f[i]).sum();
        let my: Real = (0..Q).map(|i| CYR[i] * f[i]).sum();
        assert!((m0 - rho).abs() < 1e-6);
        assert!((mx - rho * ux).abs() < 1e-6);
        assert!((my - rho * uy).abs() < 1e-6);
    }

    #[test]
    fn shifted_equilibrium_matches() {
        let (rho, ux, uy) = (1.03, 0.05, -0.02);
        for i in 0..Q {
            let d = feq_shifted(i, rho - 1.0, ux, uy) + W[i] - feq(i, rho, ux, uy);
            assert!(d.abs() < 1e-7, "direction {i}: {d}");
        }
    }

    #[test]
    fn momentum_equilibrium_matches() {
        let (rho, ux, uy): (Real, Real, Real) = (1.03, 0.05, -0.02);
        let e = equilibrium_momentum(rho - 1.0, rho * ux, rho * uy, ux, uy);
        for i in 0..Q {
            let d = e[i] + W[i] - feq(i, rho, ux, uy);
            assert!(d.abs() < 1e-7, "direction {i}: {d}");
        }
    }

    #[test]
    fn direction_tables_are_consistent() {
        for i in 0..Q {
            assert_eq!(CX[OPP[i]], -CX[i]);
            assert_eq!(CY[OPP[i]], -CY[i]);
            assert_eq!(CX[FLIP_X[i]], -CX[i]);
            assert_eq!(CY[FLIP_X[i]], CY[i]);
            assert_eq!(CX[FLIP_Y[i]], CX[i]);
            assert_eq!(CY[FLIP_Y[i]], -CY[i]);
        }
    }
}
