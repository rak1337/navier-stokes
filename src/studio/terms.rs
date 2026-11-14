//! Each term of the Navier–Stokes equations evaluated on the live LBM field.
//!
//! The solver never computes these terms: it streams and collides populations. Measuring them
//! with finite differences shows which physics dominates where, and the residual
//! LHS − RHS shows how closely the lattice actually obeys the equations.
//!
//! Terms are taken as written in the header,
//!
//! ```text
//! ∂u/∂t + u·∇u + (1/ρ)∇p = g + ν∇·∇u        ∇·u = 0
//! ```
//!
//! with p = ρ/3 and ν the molecular plus Smagorinsky eddy viscosity. Cells next to a wall or
//! an open edge are skipped, because one-sided differences there measure the boundary scheme,
//! not the flow.

use crate::lbm::Lbm;
use crate::mathtex::term;
use crate::Real;
use rayon::prelude::*;

/// Index 0 is the momentum residual; 1..=6 follow `mathtex::term`.
pub const RESIDUAL: u8 = 0;
pub const COUNT: usize = 7;

pub struct Terms {
    /// For the requested term T, the field u·T (power per unit mass): positive where the term
    /// points along the flow. For the divergence, ∇·u itself. The studio paints terms on the
    /// GPU (`fields.wgsl`); this is the CPU reference for that shader.
    #[allow(dead_code)]
    pub field: Option<Vec<Real>>,
    /// RMS magnitude of each term over the measured cells, in units of U²/L (U/L for ∇·u).
    pub rms: [f64; COUNT],
}

/// `prev` holds the velocity one step before `l`, for ∂u/∂t.
pub fn measure(l: &Lbm, prev: &(Vec<Real>, Vec<Real>), u_ref: Real, l_ref: Real, want: Option<u8>) -> Terms {
    let (nx, ny) = (l.nx, l.ny);
    let nu = l.viscosity();
    let cs2 = l.smagorinsky * l.smagorinsky;
    let solid = l.solid();
    let n = nx * ny;
    let mut cells = vec![0.0 as Real; n];
    let w = want.map_or(usize::MAX, |w| w as usize);
    let mut mags = vec![[0.0 as Real; COUNT]; n];
    let mut used = vec![false; n];
    let g = l.force;
    cells
        .par_chunks_mut(nx)
        .zip(mags.par_chunks_mut(nx))
        .zip(used.par_chunks_mut(nx))
        .enumerate()
        .for_each(|(y, ((row, mrow), urow))| {
            if y == 0 || y + 1 >= ny {
                return;
            }
            for x in 1..nx - 1 {
                let k = y * nx + x;
                let (kl, kr, ku, kd) = (k - 1, k + 1, k - nx, k + nx);
                if solid[k] || solid[kl] || solid[kr] || solid[ku] || solid[kd] {
                    continue;
                }
                let (ux, uy) = (l.ux[k], l.uy[k]);
                let dux_dx = 0.5 * (l.ux[kr] - l.ux[kl]);
                let dux_dy = 0.5 * (l.ux[kd] - l.ux[ku]);
                let duy_dx = 0.5 * (l.uy[kr] - l.uy[kl]);
                let duy_dy = 0.5 * (l.uy[kd] - l.uy[ku]);
                let lap_x = l.ux[kl] + l.ux[kr] + l.ux[ku] + l.ux[kd] - 4.0 * ux;
                let lap_y = l.uy[kl] + l.uy[kr] + l.uy[ku] + l.uy[kd] - 4.0 * uy;
                let sxy = 0.5 * (dux_dy + duy_dx);
                let s_mag = (2.0 * (dux_dx * dux_dx + duy_dy * duy_dy + 2.0 * sxy * sxy)).sqrt();
                let nu_eff = nu + cs2 * s_mag;
                let rho = l.rho[k];
                let ff = l.force_field.as_ref().map_or([0.0; 2], |f| f[k]);

                let dudt = [ux - prev.0[k], uy - prev.1[k]];
                let adv = [ux * dux_dx + uy * dux_dy, ux * duy_dx + uy * duy_dy];
                let grad_p = [(l.rho[kr] - l.rho[kl]) / (6.0 * rho), (l.rho[kd] - l.rho[ku]) / (6.0 * rho)];
                let force = [(g[0] + ff[0]) / rho, (g[1] + ff[1]) / rho];
                let visc = [nu_eff * lap_x, nu_eff * lap_y];
                let res = [
                    dudt[0] + adv[0] + grad_p[0] - force[0] - visc[0],
                    dudt[1] + adv[1] + grad_p[1] - force[1] - visc[1],
                ];
                let vecs: [(usize, [Real; 2]); 6] = [
                    (RESIDUAL as usize, res),
                    (term::DUDT as usize, dudt),
                    (term::ADVECTION as usize, adv),
                    (term::PRESSURE as usize, grad_p),
                    (term::FORCE as usize, force),
                    (term::VISCOUS as usize, visc),
                ];
                for (i, v) in vecs {
                    if i == w {
                        row[x] = ux * v[0] + uy * v[1];
                    }
                    mrow[x][i] = v[0] * v[0] + v[1] * v[1];
                }
                let div = dux_dx + duy_dy;
                if w == term::DIVERGENCE as usize {
                    row[x] = div;
                }
                mrow[x][term::DIVERGENCE as usize] = div * div;
                urow[x] = true;
            }
        });

    let (sum, count) = mags
        .par_iter()
        .zip(used.par_iter())
        .filter(|(_, &u)| u)
        .map(|(m, _)| {
            let mut a = [0.0f64; COUNT];
            for i in 0..COUNT {
                a[i] = m[i] as f64;
            }
            (a, 1usize)
        })
        .reduce(
            || ([0.0; COUNT], 0),
            |a, b| {
                let mut s = a.0;
                for i in 0..COUNT {
                    s[i] += b.0[i];
                }
                (s, a.1 + b.1)
            },
        );
    let acc = (u_ref * u_ref / l_ref).max(1e-12) as f64;
    let mut rms = [0.0; COUNT];
    for i in 0..COUNT {
        let unit = if i == term::DIVERGENCE as usize { (u_ref / l_ref) as f64 } else { acc };
        rms[i] = (sum[i] / count.max(1) as f64).sqrt() / unit;
    }
    Terms { field: want.map(|_| cells), rms }
}

/// What each term means, for the math panel: (id, symbol, name, explanation).
pub const INFO: [(u8, &str, &str, &str); COUNT] = [
    (term::DUDT, "∂u/∂t", "local acceleration", "How fast the velocity at a fixed point is changing. Zero in steady flow; it oscillates in a shedding wake."),
    (term::ADVECTION, "u·∇u", "advection", "The flow carrying its own momentum along. The nonlinear term: it creates vortices, turbulence and the cascade."),
    (term::PRESSURE, "(1/ρ)∇p", "pressure gradient", "Pressure pushing fluid from high to low. In LBM p = ρ/3, so it rides on tiny density changes."),
    (term::VISCOUS, "ν∇·∇u", "viscous diffusion", "Friction smoothing velocity differences. ν = (τ − ½)/3 plus the LES eddy viscosity."),
    (term::FORCE, "g", "body force", "Gravity, buoyancy or a driving pressure gradient. Zero for the open-flow scenarios."),
    (term::DIVERGENCE, "∇·u", "divergence", "Compression. Zero for an incompressible fluid; the lattice keeps it near zero with sound waves."),
    (RESIDUAL, "LHS − RHS", "residual", "How far the lattice is from satisfying Navier–Stokes exactly: discretisation error and sound waves."),
];
