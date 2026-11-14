//! Advection–diffusion of a scalar field (dye, smoke, temperature) on the flow grid:
//!
//! ```text
//! ∂c/∂t + u·∇c = κ∇²c
//! ```
//!
//! Advection is semi-Lagrangian with a MacCormack correction (second order, clamped to the
//! local stencil so it stays bounded), diffusion is explicit. Velocities come straight from
//! the LBM in cells per step, so the time step is 1.

use crate::Real;
use rayon::prelude::*;

pub struct Scalar {
    pub nx: usize,
    pub ny: usize,
    pub c: Vec<Real>,
    a: Vec<Real>,
    b: Vec<Real>,
    /// κ in cells²/step. Explicit diffusion is stable for κ < 0.25.
    pub diffusivity: Real,
    /// Multiplied into the field every step (1 = no decay).
    pub decay: Real,
    pub periodic_x: bool,
    pub periodic_y: bool,
    /// Cells held at a fixed value every step (sources, hot/cold walls).
    pub fixed: Vec<(usize, Real)>,
    /// Value written into obstacle cells.
    pub solid_value: Real,
}

impl Scalar {
    pub fn new(nx: usize, ny: usize) -> Self {
        let n = nx * ny;
        Scalar {
            nx,
            ny,
            c: vec![0.0; n],
            a: vec![0.0; n],
            b: vec![0.0; n],
            diffusivity: 0.0,
            decay: 1.0,
            periodic_x: false,
            periodic_y: false,
            fixed: Vec::new(),
            solid_value: 0.0,
        }
    }

    pub fn fill(&mut self, f: impl Fn(usize, usize) -> Real) {
        for y in 0..self.ny {
            for x in 0..self.nx {
                self.c[y * self.nx + x] = f(x, y);
            }
        }
    }

    /// Hold cells where `f` returns `Some(value)` at that value every step.
    pub fn fix(&mut self, f: impl Fn(usize, usize) -> Option<Real>) {
        for y in 0..self.ny {
            for x in 0..self.nx {
                if let Some(v) = f(x, y) {
                    let k = y * self.nx + x;
                    self.fixed.push((k, v));
                    self.c[k] = v;
                }
            }
        }
    }

    pub fn step(&mut self, ux: &[Real], uy: &[Real], solid: &[bool]) {
        let g = Grid { nx: self.nx, ny: self.ny, px: self.periodic_x, py: self.periodic_y };

        // Forward and backward semi-Lagrangian passes.
        g.advect(&self.c, &mut self.a, ux, uy, 1.0);
        g.advect(&self.a, &mut self.b, ux, uy, -1.0);

        // MacCormack correction, clamped to the forward stencil.
        let (c, a) = (&self.c, &self.a);
        self.b.par_chunks_mut(g.nx).enumerate().for_each(|(y, row)| {
            for (x, out) in row.iter_mut().enumerate() {
                let k = y * g.nx + x;
                let (_, lo, hi) =
                    g.sample(c, x as Real - ux[k], y as Real - uy[k]);
                let v = a[k] + 0.5 * (c[k] - *out);
                // Where the correction overshoots, fall back to the plain semi-Lagrangian value
                // (Selle et al. 2008); clamping instead biases sharp fronts backwards.
                *out = if v < lo || v > hi { a[k] } else { v };
            }
        });

        if self.diffusivity > 0.0 {
            let kappa = self.diffusivity;
            let b = &self.b;
            self.a.par_chunks_mut(g.nx).enumerate().for_each(|(y, row)| {
                for (x, out) in row.iter_mut().enumerate() {
                    let k = y * g.nx + x;
                    let lap = b[g.nb(x, y, -1, 0)] + b[g.nb(x, y, 1, 0)] + b[g.nb(x, y, 0, -1)]
                        + b[g.nb(x, y, 0, 1)]
                        - 4.0 * b[k];
                    *out = b[k] + kappa * lap;
                }
            });
            std::mem::swap(&mut self.c, &mut self.a);
        } else {
            std::mem::swap(&mut self.c, &mut self.b);
        }

        let decay = self.decay;
        let sv = self.solid_value;
        self.c.par_iter_mut().zip(solid.par_iter()).for_each(|(v, &s)| {
            if s {
                *v = sv;
            } else if decay != 1.0 {
                *v *= decay;
            }
        });
        for &(k, v) in &self.fixed {
            self.c[k] = v;
        }
    }
}

#[derive(Clone, Copy)]
struct Grid {
    nx: usize,
    ny: usize,
    px: bool,
    py: bool,
}

impl Grid {
    #[inline]
    fn wrap(i: i64, n: usize, periodic: bool) -> usize {
        if periodic {
            i.rem_euclid(n as i64) as usize
        } else {
            i.clamp(0, n as i64 - 1) as usize
        }
    }

    #[inline]
    fn nb(&self, x: usize, y: usize, dx: i64, dy: i64) -> usize {
        let xx = Self::wrap(x as i64 + dx, self.nx, self.px);
        let yy = Self::wrap(y as i64 + dy, self.ny, self.py);
        yy * self.nx + xx
    }

    /// Bilinear sample at index-space position (x, y), plus the stencil min and max.
    #[inline]
    fn sample(&self, c: &[Real], x: Real, y: Real) -> (Real, Real, Real) {
        let x0 = x.floor();
        let y0 = y.floor();
        let tx = x - x0;
        let ty = y - y0;
        let (x0, y0) = (x0 as i64, y0 as i64);
        let xa = Self::wrap(x0, self.nx, self.px);
        let xb = Self::wrap(x0 + 1, self.nx, self.px);
        let ya = Self::wrap(y0, self.ny, self.py);
        let yb = Self::wrap(y0 + 1, self.ny, self.py);
        let v00 = c[ya * self.nx + xa];
        let v10 = c[ya * self.nx + xb];
        let v01 = c[yb * self.nx + xa];
        let v11 = c[yb * self.nx + xb];
        let v = (v00 * (1.0 - tx) + v10 * tx) * (1.0 - ty) + (v01 * (1.0 - tx) + v11 * tx) * ty;
        let lo = v00.min(v10).min(v01).min(v11);
        let hi = v00.max(v10).max(v01).max(v11);
        (v, lo, hi)
    }

    fn advect(&self, src: &[Real], dst: &mut [Real], ux: &[Real], uy: &[Real], sign: Real) {
        dst.par_chunks_mut(self.nx).enumerate().for_each(|(y, row)| {
            for (x, out) in row.iter_mut().enumerate() {
                let k = y * self.nx + x;
                *out = self
                    .sample(src, x as Real - sign * ux[k], y as Real - sign * uy[k])
                    .0;
            }
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn uniform_flow_translates_a_blob() {
        let (nx, ny) = (64, 16);
        let mut s = Scalar::new(nx, ny);
        s.periodic_x = true;
        s.fill(|x, _| (-((x as Real - 11.5) / 3.0).powi(2)).exp());
        let ux = vec![0.5; nx * ny];
        let uy = vec![0.0; nx * ny];
        let solid = vec![false; nx * ny];
        for _ in 0..20 {
            s.step(&ux, &uy, &solid);
        }
        // Centre of mass should move by 10 cells (from 11.5 to 21.5).
        let row = &s.c[8 * nx..9 * nx];
        let m: Real = row.iter().sum();
        let com: Real = row.iter().enumerate().map(|(x, v)| x as Real * v).sum::<Real>() / m;
        assert!((com - 21.5).abs() < 0.3, "centre of mass {com}");
        assert!(row.iter().all(|v| (-1e-6..=1.0 + 1e-6).contains(v)), "stays bounded");
    }
}
