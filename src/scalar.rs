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
    /// Values held on the walls half a cell outside the first and last rows (y = −½ and
    /// y = ny − ½), where halfway bounce-back puts the no-slip walls. Second order: the cell
    /// beyond the wall is the ghost 2·value − c of the cell inside.
    pub wall_y: Option<[Real; 2]>,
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
            wall_y: None,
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
        let g = Grid { nx: self.nx, ny: self.ny, px: self.periodic_x, py: self.periodic_y, wall: self.wall_y };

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
                    let (up, down) = if y > 0 && y + 1 < g.ny {
                        (b[k - g.nx], b[k + g.nx])
                    } else {
                        (g.at(b, x, y as i64 - 1), g.at(b, x, y as i64 + 1))
                    };
                    let lap = b[g.nb(x, y, -1, 0)] + b[g.nb(x, y, 1, 0)] + up + down - 4.0 * b[k];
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
    wall: Option<[Real; 2]>,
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

    /// Value at column x (in range) and row y, which may lie one row beyond either edge: the
    /// periodic or clamped neighbour, or the ghost across a held wall.
    #[inline]
    fn at(&self, c: &[Real], x: usize, y: i64) -> Real {
        match self.wall {
            Some([lo, _]) if y < 0 => 2.0 * lo - c[x],
            Some([_, hi]) if y >= self.ny as i64 => 2.0 * hi - c[(self.ny - 1) * self.nx + x],
            _ => c[Self::wrap(y, self.ny, self.py) * self.nx + x],
        }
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
        let (v00, v10, v01, v11) = if y0 >= 0 && y0 + 1 < self.ny as i64 {
            let (ra, rb) = (y0 as usize * self.nx, (y0 as usize + 1) * self.nx);
            (c[ra + xa], c[ra + xb], c[rb + xa], c[rb + xb])
        } else {
            // Past an edge: wrapped or clamped rows, or with held walls the ghost row, which the
            // stencil may reach by one row and no further.
            let y0 = if self.wall.is_some() { y0.clamp(-1, self.ny as i64 - 1) } else { y0 };
            (self.at(c, xa, y0), self.at(c, xb, y0), self.at(c, xa, y0 + 1), self.at(c, xb, y0 + 1))
        };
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

    #[test]
    fn held_walls_conduct_linearly() {
        // Walls at y = −½ (value 0) and y = ny − ½ (value 1): with no flow the steady state is
        // the straight line through them, c = (y + ½)/ny, and it is exact on the grid.
        let (nx, ny) = (8, 10);
        let mut s = Scalar::new(nx, ny);
        s.periodic_x = true;
        s.diffusivity = 0.2;
        s.wall_y = Some([0.0, 1.0]);
        let zero = vec![0.0; nx * ny];
        let solid = vec![false; nx * ny];
        for _ in 0..4000 {
            s.step(&zero, &zero, &solid);
        }
        for y in 0..ny {
            let want = (y as Real + 0.5) / ny as Real;
            assert!((s.c[y * nx + 3] - want).abs() < 1e-5, "row {y}: {} against {want}", s.c[y * nx + 3]);
        }
    }
}
