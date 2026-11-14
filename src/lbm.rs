//! D2Q9 lattice Boltzmann flow solver.
//!
//! One [`Lbm::step`] is a fused pull-stream + collide pass:
//!
//! 1. every fluid cell *pulls* the post-collision populations of its neighbours
//!    (boundaries and obstacles are resolved during the pull),
//! 2. computes density and velocity (with the Guo half-force shift),
//! 3. optionally raises the relaxation time with the Smagorinsky eddy viscosity computed
//!    locally from the non-equilibrium stress, and
//! 4. relaxes towards equilibrium with Guo forcing. By default the collision is
//!    *regularized* BGK (Latt & Chopard 2006): the non-equilibrium part is rebuilt from its
//!    stress tensor before relaxing, which removes the ghost modes that make plain BGK
//!    break into checkerboard noise as τ → ½. Set `regularized = false` for plain BGK.
//!
//! Rows are processed in parallel with rayon. Populations are stored array-of-structs
//! (`f[cell * 9 + i]`), double-buffered.

use crate::lattice::*;
use crate::Real;
use rayon::prelude::*;
const SQRT_2: Real = std::f64::consts::SQRT_2 as Real;

/// What happens at one edge of the domain.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Boundary {
    /// Wraps to the opposite edge. Both opposite edges must be periodic.
    Periodic,
    /// No-slip stationary wall (halfway bounce-back).
    Wall,
    /// No-slip wall sliding with the given velocity (e.g. a cavity lid).
    MovingWall { ux: Real, uy: Real },
    /// Prescribed velocity: incoming populations are set to equilibrium at ρ = 1. Partly
    /// absorbs pressure waves; a velocity bounce-back inlet is more exact but, paired with a
    /// pressure outlet, traps an organ-pipe acoustic mode that destabilises low-viscosity runs.
    Inlet { ux: Real, uy: Real },
    /// Pressure outlet at ρ = 1: equilibrium at the neighbour's velocity plus its
    /// non-equilibrium part, which lets vortices leave without building up pressure.
    Outflow,
    /// Impermeable, frictionless wall (specular reflection).
    FreeSlip,
}

/// Boundary for each edge. `top` is row `y = 0`, `bottom` is row `y = ny - 1`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Edges {
    pub left: Boundary,
    pub right: Boundary,
    pub top: Boundary,
    pub bottom: Boundary,
}

impl Edges {
    /// Wind tunnel blowing left → right with free-slip side walls.
    pub fn channel_x(u: Real) -> Self {
        Edges {
            left: Boundary::Inlet { ux: u, uy: 0.0 },
            right: Boundary::Outflow,
            top: Boundary::FreeSlip,
            bottom: Boundary::FreeSlip,
        }
    }

    /// Wind tunnel blowing top → bottom (down the screen) with free-slip side walls.
    pub fn channel_down(u: Real) -> Self {
        Edges {
            left: Boundary::FreeSlip,
            right: Boundary::FreeSlip,
            top: Boundary::Inlet { ux: 0.0, uy: u },
            bottom: Boundary::Outflow,
        }
    }

    pub fn periodic() -> Self {
        Edges {
            left: Boundary::Periodic,
            right: Boundary::Periodic,
            top: Boundary::Periodic,
            bottom: Boundary::Periodic,
        }
    }

    pub fn closed_box() -> Self {
        Edges {
            left: Boundary::Wall,
            right: Boundary::Wall,
            top: Boundary::Wall,
            bottom: Boundary::Wall,
        }
    }

    pub fn periodic_x(&self) -> bool {
        self.left == Boundary::Periodic
    }

    pub fn periodic_y(&self) -> bool {
        self.top == Boundary::Periodic
    }

    fn validate(&self) {
        assert_eq!(
            self.left == Boundary::Periodic,
            self.right == Boundary::Periodic,
            "left and right must both be periodic or neither"
        );
        assert_eq!(
            self.top == Boundary::Periodic,
            self.bottom == Boundary::Periodic,
            "top and bottom must both be periodic or neither"
        );
    }
}

pub struct Lbm {
    pub nx: usize,
    pub ny: usize,
    f: Vec<Real>,
    f2: Vec<Real>,
    /// Obstacle cells. Change with [`Lbm::set_solid_mask`] or [`Lbm::set_solid`].
    solid: Vec<bool>,
    pub rho: Vec<Real>,
    pub ux: Vec<Real>,
    pub uy: Vec<Real>,
    /// Molecular relaxation time, τ = 3ν + ½.
    pub tau: Real,
    /// Smagorinsky constant C_s (0 disables LES). Typical 0.1–0.18.
    pub smagorinsky: Real,
    /// Regularized BGK collision (default) instead of plain BGK.
    pub regularized: bool,
    /// Optional per-cell addition to τ: absorbing sponge layers near inlets and outlets.
    pub sponge: Option<Vec<Real>>,
    /// Uniform body force per unit volume.
    pub force: [Real; 2],
    /// Optional per-cell body force added to `force` (e.g. buoyancy).
    pub force_field: Option<Vec<[Real; 2]>>,
    pub edges: Edges,
    /// Force exerted by the fluid on all obstacle cells during the last step (momentum exchange).
    pub obstacle_force: [f64; 2],
    pub time: u64,
    /// Optional shape of the inlet velocity along the inlet edge: entry `k` multiplies the inlet
    /// velocity at row `k` (left/right inlets) or column `k` (top/bottom inlets). Used for the
    /// parabolic inflow of channel benchmarks. CPU solver only.
    pub inlet_profile: Option<Vec<Real>>,
    /// When true, inlet populations are set to equilibrium at the inlet cell's own density
    /// instead of ρ = 1. That fixes the mass flux exactly (needed for benchmarks whose channel
    /// carries a pressure drop), but the inlet then reflects sound like a hard wall, so it suits
    /// low-Reynolds, well-damped runs. CPU solver only.
    pub inlet_local_density: bool,
    /// Wall distances for interpolated bounce-back on curved obstacles. Cleared whenever the
    /// solid mask changes.
    walls: Option<WallLinks>,
}

/// Where each obstacle link is cut by the true wall, for Bouzidi–Firdaouss–Lallemand (2001)
/// interpolated bounce-back.
///
/// For a fluid cell x_f and a direction i whose upstream neighbour x_f − c_i is solid, `q` is
/// the fraction of the link from x_f towards x_f − c_i at which the wall lies (0 < q ≤ 1).
/// Halfway bounce-back is the special case q = ½ everywhere.
#[derive(Clone, Debug, Default)]
pub struct WallLinks {
    /// Fluid cell index → slot in `q`.
    slot: std::collections::HashMap<u32, u32>,
    q: Vec<[Real; Q]>,
}

impl WallLinks {
    #[inline]
    fn get(&self, idx: usize, i: usize) -> Option<Real> {
        self.slot.get(&(idx as u32)).map(|&k| self.q[k as usize][i])
    }

    /// Number of fluid cells that touch the wall.
    pub fn cells(&self) -> usize {
        self.q.len()
    }

    /// All (cell, direction, q) triples, for inspection and tests.
    pub fn links(&self) -> impl Iterator<Item = (usize, usize, Real)> + '_ {
        self.slot.iter().flat_map(move |(&c, &k)| {
            (1..Q).filter_map(move |i| {
                let q = self.q[k as usize][i];
                (q > 0.0).then_some((c as usize, i, q))
            })
        })
    }
}

struct Ctx<'a> {
    f: &'a [Real],
    solid: &'a [bool],
    walls: Option<&'a WallLinks>,
    profile: Option<&'a [Real]>,
    local_rho: bool,
    nx: i32,
    ny: i32,
    edges: Edges,
    px: bool,
    py: bool,
}

impl Ctx<'_> {
    /// Population travelling in direction `i` that arrives at cell (x, y) this step.
    /// The bool is true when it bounced off an obstacle cell (counts toward the obstacle force).
    #[inline(always)]
    fn fetch<const SPECIAL: bool>(&self, i: usize, x: i32, y: i32, idx: usize) -> (Real, bool) {
        let (nx, ny) = (self.nx, self.ny);
        let mut sx = x - CX[i];
        let mut sy = y - CY[i];
        if self.px {
            sx = sx.rem_euclid(nx);
        }
        if self.py {
            sy = sy.rem_euclid(ny);
        }
        let out_x = sx < 0 || sx >= nx;
        let out_y = sy < 0 || sy >= ny;
        let own_bounce = self.f[idx * Q + OPP[i]];
        if !out_x && !out_y {
            let s = (sy * nx + sx) as usize;
            if self.solid[s] {
                if SPECIAL {
                    return (self.bounce(i, x, y, idx, own_bounce), true);
                }
                return (own_bounce, true);
            }
            return (self.f[s * Q + i], false);
        }
        let b = if out_y {
            if sy < 0 {
                self.edges.top
            } else {
                self.edges.bottom
            }
        } else if sx < 0 {
            self.edges.left
        } else {
            self.edges.right
        };
        let v = match b {
            Boundary::Wall | Boundary::Periodic => own_bounce,
            Boundary::Inlet { ux, uy } => {
                if SPECIAL {
                    self.inlet_shaped(i, sx.clamp(0, nx - 1), sy.clamp(0, ny - 1), idx, out_y, ux, uy)
                } else {
                    feq(i, 1.0, ux, uy)
                }
            }
            Boundary::MovingWall { ux, uy } => {
                own_bounce + 6.0 * W[i] * (CXR[i] * ux + CYR[i] * uy)
            }
            Boundary::Outflow => {
                let s = (sy.clamp(0, ny - 1) * nx + sx.clamp(0, nx - 1)) as usize;
                let s = if self.solid[s] { idx } else { s };
                let g = &self.f[s * Q..s * Q + Q];
                let (mut rho, mut mx, mut my) = (0.0, 0.0, 0.0);
                for k in 0..Q {
                    rho += g[k];
                    mx += CXR[k] * g[k];
                    my += CYR[k] * g[k];
                }
                let (ux, uy) = (mx / rho, my / rho);
                feq(i, 1.0, ux, uy) + g[i] - feq(i, rho, ux, uy)
            }
            Boundary::FreeSlip => {
                let (j, cx, cy) = if out_y {
                    (FLIP_Y[i], sx.clamp(0, nx - 1), y)
                } else {
                    (FLIP_X[i], x, sy.clamp(0, ny - 1))
                };
                let s = (cy * nx + cx) as usize;
                if self.solid[s] {
                    own_bounce
                } else {
                    self.f[s * Q + j]
                }
            }
        };
        (v, false)
    }

    #[cold]
    #[inline(never)]
    #[allow(clippy::too_many_arguments)]
    /// Inlet population for direction `i`: equilibrium at the profile velocity of the ghost
    /// node (x, y) the population comes from, so diagonal links see the profile one cell over.
    fn inlet_shaped(&self, i: usize, x: i32, y: i32, idx: usize, out_y: bool, ux: Real, uy: Real) -> Real {
        let k = match self.profile {
            Some(p) => p[if out_y { x } else { y } as usize],
            None => 1.0,
        };
        let rho = if self.local_rho { self.f[idx * Q..idx * Q + Q].iter().sum() } else { 1.0 };
        feq(i, rho, k * ux, k * uy)
    }

    /// Population arriving in direction `i` at fluid cell (x, y) whose upstream neighbour is
    /// solid. Halfway bounce-back, or Bouzidi's linear interpolation when the wall position is
    /// known:
    ///
    /// * q < ½: f_i = 2q·f*_ī(x_f) + (1 − 2q)·f*_ī(x_f + c_i)
    /// * q ≥ ½: f_i = f*_ī(x_f)/(2q) + (2q − 1)/(2q)·f*_i(x_f)
    ///
    /// where f* are post-collision values and ī is the opposite direction. When the second
    /// fluid node x_f + c_i is missing (a thin gap) it falls back to halfway bounce-back.
    #[inline]
    fn bounce(&self, i: usize, x: i32, y: i32, idx: usize, own_bounce: Real) -> Real {
        match self.walls {
            None => own_bounce,
            Some(_) => self.bounce_curved(i, x, y, idx, own_bounce),
        }
    }

    #[cold]
    #[inline(never)]
    fn bounce_curved(&self, i: usize, x: i32, y: i32, idx: usize, own_bounce: Real) -> Real {
        let Some(q) = self.walls.and_then(|w| w.get(idx, i)) else {
            return own_bounce;
        };
        if q <= 0.0 {
            return own_bounce;
        }
        let o = OPP[i];
        if q >= 0.5 {
            let a = 0.5 / q;
            return a * own_bounce + (1.0 - a) * self.f[idx * Q + i];
        }
        let mut fx = x + CX[i];
        let mut fy = y + CY[i];
        if self.px {
            fx = fx.rem_euclid(self.nx);
        }
        if self.py {
            fy = fy.rem_euclid(self.ny);
        }
        if fx < 0 || fy < 0 || fx >= self.nx || fy >= self.ny {
            return own_bounce;
        }
        let s = (fy * self.nx + fx) as usize;
        if self.solid[s] {
            return own_bounce;
        }
        2.0 * q * own_bounce + (1.0 - 2.0 * q) * self.f[s * Q + o]
    }
}

impl Lbm {
    pub fn new(nx: usize, ny: usize, nu: Real, edges: Edges) -> Self {
        assert!(nx >= 3 && ny >= 3, "grid must be at least 3x3");
        edges.validate();
        let n = nx * ny;
        let eq = equilibrium(1.0, 0.0, 0.0);
        let f: Vec<Real> = (0..n * Q).map(|k| eq[k % Q]).collect();
        let mut s = Lbm {
            nx,
            ny,
            f2: f.clone(),
            f,
            solid: vec![false; n],
            rho: vec![1.0; n],
            ux: vec![0.0; n],
            uy: vec![0.0; n],
            tau: 1.0,
            smagorinsky: 0.0,
            regularized: true,
            sponge: None,
            force: [0.0; 2],
            force_field: None,
            edges,
            obstacle_force: [0.0; 2],
            time: 0,
            inlet_profile: None,
            inlet_local_density: false,
            walls: None,
        };
        s.set_viscosity(nu);
        s
    }

    pub fn set_viscosity(&mut self, nu: Real) {
        assert!(nu > 0.0, "viscosity must be positive (got {nu})");
        self.tau = 3.0 * nu + 0.5;
    }

    pub fn viscosity(&self) -> Real {
        (self.tau - 0.5) / 3.0
    }

    #[inline]
    pub fn idx(&self, x: usize, y: usize) -> usize {
        y * self.nx + x
    }

    pub fn solid(&self) -> &[bool] {
        &self.solid
    }

    /// All populations after the last step, array-of-structs: `f[cell * 9 + i]`.
    pub fn f(&self) -> &[Real] {
        &self.f
    }

    pub fn is_solid(&self, x: usize, y: usize) -> bool {
        self.solid[self.idx(x, y)]
    }

    /// Set every cell to equilibrium at the density and velocity returned by `g(x, y)`.
    pub fn init(&mut self, mut g: impl FnMut(usize, usize) -> (Real, Real, Real)) {
        for y in 0..self.ny {
            for x in 0..self.nx {
                let k = self.idx(x, y);
                let (r, u, v) = if self.solid[k] { (1.0, 0.0, 0.0) } else { g(x, y) };
                let eq = equilibrium(r, u, v);
                self.f[k * Q..k * Q + Q].copy_from_slice(&eq);
                self.f2[k * Q..k * Q + Q].copy_from_slice(&eq);
                self.rho[k] = r;
                self.ux[k] = u;
                self.uy[k] = v;
            }
        }
    }

    pub fn set_solid_mask(&mut self, mask: Vec<bool>) {
        assert_eq!(mask.len(), self.nx * self.ny, "mask size mismatch");
        for (k, &s) in mask.iter().enumerate() {
            if s != self.solid[k] {
                self.reset_cell(k);
            }
        }
        self.solid = mask;
        self.walls = None;
    }

    /// Switch obstacles from staircase (halfway) bounce-back to interpolated bounce-back.
    /// `inside(x, y)` says whether a point in grid coordinates (cell (i, j) spans
    /// [i, i+1] × [j, j+1]) is inside the obstacle; it must agree with the solid mask at cell
    /// centres. The wall crossing on every fluid–solid link is found by bisection, so any shape
    /// works. Returns the number of links whose wall position was found.
    pub fn set_curved_walls(&mut self, inside: impl Fn(f64, f64) -> bool + Sync) -> usize {
        let (nx, ny) = (self.nx as i32, self.ny as i32);
        let (px, py) = (self.edges.periodic_x(), self.edges.periodic_y());
        let solid = &self.solid;
        let rows: Vec<Vec<(u32, [Real; Q])>> = (0..ny)
            .into_par_iter()
            .map(|y| {
                let mut out = Vec::new();
                for x in 0..nx {
                    let idx = (y * nx + x) as usize;
                    if solid[idx] {
                        continue;
                    }
                    let mut q = [0.0 as Real; Q];
                    let mut any = false;
                    for i in 1..Q {
                        let (mut sx, mut sy) = (x - CX[i], y - CY[i]);
                        if px {
                            sx = sx.rem_euclid(nx);
                        }
                        if py {
                            sy = sy.rem_euclid(ny);
                        }
                        if sx < 0 || sy < 0 || sx >= nx || sy >= ny || !solid[(sy * nx + sx) as usize] {
                            continue;
                        }
                        // Segment from this cell's centre to the solid neighbour's centre (unwrapped).
                        let (x0, y0) = (x as f64 + 0.5, y as f64 + 0.5);
                        let (dx, dy) = (-CX[i] as f64, -CY[i] as f64);
                        let (mut lo, mut hi) = (0.0f64, 1.0f64);
                        if inside(x0, y0) || !inside(x0 + dx, y0 + dy) {
                            q[i] = 0.5; // inconsistent with the mask: keep halfway bounce-back
                        } else {
                            for _ in 0..48 {
                                let m = 0.5 * (lo + hi);
                                if inside(x0 + m * dx, y0 + m * dy) {
                                    hi = m;
                                } else {
                                    lo = m;
                                }
                            }
                            q[i] = (0.5 * (lo + hi)).max(1e-6) as Real;
                        }
                        any = true;
                    }
                    if any {
                        out.push((idx as u32, q));
                    }
                }
                out
            })
            .collect();
        let mut w = WallLinks::default();
        for (idx, q) in rows.into_iter().flatten() {
            w.slot.insert(idx, w.q.len() as u32);
            w.q.push(q);
        }
        let n = w.links().count();
        self.walls = Some(w);
        n
    }

    /// Interpolated-bounce-back wall data, if [`Lbm::set_curved_walls`] was called since the
    /// mask last changed.
    pub fn curved_walls(&self) -> Option<&WallLinks> {
        self.walls.as_ref()
    }

    /// The nine populations f_i of one cell after the last step.
    pub fn populations(&self, x: usize, y: usize) -> [Real; Q] {
        let k = self.idx(x, y) * Q;
        let mut out = [0.0; Q];
        out.copy_from_slice(&self.f[k..k + Q]);
        out
    }

    /// Add or remove a single obstacle cell (used by the live viewer's brush).
    pub fn set_solid(&mut self, x: usize, y: usize, s: bool) {
        let k = self.idx(x, y);
        if self.solid[k] != s {
            self.solid[k] = s;
            self.reset_cell(k);
            self.walls = None;
        }
    }

    fn reset_cell(&mut self, k: usize) {
        let eq = equilibrium(1.0, 0.0, 0.0);
        self.f[k * Q..k * Q + Q].copy_from_slice(&eq);
        self.f2[k * Q..k * Q + Q].copy_from_slice(&eq);
        self.rho[k] = 1.0;
        self.ux[k] = 0.0;
        self.uy[k] = 0.0;
    }

    /// True when density and velocity are finite and density is positive everywhere.
    pub fn is_healthy(&self) -> bool {
        self.rho
            .par_iter()
            .zip(self.ux.par_iter())
            .all(|(r, u)| r.is_finite() && *r > 0.0 && u.is_finite())
    }

    pub fn max_speed(&self) -> Real {
        self.ux
            .par_iter()
            .zip(self.uy.par_iter())
            .map(|(u, v)| (u * u + v * v).sqrt())
            .reduce(|| 0.0, Real::max)
    }

    /// Advance one time step.
    pub fn step(&mut self) {
        // The plain kernel is compiled separately from the one with curved walls or a shaped
        // inlet, so the common case pays nothing for them.
        if self.walls.is_some() || self.inlet_profile.is_some() || self.inlet_local_density {
            self.step_impl::<true>()
        } else {
            self.step_impl::<false>()
        }
    }

    fn step_impl<const SPECIAL: bool>(&mut self) {
        let nx = self.nx;
        let ctx = Ctx {
            f: &self.f,
            solid: &self.solid,
            walls: self.walls.as_ref(),
            profile: self.inlet_profile.as_deref(),
            local_rho: self.inlet_local_density,
            nx: nx as i32,
            ny: self.ny as i32,
            edges: self.edges,
            px: self.edges.periodic_x(),
            py: self.edges.periodic_y(),
        };
        let solid = &self.solid;
        let tau = self.tau;
        let cs2 = self.smagorinsky * self.smagorinsky;
        let reg = self.regularized;
        let sponge = self.sponge.as_deref();
        let g = self.force;
        let ff = self.force_field.as_deref();
        let eq0 = equilibrium(1.0, 0.0, 0.0);

        let total = self
            .f2
            .par_chunks_mut(nx * Q)
            .zip(self.rho.par_chunks_mut(nx))
            .zip(self.ux.par_chunks_mut(nx))
            .zip(self.uy.par_chunks_mut(nx))
            .enumerate()
            .map(|(y, (((fo, rr), uxr), uyr))| {
                let mut acc = [0.0f64; 2];
                for x in 0..nx {
                    let idx = y * nx + x;
                    let out = &mut fo[x * Q..x * Q + Q];
                    if solid[idx] {
                        out.copy_from_slice(&eq0);
                        rr[x] = 1.0;
                        uxr[x] = 0.0;
                        uyr[x] = 0.0;
                        continue;
                    }
                    let mut fi = [0.0 as Real; Q];
                    let mut hit = 0u16;
                    for (i, slot) in fi.iter_mut().enumerate() {
                        let (v, h) = ctx.fetch::<SPECIAL>(i, x as i32, y as i32, idx);
                        *slot = v;
                        if h {
                            hit |= 1 << i;
                        }
                    }

                    let mut rho = 0.0;
                    let mut mx = 0.0;
                    let mut my = 0.0;
                    for i in 0..Q {
                        rho += fi[i];
                        mx += CXR[i] * fi[i];
                        my += CYR[i] * fi[i];
                    }
                    let (fx, fy) = match ff {
                        Some(v) => (g[0] + v[idx][0], g[1] + v[idx][1]),
                        None => (g[0], g[1]),
                    };
                    let inv = 1.0 / rho;
                    let ux = (mx + 0.5 * fx) * inv;
                    let uy = (my + 0.5 * fy) * inv;
                    let fe = equilibrium(rho, ux, uy);

                    // Raw non-equilibrium stress Π = Σ c c (f − f_eq). The regularized collision
                    // rebuilds f_neq from exactly this Π (and the first moment below), so it
                    // reproduces BGK's hydrodynamics; the strain rate for the eddy viscosity
                    // also needs the Guo correction ½(F u + u F).
                    let (mut pxx, mut pyy, mut pxy) = (0.0, 0.0, 0.0);
                    if cs2 > 0.0 || reg {
                        for i in 0..Q {
                            let d = fi[i] - fe[i];
                            pxx += CXR[i] * CXR[i] * d;
                            pyy += CYR[i] * CYR[i] * d;
                            pxy += CXR[i] * CYR[i] * d;
                        }
                    }
                    let t0 = sponge.map_or(tau, |s| tau + s[idx]);
                    let mut t = t0;
                    if cs2 > 0.0 {
                        let (sxx, syy, sxy) = (pxx + fx * ux, pyy + fy * uy, pxy + 0.5 * (fx * uy + fy * ux));
                        let q = (sxx * sxx + syy * syy + 2.0 * sxy * sxy).sqrt();
                        t = 0.5 * (t0 + (t0 * t0 + 18.0 * SQRT_2 * cs2 * q * inv).sqrt());
                    }
                    let omega = 1.0 / t;
                    let forced = fx != 0.0 || fy != 0.0;
                    let pref = 1.0 - 0.5 * omega;
                    let keep = 1.0 - omega;
                    for i in 0..Q {
                        let (cx, cy) = (CXR[i], CYR[i]);
                        let mut v = if reg {
                            // f_neq rebuilt from its first and second Hermite moments. The
                            // first moment Σ c f_neq = −F/2 is nonzero under forcing because
                            // f_eq carries the half-force velocity; dropping it would leave
                            // the momentum gain at (3 − ω)F/2 instead of F.
                            let third = 1.0 / 3.0;
                            fe[i]
                                + keep
                                    * W[i]
                                    * (4.5
                                        * ((cx * cx - third) * pxx + (cy * cy - third) * pyy + 2.0 * cx * cy * pxy)
                                        - 1.5 * (cx * fx + cy * fy))
                        } else {
                            fi[i] - omega * (fi[i] - fe[i])
                        };
                        if forced {
                            let cu = cx * ux + cy * uy;
                            v += pref
                                * W[i]
                                * (3.0 * ((cx - ux) * fx + (cy - uy) * fy)
                                    + 9.0 * cu * (cx * fx + cy * fy));
                        }
                        out[i] = v;
                    }
                    rr[x] = rho;
                    uxr[x] = ux;
                    uyr[x] = uy;

                    // Momentum exchange: each wall link sends f*_ī out along c_ī and receives f_i
                    // back along c_i, so the wall gains −c_i (f*_ī + f_i).
                    if hit != 0 {
                        let own = &ctx.f[idx * Q..idx * Q + Q];
                        for i in 0..Q {
                            if hit & (1 << i) != 0 {
                                let m = if SPECIAL { (own[OPP[i]] + fi[i]) as f64 } else { 2.0 * fi[i] as f64 };
                                acc[0] -= m * CX[i] as f64;
                                acc[1] -= m * CY[i] as f64;
                            }
                        }
                    }
                }
                acc
            })
            .reduce(|| [0.0; 2], |a, b| [a[0] + b[0], a[1] + b[1]]);

        std::mem::swap(&mut self.f, &mut self.f2);
        self.obstacle_force = total;
        self.time += 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn periodic_box_conserves_mass_and_momentum() {
        let mut s = Lbm::new(32, 24, 0.05, Edges::periodic());
        s.init(|x, y| {
            let u = 0.03 * (x as Real * 0.3).sin();
            let v = 0.02 * (y as Real * 0.4).cos();
            (1.0, u, v)
        });
        let mass0: f64 = s.rho.iter().map(|&r| r as f64).sum();
        let mom0: f64 = (0..s.rho.len()).map(|k| (s.rho[k] * s.ux[k]) as f64).sum();
        for _ in 0..200 {
            s.step();
        }
        let mass: f64 = s.rho.iter().map(|&r| r as f64).sum();
        let mom: f64 = (0..s.rho.len()).map(|k| (s.rho[k] * s.ux[k]) as f64).sum();
        assert!((mass - mass0).abs() / mass0 < 1e-5, "mass drift {mass0} -> {mass}");
        assert!((mom - mom0).abs() < 1e-3, "momentum drift {mom0} -> {mom}");
    }

    #[test]
    fn closed_box_at_rest_stays_at_rest() {
        let mut s = Lbm::new(16, 16, 0.1, Edges::closed_box());
        for _ in 0..100 {
            s.step();
        }
        assert!(s.max_speed() < 1e-6);
    }
}
