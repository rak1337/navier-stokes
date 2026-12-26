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
//!    break into checkerboard noise as τ → ½. [`Collision::Bgk`] gives plain BGK, and
//!    [`Collision::Trt`] the two-relaxation-time collision of Ginzburg, which relaxes the even
//!    and odd parts of f at separate rates tied by the "magic" parameter Λ.
//!
//! Rows are processed in parallel with rayon. Populations are stored array-of-structs
//! (`f[cell * 9 + i]`), double-buffered, and shifted by their rest value: the solver keeps
//! f_i − w_i, as Lehmann et al. (2022) do. A population is w_i plus a deviation of order u or
//! less, so the unshifted value spends most of a 32-bit float's 24 bits on the constant w_i.
//! Every operation in the step is affine in f with weights that sum to one over directions of
//! equal w_i, or is written in terms of δρ = ρ − 1 ([`feq_shifted`],
//! [`equilibrium_momentum`]), so the shift changes no formula, only the round-off.

use crate::lattice::*;
use crate::Real;
use rayon::prelude::*;
const SQRT_2: Real = std::f64::consts::SQRT_2 as Real;

/// Collision operator.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Collision {
    /// Single-relaxation-time BGK.
    Bgk,
    /// Regularized BGK (Latt & Chopard 2006), the default.
    Regularized,
    /// Two-relaxation-time collision (Ginzburg 2005). The even part of f relaxes with τ (which
    /// sets the viscosity) and the odd part with τ⁻ = ½ + Λ/(τ − ½). For steady flows the
    /// solution at fixed Λ depends on τ only through the physical parameters, so the effective
    /// position of bounce-back walls no longer moves with the viscosity. Λ = 3/16 puts halfway
    /// bounce-back exactly halfway for Poiseuille flow.
    Trt { magic: Real },
}

impl Collision {
    /// TRT with Λ = 3/16.
    pub const TRT: Collision = Collision::Trt { magic: 3.0 / 16.0 };

    /// Parse `bgk`, `rbgk` (or `regularized`), `trt` (Λ = 3/16) or `trt:<Λ>`.
    pub fn parse(s: &str) -> Result<Self, String> {
        match s {
            "bgk" => Ok(Collision::Bgk),
            "rbgk" | "regularized" => Ok(Collision::Regularized),
            "trt" => Ok(Collision::TRT),
            _ => match s.strip_prefix("trt:").map(str::parse::<f64>) {
                Some(Ok(m)) if m > 0.0 => Ok(Collision::Trt { magic: m as Real }),
                _ => Err(format!(
                    "unknown collision {s}: use bgk, rbgk, trt or trt:<magic>"
                )),
            },
        }
    }

    pub fn name(&self) -> String {
        match self {
            Collision::Bgk => "bgk".into(),
            Collision::Regularized => "rbgk".into(),
            Collision::Trt { magic } => format!("trt:{magic}"),
        }
    }
}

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

#[derive(Clone)]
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
    /// Collision operator (regularized BGK by default).
    pub collision: Collision,
    /// Optional per-cell addition to τ: absorbing sponge layers near inlets and outlets.
    pub sponge: Option<Vec<Real>>,
    /// Uniform body force per unit volume.
    pub force: [Real; 2],
    /// Optional per-cell body force added to `force` (e.g. buoyancy).
    pub force_field: Option<Vec<[Real; 2]>>,
    /// Work on blocks of [`LANES`] cells where no wall or edge is near (on by default). Turning it
    /// off runs every cell through the scalar loop; the results are bit-identical either way.
    pub lanes: bool,
    pub edges: Edges,
    /// Force exerted by the fluid on all obstacle cells during the last step (momentum exchange).
    pub obstacle_force: [f64; 2],
    pub time: u64,
    /// Optional shape of the inlet velocity along the inlet edge: entry `k` multiplies the inlet
    /// velocity at row `k` (left/right inlets) or column `k` (top/bottom inlets). Used for the
    /// parabolic inflow of channel benchmarks.
    pub inlet_profile: Option<Vec<Real>>,
    /// When true, inlet populations are set to equilibrium at the inlet cell's own density
    /// instead of ρ = 1. That fixes the mass flux exactly (needed for benchmarks whose channel
    /// carries a pressure drop), but the inlet then reflects sound like a hard wall, so it suits
    /// low-Reynolds, well-damped runs.
    pub inlet_local_density: bool,
    /// When set to a rate α, inlet populations use a low-passed copy of the inlet cells'
    /// density, ρ_in ← ρ_in + α(ρ − ρ_in) each step, instead of the instantaneous one. For
    /// α well below the channel's acoustic frequency the inlet holds its density through a
    /// sound wave, as the ρ = 1 inlet does, so it does not trap an organ-pipe mode; over many
    /// periods ρ_in follows the pressure the channel needs, so the flux stays right. Overrides
    /// `inlet_local_density`. One inlet edge at a time.
    pub inlet_density_filter: Option<Real>,
    /// The filtered inlet density, by row (left/right inlets) or column (top/bottom). Kept in
    /// f64: at small α the f32 update α(ρ − ρ_in) rounds to zero while ρ_in is still ~1e-3 off.
    inlet_rho: Vec<f64>,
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
    scheme: WallScheme,
    /// Weight β of the previous step's halfway term in [`WallScheme::CliDamped`] (0 elsewhere).
    lag: Real,
    /// If positive, the lag on a link with wall distance q is min(`lag`, `lag_slope`·q,
    /// `lag_top`·(1 − q)), or min(`lag`, `lag_slope`·q) when `lag_top` is 0. If 0, the lag is
    /// `lag` on every link.
    lag_slope: Real,
    /// Slope of the cap near q = 1; see `lag_slope`.
    lag_top: Real,
    /// If positive, on links with q > ½ the lag is also capped at `lag_visc`·(τ − ½)/(2q − 1),
    /// which keeps the gap modes of a nearly inviscid fluid damped (§8.7). 0 drops that cap.
    lag_visc: Real,
    /// f*_ī(x_f) of the previous step on every link, used when `lag` is non-zero.
    prev: Vec<[Real; Q]>,
    /// Weight 1 − I of the pre-collision value in the neighbour term of CLI, after the LI+ flag
    /// I(t) of Ginzburg et al. (2023, Eq. 21). 0 (the default) is plain CLI.
    nb_lag: Real,
    /// Pre-collision populations of every wall cell at the time of the populations in `f`,
    /// used by [`WallScheme::Mguli`], [`WallScheme::Mgdli`] and a non-zero `nb_lag`.
    pre: Vec<[Real; Q]>,
    /// Moving walls: 6w_i(c_i·u_w) on every cut link, with u_w the wall velocity where the
    /// link crosses the wall. Empty for walls at rest. See [`Lbm::set_wall_velocity`].
    uw: Vec<[Real; Q]>,
}

/// How an interpolated bounce-back link uses its wall distance q.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum WallScheme {
    /// Bouzidi–Firdaouss–Lallemand (2001): two linear formulas, split at q = ½.
    #[default]
    Bouzidi,
    /// Ginzburg–d'Humières (2003) central linear interpolation, one formula for all q:
    /// f_i = f*_ī(x_f) + κ·(f*_ī(x_f + c_i) − f*_i(x_f)) with κ = (1 − 2q)/(1 + 2q).
    /// Its coefficients act on the antisymmetric part only, so with TRT at fixed Λ the
    /// steady solution does not depend on τ.
    Cli,
    /// CLI with the halfway term spread over two steps:
    /// f_i(t+1) = (1 − β)·f*_ī(x_f, t) + β·f*_ī(x_f, t−1) + κ·(f*_ī(x_f + c_i, t) − f*_i(x_f, t)),
    /// β = min(¼, 2q, 1 − q) on a link with wall distance q, and for q > ½ also at most
    /// 8(τ − ½)/(2q − 1), which binds only below τ ≈ 0.516. A steady state is exactly plain CLI's
    /// whatever β is, so it keeps CLI's τ-independence. The lag damps the staggered-momentum
    /// mode (j_x ∝ (−1)^(x+t)), which plain CLI leaves neutral at rest and amplifies at a rate
    /// ∝ u² once the fluid moves. A fixed β = ¼ is unstable at τ ≥ 1.7 on links with small q
    /// (≤ 0.04 at τ = 4); capping it at 2q removes that up to τ = 32 at least. Near q = 1 the
    /// lag amplifies low-frequency sound when β > 4(1 − q)/(1 + 2q), which shows as a growing
    /// gap mode at τ ≈ 0.505; the 1 − q cap stays inside that bound. As τ → ½ the stable lag on
    /// q > ½ links shrinks ∝ (τ − ½), which the viscous cap follows. See
    /// `docs/verification.md` §8.3 and §8.7.
    CliDamped,
    /// Ginzburg's MGULI (Ginzburg et al. 2008, 2023, Eq. 48): Bouzidi's q < ½ formula used for
    /// every q plus a local correction, f_i = 2q·f*_ī(x_f) + (1 − 2q)·f*_ī(x_f + c_i) +
    /// (1 − 2q)·n̂⁻, where n̂⁻ = ½[(f*_ī − f*_i) − (f_ī − f_i)](x_f) is the collision's change
    /// of the link's antisymmetric part. The correction makes its steady state CLI's. Its
    /// halfway weight is not 1, so it supports no staggered invariant. For comparison studies.
    Mguli,
    /// Ginzburg's MGDLI: Bouzidi's q ≥ ½ formula for every q plus the same kind of correction,
    /// f_i = f*_ī(x_f)/(2q) + (1 − 1/(2q))·f*_i(x_f) + (1 − 1/(2q))·n̂⁻. Single-node.
    Mgdli,
    /// MGULI for q < ½ and MGDLI for q ≥ ½, the range where each is stable at rest.
    Mgli,
}

impl WallScheme {
    fn is_cli(self) -> bool {
        matches!(self, WallScheme::Cli | WallScheme::CliDamped)
    }

    fn is_mg(self) -> bool {
        matches!(self, WallScheme::Mguli | WallScheme::Mgdli | WallScheme::Mgli)
    }
}

impl WallLinks {
    /// The lag β on a link with wall distance q; see `lag_slope`.
    #[inline(always)]
    fn lag_at(&self, q: Real, tau: Real) -> Real {
        if self.lag_slope <= 0.0 {
            return self.lag;
        }
        let mut b = self.lag.min(self.lag_slope * q);
        if self.lag_top > 0.0 {
            b = b.min(self.lag_top * (1.0 - q));
        }
        if self.lag_visc > 0.0 && q > 0.5 {
            b = b.min(self.lag_visc * (tau - 0.5) / (2.0 * q - 1.0));
        }
        b
    }

    /// Whether the rule reads the previous step's pre-collision populations.
    fn needs_pre(&self) -> bool {
        self.scheme.is_mg() || (self.scheme.is_cli() && self.nb_lag != 0.0)
    }
}

impl WallLinks {
    #[inline]
    fn get(&self, idx: usize, i: usize) -> Option<(usize, Real)> {
        self.slot.get(&(idx as u32)).map(|&k| (k as usize, self.q[k as usize][i]))
    }

    /// The rule as the GPU kernel numbers it (1 Bouzidi, 2 CLI, 3 damped CLI), or `None` when
    /// the GPU cannot reproduce it: the MGULI/MGDLI family, a lagged neighbour term, a moving
    /// curved wall, or study overrides of the damped-CLI lag.
    pub fn gpu_rule(&self) -> Option<u32> {
        if self.nb_lag != 0.0 || !self.uw.is_empty() {
            return None;
        }
        match self.scheme {
            WallScheme::Bouzidi => Some(1),
            WallScheme::Cli if self.lag == 0.0 => Some(2),
            WallScheme::CliDamped
                if (self.lag, self.lag_slope, self.lag_top, self.lag_visc) == (0.25, 2.0, 1.0, 8.0) =>
            {
                Some(3)
            }
            _ => None,
        }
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
    inlet_rho: Option<&'a [f64]>,
    nx: i32,
    ny: i32,
    edges: Edges,
    px: bool,
    py: bool,
    /// Relaxation time, for the viscous cap of the CLI lag.
    tau: Real,
}

impl Ctx<'_> {
    /// Population travelling in direction `i` that arrives at cell (x, y) this step.
    /// The bool is true when it bounced off an obstacle cell (counts toward the obstacle force).
    /// All populations here and below are shifted, f_i − w_i (see the module docs).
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
                    feq_shifted(i, 0.0, ux, uy)
                }
            }
            Boundary::MovingWall { ux, uy } => {
                own_bounce + 6.0 * W[i] * (CXR[i] * ux + CYR[i] * uy)
            }
            Boundary::Outflow => {
                let s = (sy.clamp(0, ny - 1) * nx + sx.clamp(0, nx - 1)) as usize;
                let s = if self.solid[s] { idx } else { s };
                let g = &self.f[s * Q..s * Q + Q];
                let (mut drho, mut mx, mut my) = (0.0, 0.0, 0.0);
                for k in 0..Q {
                    drho += g[k];
                    mx += CXR[k] * g[k];
                    my += CYR[k] * g[k];
                }
                let (ux, uy) = (mx / (1.0 + drho), my / (1.0 + drho));
                feq_shifted(i, 0.0, ux, uy) + g[i] - feq_shifted(i, drho, ux, uy)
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

    /// [`Ctx::fetch`] for a cell with no edge within one cell: the upstream neighbour is always
    /// on the grid, so only the obstacle test remains.
    #[inline(always)]
    fn fetch_interior<const SPECIAL: bool>(&self, i: usize, x: i32, y: i32, idx: usize) -> (Real, bool) {
        let s = (idx as isize - CX[i] as isize - CY[i] as isize * self.nx as isize) as usize;
        if self.solid[s] {
            let own_bounce = self.f[idx * Q + OPP[i]];
            if SPECIAL {
                return (self.bounce(i, x, y, idx, own_bounce), true);
            }
            return (own_bounce, true);
        }
        (self.f[s * Q + i], false)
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
        let drho = match self.inlet_rho {
            // By the receiving cell (idx), as the floating density is, not the ghost node.
            Some(r) => (r[if out_y { idx % self.nx as usize } else { idx / self.nx as usize }] - 1.0) as Real,
            None if self.local_rho => self.f[idx * Q..idx * Q + Q].iter().sum(),
            None => 0.0,
        };
        feq_shifted(i, drho, k * ux, k * uy)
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
        let Some((slot, q)) = self.walls.and_then(|w| w.get(idx, i)) else {
            return own_bounce;
        };
        if q <= 0.0 {
            return own_bounce;
        }
        let (v, c) = self.curved_rule(i, x, y, idx, own_bounce, slot, q);
        match self.walls.and_then(|w| w.uw.get(slot)) {
            Some(u) => v + c * u[i],
            None => v,
        }
    }

    /// The interpolated rule on a cut link at rest, and the coefficient of the moving-wall term
    /// 6w_i(c_i·u_w) in it. The coefficient is fixed by requiring a uniform flow at the wall
    /// velocity to be reproduced exactly: f_i = f_eq,i(u_w) when every f* is f_eq(u_w).
    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    fn curved_rule(&self, i: usize, x: i32, y: i32, idx: usize, own_bounce: Real, slot: usize, q: Real) -> (Real, Real) {
        let o = OPP[i];
        let w = self.walls.expect("curved walls");
        let cli = w.scheme.is_cli();
        let pre = (!w.pre.is_empty()).then(|| &w.pre[slot]);
        let scheme = match w.scheme {
            WallScheme::Mgli if q < 0.5 => WallScheme::Mguli,
            WallScheme::Mgli => WallScheme::Mgdli,
            s => s,
        };
        if scheme == WallScheme::Mgdli {
            let a = 0.5 / q;
            let n = pre.map_or(0.0, |p| 0.5 * ((own_bounce - self.f[idx * Q + i]) - (p[o] - p[i])));
            return (a * own_bounce + (1.0 - a) * (self.f[idx * Q + i] + n), a);
        }
        if q >= 0.5 && !cli && scheme != WallScheme::Mguli {
            let a = 0.5 / q;
            return (a * own_bounce + (1.0 - a) * self.f[idx * Q + i], a);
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
            return (own_bounce, 1.0);
        }
        let s = (fy * self.nx + fx) as usize;
        if self.solid[s] {
            return (own_bounce, 1.0);
        }
        if cli {
            let k = (1.0 - 2.0 * q) / (1.0 + 2.0 * q);
            // The neighbour's pre-collision value at x_f, f_ī(x_f, t), is its post-collision
            // value one step earlier, f*_ī(x_f + c_i, t − 1).
            let nb = match pre {
                Some(p) if w.nb_lag != 0.0 => (1.0 - w.nb_lag) * self.f[s * Q + o] + w.nb_lag * p[o],
                _ => self.f[s * Q + o],
            };
            let mut v = own_bounce + k * (nb - self.f[idx * Q + i]);
            if w.lag != 0.0 && !w.prev.is_empty() {
                let b = w.lag_at(q, self.tau);
                v += b * (w.prev[slot][i] - own_bounce);
            }
            return (v, 1.0 + k);
        }
        let mut v = 2.0 * q * own_bounce + (1.0 - 2.0 * q) * self.f[s * Q + o];
        if scheme == WallScheme::Mguli {
            let n = pre.map_or(0.0, |p| 0.5 * ((own_bounce - self.f[idx * Q + i]) - (p[o] - p[i])));
            v += (1.0 - 2.0 * q) * n;
        }
        (v, 1.0)
    }
}

/// Cells the vector path handles at once.
const LANES: usize = 8;
type Lane = [Real; LANES];

/// Whether `LANES` cells from `idx` and all their neighbours are fluid. The caller makes sure
/// that the block is at least one cell away from every edge.
#[inline(always)]
fn open_block(solid: &[bool], idx: usize, nx: usize) -> bool {
    let row = |k: usize| solid[k - 1..k + LANES + 1].iter().fold(false, |a, &b| a | b);
    !(row(idx - nx) | row(idx) | row(idx + nx))
}

/// `LANES` neighbouring fluid cells away from walls and edges. [`Block::collide`] does the same
/// operations in the same order as the cell-by-cell loop in `step_impl`, so its results are
/// bit-identical; working on lanes lets the compiler use vector instructions. A change to the
/// arithmetic in one must be made in the other: `tests/lanes.rs` fails when they differ.
struct Block<'a> {
    /// Populations from the cell up-left of the block to the one down-right of it.
    f: &'a [Real],
    nx: usize,
    tau: Lane,
    fx: Lane,
    fy: Lane,
    cs2: Real,
    reg: bool,
    magic: Option<Real>,
}

impl Block<'_> {
    #[inline(always)]
    fn collide(&self, out: &mut [Real; LANES * Q]) -> (Lane, Lane, Lane) {
        let mut fi = [[0.0 as Real; LANES]; Q];
        for i in 0..Q {
            let first = (((1 - CY[i]) as usize) * self.nx + (1 - CX[i]) as usize) * Q;
            let src = &self.f[first..first + LANES * Q];
            for l in 0..LANES {
                fi[i][l] = src[l * Q + i];
            }
        }
        let (fx, fy) = (&self.fx, &self.fy);
        let (mut drho, mut mx, mut my) = ([0.0 as Real; LANES], [0.0 as Real; LANES], [0.0 as Real; LANES]);
        for i in 0..Q {
            for l in 0..LANES {
                drho[l] += fi[i][l];
                mx[l] += CXR[i] * fi[i][l];
                my[l] += CYR[i] * fi[i][l];
            }
        }
        let rho: Lane = std::array::from_fn(|l| 1.0 + drho[l]);
        let inv: Lane = std::array::from_fn(|l| 1.0 / rho[l]);
        let jx: Lane = std::array::from_fn(|l| mx[l] + 0.5 * fx[l]);
        let jy: Lane = std::array::from_fn(|l| my[l] + 0.5 * fy[l]);
        let ux: Lane = std::array::from_fn(|l| jx[l] * inv[l]);
        let uy: Lane = std::array::from_fn(|l| jy[l] * inv[l]);
        let usq: Lane = std::array::from_fn(|l| 1.5 * (jx[l] * ux[l] + jy[l] * uy[l]));
        let mut fe = [[0.0 as Real; LANES]; Q];
        for i in 0..Q {
            for l in 0..LANES {
                let cj = 3.0 * (CXR[i] * jx[l] + CYR[i] * jy[l]);
                let cu = 3.0 * (CXR[i] * ux[l] + CYR[i] * uy[l]);
                fe[i][l] = W[i] * (drho[l] + cj + 0.5 * cj * cu - usq[l]);
            }
        }
        let (mut pxx, mut pyy, mut pxy) = ([0.0 as Real; LANES], [0.0 as Real; LANES], [0.0 as Real; LANES]);
        if self.cs2 > 0.0 || self.reg {
            for i in 0..Q {
                for l in 0..LANES {
                    let d = fi[i][l] - fe[i][l];
                    pxx[l] += CXR[i] * CXR[i] * d;
                    pyy[l] += CYR[i] * CYR[i] * d;
                    pxy[l] += CXR[i] * CYR[i] * d;
                }
            }
        }
        let mut t = self.tau;
        if self.cs2 > 0.0 {
            let c = 18.0 * SQRT_2 * self.cs2;
            for l in 0..LANES {
                let sxx = pxx[l] + fx[l] * ux[l];
                let syy = pyy[l] + fy[l] * uy[l];
                let sxy = pxy[l] + 0.5 * (fx[l] * uy[l] + fy[l] * ux[l]);
                let q = (sxx * sxx + syy * syy + 2.0 * sxy * sxy).sqrt();
                let t0 = t[l];
                t[l] = 0.5 * (t0 + (t0 * t0 + c * q * inv[l]).sqrt());
            }
        }
        let omega: Lane = std::array::from_fn(|l| 1.0 / t[l]);
        let pref: Lane = std::array::from_fn(|l| 1.0 - 0.5 * omega[l]);
        let forced: [bool; LANES] = std::array::from_fn(|l| fx[l] != 0.0 || fy[l] != 0.0);
        let any_forced = forced.iter().fold(false, |a, &b| a | b);
        let mut v = [[0.0 as Real; LANES]; Q];
        if let Some(lam) = self.magic {
            let om: Lane = std::array::from_fn(|l| 1.0 / (0.5 + lam / (t[l] - 0.5)));
            for i in 0..Q {
                let o = OPP[i];
                for l in 0..LANES {
                    let (sp, sm) = (0.5 * (fi[i][l] + fi[o][l]), 0.5 * (fi[i][l] - fi[o][l]));
                    let (ep, em) = (0.5 * (fe[i][l] + fe[o][l]), 0.5 * (fe[i][l] - fe[o][l]));
                    v[i][l] = fi[i][l] - omega[l] * (sp - ep) - om[l] * (sm - em);
                }
                if any_forced {
                    let (cx, cy) = (CXR[i], CYR[i]);
                    for l in 0..LANES {
                        let uf = ux[l] * fx[l] + uy[l] * fy[l];
                        let pm = 1.0 - 0.5 * om[l];
                        let cf = cx * fx[l] + cy * fy[l];
                        let cu = cx * ux[l] + cy * uy[l];
                        let w = v[i][l] + W[i] * (pref[l] * (9.0 * cu * cf - 3.0 * uf) + pm * 3.0 * cf);
                        v[i][l] = if forced[l] { w } else { v[i][l] };
                    }
                }
            }
        } else {
            let third = 1.0 / 3.0;
            for i in 0..Q {
                let (cx, cy) = (CXR[i], CYR[i]);
                if self.reg {
                    for l in 0..LANES {
                        let keep = 1.0 - omega[l];
                        v[i][l] = fe[i][l]
                            + keep
                                * W[i]
                                * (4.5
                                    * ((cx * cx - third) * pxx[l] + (cy * cy - third) * pyy[l] + 2.0 * cx * cy * pxy[l])
                                    - 1.5 * (cx * fx[l] + cy * fy[l]));
                    }
                } else {
                    for l in 0..LANES {
                        v[i][l] = fi[i][l] - omega[l] * (fi[i][l] - fe[i][l]);
                    }
                }
                if any_forced {
                    for l in 0..LANES {
                        let cu = cx * ux[l] + cy * uy[l];
                        let w = v[i][l]
                            + pref[l]
                                * W[i]
                                * (3.0 * ((cx - ux[l]) * fx[l] + (cy - uy[l]) * fy[l])
                                    + 9.0 * cu * (cx * fx[l] + cy * fy[l]));
                        v[i][l] = if forced[l] { w } else { v[i][l] };
                    }
                }
            }
        }
        for l in 0..LANES {
            for i in 0..Q {
                out[l * Q + i] = v[i][l];
            }
        }
        (rho, ux, uy)
    }
}

impl Lbm {
    pub fn new(nx: usize, ny: usize, nu: Real, edges: Edges) -> Self {
        assert!(nx >= 3 && ny >= 3, "grid must be at least 3x3");
        edges.validate();
        let n = nx * ny;
        let f: Vec<Real> = vec![0.0; n * Q];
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
            collision: Collision::Regularized,
            sponge: None,
            force: [0.0; 2],
            force_field: None,
            lanes: true,
            edges,
            obstacle_force: [0.0; 2],
            time: 0,
            inlet_profile: None,
            inlet_local_density: false,
            inlet_density_filter: None,
            inlet_rho: Vec::new(),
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

    /// All populations after the last step, shifted by their rest value, f_i − w_i, and
    /// array-of-structs: `f[cell * 9 + i]`. [`Lbm::populations`] gives the unshifted f_i.
    pub fn f_shifted(&self) -> &[Real] {
        &self.f
    }

    /// Total mass Σρ over the fluid cells.
    pub fn mass(&self) -> f64 {
        let mut m = 0.0;
        for (k, &s) in self.solid.iter().enumerate() {
            if !s {
                m += 1.0 + self.f[k * Q..k * Q + Q].iter().map(|&v| v as f64).sum::<f64>();
            }
        }
        m
    }

    /// Spread mass `dm` evenly over the fluid cells as a rest-state density shift
    /// (f_i += w_i·δρ), which leaves the momentum unchanged. Interpolated bounce-back does not
    /// conserve mass exactly, so a closed domain with curved walls slowly loses or gains it;
    /// calling this with the deficit keeps the mean density fixed.
    pub fn add_mass(&mut self, dm: f64) {
        let fluid = self.solid.iter().filter(|&&s| !s).count();
        if fluid == 0 {
            return;
        }
        let d = dm / fluid as f64;
        for (k, &s) in self.solid.iter().enumerate() {
            if !s {
                for i in 0..Q {
                    self.f[k * Q + i] += (W[i] as f64 * d) as Real;
                }
            }
        }
    }

    /// For linear stability probes: on fluid cells, take the deviation of f from the rest state
    /// at the current mean density, d_i = f_i − w_i·ρ̄, return its RMS and multiply it by `s`.
    /// The mean density itself is left alone, so mass drift does not count as growth.
    pub fn scale_deviation(&mut self, s: f64) -> f64 {
        let fluid: Vec<usize> = (0..self.solid.len()).filter(|&k| !self.solid[k]).collect();
        if fluid.is_empty() {
            return 0.0;
        }
        // The stored populations are f_i − w_i, so the rest state is w_i·(ρ̄ − 1).
        let drho_bar = self.mass() / fluid.len() as f64 - 1.0;
        let mut sum = 0.0f64;
        for &k in &fluid {
            for i in 0..Q {
                let base = W[i] as f64 * drho_bar;
                let d = self.f[k * Q + i] as f64 - base;
                sum += d * d;
                self.f[k * Q + i] = (base + s * d) as Real;
            }
        }
        // The lagged wall term's stored populations are part of the state: scale them too.
        if let Some(w) = self.walls.as_mut() {
            for p in w.prev.iter_mut().chain(w.pre.iter_mut()) {
                for i in 0..Q {
                    let base = W[i] as f64 * drho_bar;
                    p[i] = (base + s * (p[i] as f64 - base)) as Real;
                }
            }
        }
        (sum / (fluid.len() * Q) as f64).sqrt()
    }

    /// For tangent-linear probes: on fluid cells, d = f − f_base; return the RMS of d and set
    /// f = f_base + s·d. `base` must have the same grid.
    pub fn scale_deviation_from(&mut self, base: &Lbm, s: f64) -> f64 {
        let (mut sum, mut cells) = (0.0f64, 0usize);
        for k in 0..self.solid.len() {
            if self.solid[k] {
                continue;
            }
            cells += 1;
            for i in 0..Q {
                let b = base.f[k * Q + i] as f64;
                let d = self.f[k * Q + i] as f64 - b;
                sum += d * d;
                self.f[k * Q + i] = (b + s * d) as Real;
            }
        }
        if let (Some(w), Some(bw)) = (self.walls.as_mut(), base.walls.as_ref()) {
            if w.prev.len() == bw.prev.len() {
                for (p, pb) in w.prev.iter_mut().zip(&bw.prev) {
                    for i in 0..Q {
                        p[i] = (pb[i] as f64 + s * (p[i] as f64 - pb[i] as f64)) as Real;
                    }
                }
            }
            if w.pre.len() == bw.pre.len() {
                for (p, pb) in w.pre.iter_mut().zip(&bw.pre) {
                    for i in 0..Q {
                        p[i] = (pb[i] as f64 + s * (p[i] as f64 - pb[i] as f64)) as Real;
                    }
                }
            }
        }
        (sum / (cells.max(1) * Q) as f64).sqrt()
    }

    /// The full dynamical state as one vector, for linearised spectra: the nine shifted
    /// populations f_i − w_i of
    /// every fluid cell in index order, then the stored previous-step halfway terms of the
    /// lagged CLI wall (slot by slot, cut directions in ascending order) once a step has
    /// allocated them. Solid cells are reset every step and carry no state.
    pub fn state(&self) -> Vec<f64> {
        let mut s = Vec::new();
        for k in 0..self.solid.len() {
            if !self.solid[k] {
                s.extend(self.f[k * Q..k * Q + Q].iter().map(|&v| v as f64));
            }
        }
        if let Some(w) = &self.walls {
            for (k, p) in w.prev.iter().enumerate() {
                for i in 1..Q {
                    if w.q[k][i] > 0.0 {
                        s.push(p[i] as f64);
                    }
                }
            }
            for (k, p) in w.pre.iter().enumerate() {
                for i in 1..Q {
                    if w.q[k][i] > 0.0 || w.q[k][OPP[i]] > 0.0 {
                        s.push(p[i] as f64);
                    }
                }
            }
        }
        s
    }

    /// Inverse of [`Lbm::state`]; `s` must come from a state of the same layout.
    pub fn set_state(&mut self, s: &[f64]) {
        let mut n = 0;
        for k in 0..self.solid.len() {
            if !self.solid[k] {
                for i in 0..Q {
                    self.f[k * Q + i] = s[n] as Real;
                    n += 1;
                }
            }
        }
        if let Some(w) = self.walls.as_mut() {
            for k in 0..w.prev.len() {
                for i in 1..Q {
                    if w.q[k][i] > 0.0 {
                        w.prev[k][i] = s[n] as Real;
                        n += 1;
                    }
                }
            }
            for k in 0..w.pre.len() {
                for i in 1..Q {
                    if w.q[k][i] > 0.0 || w.q[k][OPP[i]] > 0.0 {
                        w.pre[k][i] = s[n] as Real;
                        n += 1;
                    }
                }
            }
        }
        assert_eq!(n, s.len(), "state layout mismatch");
    }

    pub fn is_solid(&self, x: usize, y: usize) -> bool {
        self.solid[self.idx(x, y)]
    }

    /// Set every cell to equilibrium at the density and velocity returned by `g(x, y)`.
    pub fn init(&mut self, mut g: impl FnMut(usize, usize) -> (Real, Real, Real)) {
        self.init_deviation(|x, y| {
            let (r, u, v) = g(x, y);
            (r - 1.0, u, v)
        });
    }

    /// [`Lbm::init`] from the density deviation δρ = ρ − 1. A small δρ (a pressure field)
    /// passed this way keeps its 32-bit digits, which ρ itself would round to 6e-8.
    pub fn init_deviation(&mut self, mut g: impl FnMut(usize, usize) -> (Real, Real, Real)) {
        for y in 0..self.ny {
            for x in 0..self.nx {
                let k = self.idx(x, y);
                let (d, u, v) = if self.solid[k] { (0.0, 0.0, 0.0) } else { g(x, y) };
                let eq = equilibrium_shifted(d, u, v);
                self.f[k * Q..k * Q + Q].copy_from_slice(&eq);
                self.f2[k * Q..k * Q + Q].copy_from_slice(&eq);
                self.rho[k] = 1.0 + d;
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

    /// Give the curved walls a tangential or rigid-body velocity u_w(x, y), evaluated where each
    /// link crosses the wall. Call after [`Lbm::set_curved_walls`]. The geometry stays fixed, so
    /// this models a rotating or sliding wall, not a body that moves through the grid. The
    /// momentum-exchange force does not include the moving-wall correction.
    pub fn set_wall_velocity(&mut self, u: impl Fn(f64, f64) -> (f64, f64)) {
        let nx = self.nx;
        let Some(w) = self.walls.as_mut() else { return };
        let mut uw = vec![[0.0 as Real; Q]; w.q.len()];
        for (&c, &k) in &w.slot {
            let (x0, y0) = ((c as usize % nx) as f64 + 0.5, (c as usize / nx) as f64 + 0.5);
            for i in 1..Q {
                let q = w.q[k as usize][i] as f64;
                if q > 0.0 {
                    let (ux, uy) = u(x0 - q * CX[i] as f64, y0 - q * CY[i] as f64);
                    uw[k as usize][i] = (6.0 * W[i] as f64 * (CX[i] as f64 * ux + CY[i] as f64 * uy)) as Real;
                }
            }
        }
        w.uw = uw;
    }

    /// Choose the interpolation used by curved walls. Call after [`Lbm::set_curved_walls`];
    /// it has no effect on staircase walls.
    pub fn set_wall_scheme(&mut self, scheme: WallScheme) {
        if let Some(w) = self.walls.as_mut() {
            w.scheme = scheme;
            let damped = scheme == WallScheme::CliDamped;
            w.lag = if damped { 0.25 } else { 0.0 };
            w.lag_slope = if damped { 2.0 } else { 0.0 };
            w.lag_top = if damped { 1.0 } else { 0.0 };
            w.lag_visc = if damped { 8.0 } else { 0.0 };
            w.prev.clear();
            w.pre.clear();
        }
    }

    /// Study overrides of the CLI lag from the environment: `NSIM_CLI_LAG` sets β,
    /// `NSIM_CLI_LAG_SLOPE` sets the slope s of the q-dependent lag min(β, s·q, t·(1 − q)) (0
    /// gives a fixed β on every link), `NSIM_CLI_LAG_TOP` sets t (0 drops that cap), and
    /// `NSIM_CLI_LAG_VISC` sets the c of the q > ½ cap c·(τ − ½)/(2q − 1) (0 drops it).
    pub fn apply_cli_lag_env(&mut self) {
        let get = |k: &str| std::env::var(k).ok().and_then(|s| s.parse::<Real>().ok());
        if let Some(b) = get("NSIM_CLI_LAG") {
            self.set_cli_lag(b);
        }
        if let (Some(sl), Some(w)) = (get("NSIM_CLI_LAG_SLOPE"), self.walls.as_mut()) {
            w.lag_slope = sl;
        }
        if let (Some(t), Some(w)) = (get("NSIM_CLI_LAG_TOP"), self.walls.as_mut()) {
            w.lag_top = t;
        }
        if let (Some(c), Some(w)) = (get("NSIM_CLI_LAG_VISC"), self.walls.as_mut()) {
            w.lag_visc = c;
        }
        if let Some(l) = get("NSIM_CLI_NB_LAG") {
            self.set_cli_neighbour_lag(l);
        }
    }

    /// Weight 1 − I of the pre-collision value in CLI's neighbour term (the LI+ flag I(t) of
    /// Ginzburg et al. 2023). 0 is plain CLI. For comparison studies.
    pub fn set_cli_neighbour_lag(&mut self, l: Real) {
        if let Some(w) = self.walls.as_mut() {
            w.nb_lag = l;
            w.pre.clear();
        }
    }

    /// Override the lag β of [`WallScheme::CliDamped`] (for stability studies).
    pub fn set_cli_lag(&mut self, beta: Real) {
        if let Some(w) = self.walls.as_mut() {
            w.lag = beta;
            w.prev.clear();
        }
    }

    /// Override the slope s of the q-dependent lag min(β, s·q); 0 gives a fixed β on every link.
    pub fn set_cli_lag_slope(&mut self, slope: Real) {
        if let Some(w) = self.walls.as_mut() {
            w.lag_slope = slope;
        }
    }

    /// Store f*_ī(x_f) on every curved link, read from this step's input populations, for the
    /// next step's lag term.
    fn record_cli_history(&mut self) {
        let Some(w) = self.walls.as_mut() else { return };
        if !w.scheme.is_cli() || w.lag == 0.0 {
            return;
        }
        if w.prev.len() != w.q.len() {
            w.prev = vec![[0.0; Q]; w.q.len()];
        }
        let f = &self.f;
        for (&c, &k) in &w.slot {
            let idx = c as usize;
            for i in 1..Q {
                if w.q[k as usize][i] > 0.0 {
                    w.prev[k as usize][i] = f[idx * Q + OPP[i]];
                }
            }
        }
    }

    /// Interpolated-bounce-back wall data, if [`Lbm::set_curved_walls`] was called since the
    /// mask last changed.
    pub fn curved_walls(&self) -> Option<&WallLinks> {
        self.walls.as_ref()
    }

    /// The nine populations f_i of one cell after the last step.
    pub fn populations(&self, x: usize, y: usize) -> [Real; Q] {
        let k = self.idx(x, y) * Q;
        let mut out = W;
        for (o, v) in out.iter_mut().zip(&self.f[k..k + Q]) {
            *o += v;
        }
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
        self.f[k * Q..k * Q + Q].fill(0.0);
        self.f2[k * Q..k * Q + Q].fill(0.0);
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
        if self.walls.is_some()
            || self.inlet_profile.is_some()
            || self.inlet_local_density
            || self.inlet_density_filter.is_some()
        {
            if self.inlet_density_filter.is_some() && self.inlet_rho.is_empty() {
                self.inlet_rho = vec![1.0; self.nx.max(self.ny)];
            }
            self.step_impl::<true>();
            self.filter_inlet_density();
        } else {
            self.step_impl::<false>()
        }
    }

    /// The filtered inlet density by row or column, empty until the first filtered step.
    #[cfg(feature = "gpu")]
    pub(crate) fn inlet_density_state(&self) -> &[f64] {
        &self.inlet_rho
    }

    /// Relax the filtered inlet density toward the inlet cells' density (see
    /// [`Lbm::inlet_density_filter`]).
    fn filter_inlet_density(&mut self) {
        let Some(a) = self.inlet_density_filter else {
            return;
        };
        let (nx, ny) = (self.nx, self.ny);
        let e = self.edges;
        let cells: Vec<(usize, usize, usize)> = [
            (e.left, (0..ny).map(|y| (0, y, y)).collect::<Vec<_>>()),
            (e.right, (0..ny).map(|y| (nx - 1, y, y)).collect()),
            (e.top, (0..nx).map(|x| (x, 0, x)).collect()),
            (e.bottom, (0..nx).map(|x| (x, ny - 1, x)).collect()),
        ]
        .into_iter()
        .filter(|(b, _)| matches!(b, Boundary::Inlet { .. }))
        .flat_map(|(_, c)| c)
        .collect();
        for (x, y, k) in cells {
            let idx = y * nx + x;
            if self.solid[idx] {
                continue;
            }
            let rho: f64 = 1.0 + self.f[idx * Q..idx * Q + Q].iter().map(|&v| v as f64).sum::<f64>();
            self.inlet_rho[k] += a as f64 * (rho - self.inlet_rho[k]);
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
            inlet_rho: self.inlet_density_filter.map(|_| self.inlet_rho.as_slice()),
            nx: nx as i32,
            ny: self.ny as i32,
            edges: self.edges,
            px: self.edges.periodic_x(),
            py: self.edges.periodic_y(),
            tau: self.tau,
        };
        let ny = self.ny;
        let solid = &self.solid;
        let tau = self.tau;
        let cs2 = self.smagorinsky * self.smagorinsky;
        let reg = self.collision == Collision::Regularized;
        let magic = match self.collision {
            Collision::Trt { magic } => Some(magic),
            _ => None,
        };
        let sponge = self.sponge.as_deref();
        let g = self.force;
        let ff = self.force_field.as_deref();
        let lanes = self.lanes;
        // Pre-collision populations of the wall cells this step, for rules that read them next
        // step. Fetching is a pure function of the current state, so this pass gives exactly
        // the values the main loop computes.
        let new_pre: Option<Vec<[Real; Q]>> = ctx.walls.filter(|w| SPECIAL && w.needs_pre()).map(|w| {
            let mut v = vec![[0.0; Q]; w.q.len()];
            for (&c, &k) in &w.slot {
                let idx = c as usize;
                let (x, y) = ((idx % nx) as i32, (idx / nx) as i32);
                for i in 0..Q {
                    v[k as usize][i] = ctx.fetch::<true>(i, x, y, idx).0;
                }
            }
            v
        });

        let total = self
            .f2
            .par_chunks_mut(nx * Q)
            .zip(self.rho.par_chunks_mut(nx))
            .zip(self.ux.par_chunks_mut(nx))
            .zip(self.uy.par_chunks_mut(nx))
            .enumerate()
            .map(|(y, (((fo, rr), uxr), uyr))| {
                let mut acc = [0.0f64; 2];
                let y_inner = y > 0 && y + 1 < ny;
                let mut next = 0;
                for x in 0..nx {
                    if x < next {
                        continue;
                    }
                    let idx = y * nx + x;
                    if lanes && y_inner && x > 0 && x + LANES < nx && open_block(solid, idx, nx) {
                        // `Block::collide` repeats the arithmetic below: change them together.
                        let cells = Block {
                            f: &ctx.f[(idx - nx - 1) * Q..(idx + nx + LANES + 1) * Q],
                            nx,
                            tau: std::array::from_fn(|l| sponge.map_or(tau, |s| tau + s[idx + l])),
                            fx: std::array::from_fn(|l| ff.map_or(g[0], |v| g[0] + v[idx + l][0])),
                            fy: std::array::from_fn(|l| ff.map_or(g[1], |v| g[1] + v[idx + l][1])),
                            cs2,
                            reg,
                            magic,
                        };
                        let (r, u, v) = cells.collide((&mut fo[x * Q..(x + LANES) * Q]).try_into().unwrap());
                        rr[x..x + LANES].copy_from_slice(&r);
                        uxr[x..x + LANES].copy_from_slice(&u);
                        uyr[x..x + LANES].copy_from_slice(&v);
                        next = x + LANES;
                        continue;
                    }
                    let out = &mut fo[x * Q..x * Q + Q];
                    if solid[idx] {
                        out.fill(0.0);
                        rr[x] = 1.0;
                        uxr[x] = 0.0;
                        uyr[x] = 0.0;
                        continue;
                    }
                    let mut fi = [0.0 as Real; Q];
                    let mut hit = 0u16;
                    if y_inner && x > 0 && x + 1 < nx {
                        for (i, slot) in fi.iter_mut().enumerate() {
                            let (v, h) = ctx.fetch_interior::<SPECIAL>(i, x as i32, y as i32, idx);
                            *slot = v;
                            hit |= (h as u16) << i;
                        }
                    } else {
                        for (i, slot) in fi.iter_mut().enumerate() {
                            let (v, h) = ctx.fetch::<SPECIAL>(i, x as i32, y as i32, idx);
                            *slot = v;
                            hit |= (h as u16) << i;
                        }
                    }

                    let mut drho = 0.0;
                    let mut mx = 0.0;
                    let mut my = 0.0;
                    for i in 0..Q {
                        drho += fi[i];
                        mx += CXR[i] * fi[i];
                        my += CYR[i] * fi[i];
                    }
                    let (fx, fy) = match ff {
                        Some(v) => (g[0] + v[idx][0], g[1] + v[idx][1]),
                        None => (g[0], g[1]),
                    };
                    let rho = 1.0 + drho;
                    let inv = 1.0 / rho;
                    // ρ and 1/ρ round to within 6e-8 of 1 in 32-bit floats, so u = j/ρ carries
                    // a relative error that, with a slowly changing density, is the same in
                    // every step. The equilibrium takes j itself for its linear term, so that
                    // error does not build up in the momentum.
                    let (jx, jy) = (mx + 0.5 * fx, my + 0.5 * fy);
                    let ux = jx * inv;
                    let uy = jy * inv;
                    let fe = equilibrium_momentum(drho, jx, jy, ux, uy);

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
                    if let Some(lam) = magic {
                        // TRT: f± = (f_i ± f_ī)/2 relax with ω and ω⁻. The Guo source splits the
                        // same way: its even part W(−3u·F + 9(c·u)(c·F)) goes with ω and its odd
                        // part 3W c·F with ω⁻.
                        let om = 1.0 / (0.5 + lam / (t - 0.5));
                        let (pp, pm) = (1.0 - 0.5 * omega, 1.0 - 0.5 * om);
                        let uf = ux * fx + uy * fy;
                        for i in 0..Q {
                            let o = OPP[i];
                            let (sp, sm) = (0.5 * (fi[i] + fi[o]), 0.5 * (fi[i] - fi[o]));
                            let (ep, em) = (0.5 * (fe[i] + fe[o]), 0.5 * (fe[i] - fe[o]));
                            let mut v = fi[i] - omega * (sp - ep) - om * (sm - em);
                            if forced {
                                let (cx, cy) = (CXR[i], CYR[i]);
                                let cf = cx * fx + cy * fy;
                                let cu = cx * ux + cy * uy;
                                v += W[i] * (pp * (9.0 * cu * cf - 3.0 * uf) + pm * 3.0 * cf);
                            }
                            out[i] = v;
                        }
                    } else {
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
                    }
                    rr[x] = rho;
                    uxr[x] = ux;
                    uyr[x] = uy;

                    // Momentum exchange: each wall link sends f*_ī out along c_ī and receives f_i
                    // back along c_i, so the wall gains −c_i (f*_ī + f_i). The 2w_i of the shift
                    // is added back; over a closed body it sums to zero, but not over one that
                    // touches the domain edge.
                    if hit != 0 {
                        let own = &ctx.f[idx * Q..idx * Q + Q];
                        for i in 0..Q {
                            if hit & (1 << i) != 0 {
                                let m = 2.0 * W[i] as f64
                                    + if SPECIAL { (own[OPP[i]] + fi[i]) as f64 } else { 2.0 * fi[i] as f64 };
                                acc[0] -= m * CX[i] as f64;
                                acc[1] -= m * CY[i] as f64;
                            }
                        }
                    }
                }
                acc
            })
            .reduce(|| [0.0; 2], |a, b| [a[0] + b[0], a[1] + b[1]]);

        self.record_cli_history();
        if let (Some(p), Some(w)) = (new_pre, self.walls.as_mut()) {
            w.pre = p;
        }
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

    /// At a steady state the filtered inlet density equals the instantaneous one, so a channel
    /// with the filtered inlet settles on the floating inlet's flow.
    #[test]
    fn filtered_inlet_reaches_the_floating_inlet_steady_state() {
        let run = |filter: bool| {
            let edges = Edges {
                left: Boundary::Inlet { ux: 0.05, uy: 0.0 },
                right: Boundary::Outflow,
                top: Boundary::Wall,
                bottom: Boundary::Wall,
            };
            let mut s = Lbm::new(60, 12, 0.1, edges);
            s.inlet_local_density = true;
            if filter {
                s.inlet_density_filter = Some(0.2 / 60.0);
            }
            for _ in 0..20_000 {
                s.step();
            }
            s
        };
        let (a, b) = (run(false), run(true));
        let drho = a
            .rho
            .iter()
            .zip(&b.rho)
            .map(|(p, q)| (p - q).abs())
            .fold(0.0, Real::max);
        let du =
            a.ux.iter()
                .zip(&b.ux)
                .map(|(p, q)| (p - q).abs())
                .fold(0.0, Real::max);
        assert!(
            drho < 1e-5 && du < 1e-5,
            "steady states differ: ρ by {drho}, u by {du}"
        );
        assert!(
            a.rho[6 * 60] > 1.0 + 1e-4,
            "the channel should carry a pressure drop"
        );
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
