//! The Schäfer–Turek (1996) "flow around a cylinder" benchmarks, cases 2D-1 and 2D-2.
//!
//! A cylinder of diameter D sits slightly off-centre in a channel of height H = 4.1 D and
//! length L = 22 D, with no-slip walls at top and bottom, a parabolic inflow of mean speed Ū
//! and a pressure outlet. The Reynolds number is Re = Ū·D/ν. The published quantities are
//!
//! * the drag and lift coefficients C_d = 2F_x/(ρŪ²D) and C_l = 2F_y/(ρŪ²D),
//! * the pressure difference Δp between the front and back of the cylinder, and
//! * for the periodic case, the Strouhal number St = D·f/Ū of the lift oscillation.
//!
//! Reference: M. Schäfer and S. Turek, "Benchmark computations of laminar flow around a
//! cylinder", in E. H. Hirschel (ed.), *Flow Simulation with High-Performance Computers II*,
//! Notes on Numerical Fluid Mechanics 48, Vieweg, 1996, pp. 547–566.
//!
//! Geometry in grid coordinates (cell (i, j) spans [i, i+1] × [j, j+1], y pointing down):
//! the walls lie on y = 0 and y = H (halfway bounce-back), and the benchmark's point
//! (x, y_up) maps to (x·D/0.1, H − y_up·D/0.1).

use crate::geometry::{Part, Shape};
use crate::lbm::{Boundary, Edges, Lbm, Collision};
use crate::sim::Sim;
use crate::Real;
use std::time::Instant;

/// How the cylinder surface is represented on the grid.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Walls {
    /// Cells whose centre is inside are solid; halfway bounce-back puts the wall on cell faces.
    Staircase,
    /// Bouzidi–Firdaouss–Lallemand (2001) interpolated bounce-back at the true circle.
    Bouzidi,
    /// Ginzburg–d'Humières (2003) central linear interpolation at the true wall.
    Cli,
    /// CLI with a lagged halfway term: the same steady state, stable with flow.
    CliDamped,
    /// Ginzburg's MGULI: CLI's steady state without its staggered invariant (comparison only).
    Mguli,
    /// Ginzburg's MGDLI: single-node, CLI's steady state (comparison only).
    Mgdli,
    /// MGULI for q < ½, MGDLI for q ≥ ½ (comparison only).
    Mgli,
}

impl Walls {
    /// The interpolation used by curved walls (Bouzidi for staircase, where it is unused).
    pub fn scheme(self) -> crate::lbm::WallScheme {
        match self {
            Walls::Cli => crate::lbm::WallScheme::Cli,
            Walls::CliDamped => crate::lbm::WallScheme::CliDamped,
            Walls::Mguli => crate::lbm::WallScheme::Mguli,
            Walls::Mgdli => crate::lbm::WallScheme::Mgdli,
            Walls::Mgli => crate::lbm::WallScheme::Mgli,
            _ => crate::lbm::WallScheme::Bouzidi,
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Walls::Staircase => "staircase",
            Walls::Bouzidi => "bouzidi",
            Walls::Cli => "cli",
            Walls::CliDamped => "cli-damped",
            Walls::Mguli => "mguli",
            Walls::Mgdli => "mgdli",
            Walls::Mgli => "mgli",
        }
    }
}

/// One benchmark case.
#[derive(Clone, Copy, Debug)]
pub struct Case {
    /// Cylinder diameter in cells; must be a multiple of 10 so that H = 4.1 D is whole.
    pub d: usize,
    pub re: f64,
    /// Mean inflow speed Ū in lattice units. The peak inflow is 1.5 Ū.
    pub u_mean: f64,
    pub walls: Walls,
    pub collision: Collision,
}

/// Published values. `low..high` are the bounds Schäfer & Turek (1996) gave for the
/// contributed results; `exact` is a high-precision value where one is widely used.
#[derive(Clone, Copy, Debug)]
pub struct Reference {
    pub low: f64,
    pub high: f64,
    pub exact: Option<f64>,
}

impl Reference {
    pub fn target(&self) -> f64 {
        self.exact.unwrap_or(0.5 * (self.low + self.high))
    }
    pub fn contains(&self, v: f64) -> bool {
        v >= self.low && v <= self.high
    }
}

/// Case 2D-1 (Re = 20, steady). High-precision values computed with high-order spectral methods
/// by Nabh (1998) and listed on the FEATFLOW benchmark page as the reference
/// (C_d = 5.57953523384, C_l = 0.010618948146, Δp = 0.11752016697).
pub const REF_2D1_CD: Reference = Reference { low: 5.57, high: 5.59, exact: Some(5.579_535_233_84) };
pub const REF_2D1_CL: Reference = Reference { low: 0.0104, high: 0.0110, exact: Some(0.010_618_948_146) };
/// Δp in the benchmark's units (ρ = 1, Ū = 0.2 m/s). Compare Δp/(ρŪ²) = 2.938.
pub const REF_2D1_DP: Reference = Reference { low: 0.1172, high: 0.1176, exact: Some(0.117_520_166_97) };
/// Case 2D-2 (Re = 100, periodic): maximum drag and lift over a period, and Strouhal number.
pub const REF_2D2_CDMAX: Reference = Reference { low: 3.22, high: 3.24, exact: None };
pub const REF_2D2_CLMAX: Reference = Reference { low: 0.99, high: 1.01, exact: None };
pub const REF_2D2_ST: Reference = Reference { low: 0.295, high: 0.305, exact: None };
/// Δp is reported in units where Ū = 0.2; multiply Δp/(ρŪ²) by this to compare.
pub const DP_SCALE: f64 = 0.04;

/// What a run measured.
#[derive(Clone, Debug)]
pub struct Outcome {
    pub case: Case,
    pub nx: usize,
    pub ny: usize,
    pub tau: f64,
    pub steps: u64,
    pub seconds: f64,
    pub mlups: f64,
    /// Mean (steady) or final C_d, C_l and Δp in benchmark units.
    pub cd: f64,
    pub cl: f64,
    pub dp: f64,
    /// Periodic case only: max C_d and C_l over the last periods, and St.
    pub cd_max: Option<f64>,
    pub cl_max: Option<f64>,
    /// Periodic case only: min C_d and C_l, and their means over the measured window.
    pub cd_min: Option<f64>,
    pub cl_min: Option<f64>,
    pub cd_mean: Option<f64>,
    pub cl_mean: Option<f64>,
    pub st: Option<f64>,
    /// Steady case only: relative change of C_d over the last check interval.
    pub residual: Option<f64>,
}

/// Build the channel, cylinder and inflow for a case.
pub fn setup(c: &Case) -> Sim {
    assert!(c.d >= 10 && c.d.is_multiple_of(10), "D must be a multiple of 10 cells");
    assert!(1.5 * c.u_mean <= 0.1 + 1e-12, "peak inflow 1.5 Ū must stay at or below 0.1");
    let d = c.d as f64;
    let ny = c.d * 41 / 10;
    let nx = c.d * 22;
    let h = ny as f64;
    let nu = c.u_mean * d / c.re;
    let edges = Edges {
        left: Boundary::Inlet { ux: c.u_mean as Real, uy: 0.0 },
        right: Boundary::Outflow,
        top: Boundary::Wall,
        bottom: Boundary::Wall,
    };
    let mut l = Lbm::new(nx, ny, nu as Real, edges);
    l.collision = c.collision;
    // u(y) = 4 U_max y (H − y)/H² with U_max = 1.5 Ū, sampled at cell centres.
    l.inlet_profile = Some(
        (0..ny)
            .map(|j| {
                let y = j as f64 + 0.5;
                (6.0 * y * (h - y) / (h * h)) as Real
            })
            .collect(),
    );
    // The channel carries a pressure drop, so the inlet density must float with it; with
    // ρ fixed at 1 the mass flux would be off by a few per cent.
    l.inlet_local_density = true;
    // NSIM_2D2_INLET=filtered:<k> low-passes the inlet density at rate k/nx instead. It damps
    // the channel's start-up quarter-wave mode faster and leaves C_d,max and St within 0.1%
    // (docs/verification.md §11); the floating inlet stays the default.
    if let Ok(v) = std::env::var("NSIM_2D2_INLET") {
        let k: f64 = v
            .strip_prefix("filtered:")
            .and_then(|k| k.parse().ok())
            .expect("NSIM_2D2_INLET must be filtered:<k>");
        l.inlet_density_filter = Some((k / nx as f64) as Real);
    }
    let mut s = Sim::new(&format!("schafer-turek Re={}", c.re), l, c.u_mean as Real, d as Real);
    // Sim::new adds an inlet ramp and sponge layers. Keep the ramp and the outlet sponge, but
    // drop the inlet sponge: it raises the viscosity right in front of the cylinder.
    if let Some(sp) = s.lbm.sponge.as_mut() {
        for y in 0..ny {
            for x in 0..nx / 2 {
                sp[y * nx + x] = 0.0;
            }
        }
    }
    let (cx, cy) = cylinder_centre(c);
    // NSIM_2D2_BODY=naca:<code>:<aoa°> swaps the cylinder for a NACA 4-digit section of chord
    // 2D with its quarter-chord at the cylinder centre, for the second-geometry wall study. The
    // force coefficients are still normalised by D; the cylinder's reference values do not apply.
    let body = match std::env::var("NSIM_2D2_BODY").ok() {
        Some(v) => {
            let f: Vec<&str> = v.split(':').collect();
            assert!(f.len() == 3 && f[0] == "naca", "NSIM_2D2_BODY must be naca:<code>:<aoa°>");
            Shape::naca4(f[1], 2.0 * d, cx, cy, f[2].parse().expect("angle of attack")).expect("NACA code")
        }
        None => Shape::Circle { cx, cy, r: 0.5 * d },
    };
    s.set_parts(vec![Part::body(body.clone())]);
    if c.walls != Walls::Staircase {
        s.lbm.set_curved_walls(move |x, y| body.contains(x, y));
        s.lbm.set_wall_scheme(c.walls.scheme());
        s.lbm.apply_cli_lag_env();
        // Optional rigid rotation of the cylinder, for the moving-wall study: the surface speed
        // is NSIM_2D2_ROTATE · Ū, counter-clockwise for positive values. The force keeps no
        // moving-wall correction, so only the flow (lift, ripple, Strouhal number) is compared.
        if let Some(a) = std::env::var("NSIM_2D2_ROTATE").ok().and_then(|v| v.parse::<f64>().ok()) {
            let om = a * c.u_mean / (0.5 * d);
            assert!(om * 0.5 * d <= 0.1 + 1e-12, "surface speed must stay at or below 0.1");
            s.lbm.set_wall_velocity(move |x, y| (-om * (y - cy), om * (x - cx)));
        }
    }
    // The inlet (which reflects sound) and the pressure outlet form a quarter-wave organ pipe
    // with period 4·L/c_s = 4√3·nx steps. A ramp shorter than that rings the pipe, and the
    // ringing adds several per cent to the drag peaks of 2D-2. Ramp over three periods.
    s.ramp = (3.0 * 4.0 * 3f64.sqrt() * nx as f64) as u64;
    s.probe = Some(((cx + 2.0 * d) as usize, cy as usize));
    s
}

/// Cylinder centre in grid coordinates: (0.2, 0.2) in the benchmark's metres.
pub fn cylinder_centre(c: &Case) -> (f64, f64) {
    let d = c.d as f64;
    let h = (c.d * 41 / 10) as f64;
    (2.0 * d, h - 2.0 * d)
}

/// Pressure p = ρ c_s² = ρ/3 interpolated bilinearly from cell centres at grid point (x, y).
/// Pressure on the cylinder surface at (xs, y), read from the fluid side. `dir` is −1 for the
/// front point (fluid to the left) and +1 for the back point. The value is extrapolated to the
/// wall from the three nearest fluid cell centres along x (quadratic Lagrange, third-order
/// accurate) after linear interpolation in y. Interpolating across the wall would mix in solid
/// cells, whose density is not a flow quantity.
fn surface_pressure(l: &Lbm, xs: f64, y: f64, dir: f64) -> f64 {
    let fy = y - 0.5;
    let j = fy.floor() as usize;
    let ty = fy - j as f64;
    let row = |i: usize| (1.0 - ty) * l.rho[l.idx(i, j)] as f64 + ty * l.rho[l.idx(i, j + 1)] as f64;
    // First cell centre on the fluid side: centre at i + 0.5.
    let i0 = if dir < 0.0 { (xs - 0.5).floor() as i64 } else { (xs - 0.5).ceil() as i64 };
    let mut s = [0.0; 3];
    let mut v = [0.0; 3];
    for k in 0..3 {
        let i = (i0 + dir as i64 * k as i64) as usize;
        debug_assert!(!l.solid()[l.idx(i, j)] && !l.solid()[l.idx(i, j + 1)]);
        s[k] = (i as f64 + 0.5 - xs).abs();
        v[k] = row(i);
    }
    let mut p = 0.0;
    for a in 0..3 {
        let mut w = 1.0;
        for b in 0..3 {
            if a != b {
                w *= (0.0 - s[b]) / (s[a] - s[b]);
            }
        }
        p += w * v[a];
    }
    p / 3.0
}

/// Δp = p(front) − p(back) at (0.15, 0.2) and (0.25, 0.2), in benchmark units.
pub fn pressure_drop(s: &Sim, c: &Case) -> f64 {
    let d = c.d as f64;
    let (cx, cy) = cylinder_centre(c);
    let dp = surface_pressure(&s.lbm, cx - 0.5 * d, cy, -1.0) - surface_pressure(&s.lbm, cx + 0.5 * d, cy, 1.0);
    dp / (c.u_mean * c.u_mean) * DP_SCALE
}

/// Steady case 2D-1: run until C_d changes by less than `tol` (relative) over one convective
/// time D/Ū, or until `max_t` convective times have passed.
pub fn run_steady(c: &Case, tol: f64, max_t: f64) -> Outcome {
    let mut s = setup(c);
    let t_conv = (c.d as f64 / c.u_mean).round() as u64;
    let max_steps = (max_t * t_conv as f64) as u64;
    let t0 = Instant::now();
    let mut prev = f64::NAN;
    let mut residual = None;
    // Never stop before the ramp is done and the start-up transient has crossed the cylinder.
    let min_steps = s.ramp + 10 * t_conv;
    while s.lbm.time < max_steps {
        for _ in 0..t_conv {
            s.lbm.step();
            ramp(&mut s);
        }
        let cd = coefficients(&s).0;
        let r = ((cd - prev) / cd).abs();
        residual = Some(r);
        prev = cd;
        if s.lbm.time >= min_steps && r < tol {
            break;
        }
        if !s.lbm.is_healthy() {
            break;
        }
    }
    let (cd, cl) = coefficients(&s);
    finish(c, &s, t0, cd, cl, None, None, None, residual)
}

/// Periodic case 2D-2: run `warm_t` convective times for the wake to settle, then measure the
/// maxima and frequency over `measure_t` more.
pub fn run_periodic(c: &Case, warm_t: f64, measure_t: f64) -> Outcome {
    let mut s = setup(c);
    let t_conv = c.d as f64 / c.u_mean;
    // Warm-up counts from the end of the inlet ramp.
    let warm = s.ramp + (warm_t * t_conv) as u64;
    let total = warm + (measure_t * t_conv) as u64;
    let t0 = Instant::now();
    let (mut cd_max, mut cl_max) = (f64::MIN, f64::MIN);
    let (mut cd_min, mut cl_min) = (f64::MAX, f64::MAX);
    let mut drag = Vec::new();
    let mut lift = Vec::new();
    while s.lbm.time < total {
        s.lbm.step();
        ramp(&mut s);
        if s.lbm.time > warm {
            let (cd, cl) = coefficients(&s);
            cd_max = cd_max.max(cd);
            cl_max = cl_max.max(cl);
            cd_min = cd_min.min(cd);
            cl_min = cl_min.min(cl);
            drag.push(cd);
            lift.push(cl);
        }
    }
    if std::env::var_os("NSIM_2D2_RIPPLE").is_some() && lift.len() > 2 {
        // Period-2 content of the lift: the RMS of half the second difference, which passes
        // the step-to-step mode in full and the shedding (thousands of steps long) hardly at all.
        let n = (lift.len() - 2) as f64;
        let rms = (lift.windows(3).map(|w| (0.5 * (w[0] - 2.0 * w[1] + w[2])).powi(2)).sum::<f64>() / n).sqrt();
        let max = lift.windows(3).map(|w| (0.5 * (w[0] - 2.0 * w[1] + w[2])).abs()).fold(0.0, f64::max);
        let half = |s: &[f64]| (s.windows(3).map(|w| (0.5 * (w[0] - 2.0 * w[1] + w[2])).powi(2)).sum::<f64>() / (s.len() - 2) as f64).sqrt();
        let (a, b) = lift.split_at(lift.len() / 2);
        eprintln!("lift period-2 ripple: rms {rms:.3e}, max {max:.3e}, rms first/second half {:.3e}/{:.3e}", half(a), half(b));
    }
    let st = crate::diagnostics::dominant_frequency(&lift).map(|f| f * t_conv);
    let (cd, cl) = coefficients(&s);
    let mut o = finish(c, &s, t0, cd, cl, Some(cd_max), Some(cl_max), st, None);
    // Means over whole shedding periods only, so a part period does not bias them: from the
    // first to the last upward zero crossing of the lift about its mid-range.
    let mid = 0.5 * (cl_max + cl_min);
    let ups: Vec<usize> = (1..lift.len()).filter(|&k| lift[k - 1] < mid && lift[k] >= mid).collect();
    if let (Some(&a), Some(&b)) = (ups.first(), ups.last()) {
        if b > a {
            let mean = |v: &[f64]| v[a..b].iter().sum::<f64>() / (b - a) as f64;
            o.cd_mean = Some(mean(&drag));
            o.cl_mean = Some(mean(&lift));
        }
    }
    o.cd_min = Some(cd_min);
    o.cl_min = Some(cl_min);
    o
}

/// The inlet ramp from `Sim::step`, without the dye, tracer and history work.
pub fn ramp(s: &mut Sim) {
    let k = Sim::ramp_factor(s.ramp, s.lbm.time);
    if let Boundary::Inlet { ux, .. } = s.inlets().left {
        s.lbm.edges.left = Boundary::Inlet { ux: ux * k, uy: 0.0 };
    }
}

/// (C_d, C_l) from the last step's obstacle force, with lift positive upwards.
pub fn coefficients(s: &Sim) -> (f64, f64) {
    let q = 0.5 * (s.u_ref as f64).powi(2) * s.l_ref as f64;
    let f = s.lbm.obstacle_force;
    (f[0] / q, -f[1] / q)
}

#[allow(clippy::too_many_arguments)]
fn finish(
    c: &Case,
    s: &Sim,
    t0: Instant,
    cd: f64,
    cl: f64,
    cd_max: Option<f64>,
    cl_max: Option<f64>,
    st: Option<f64>,
    residual: Option<f64>,
) -> Outcome {
    let seconds = t0.elapsed().as_secs_f64();
    let cells = (s.lbm.nx * s.lbm.ny) as f64;
    Outcome {
        case: *c,
        nx: s.lbm.nx,
        ny: s.lbm.ny,
        tau: s.lbm.tau as f64,
        steps: s.lbm.time,
        seconds,
        mlups: cells * s.lbm.time as f64 / seconds / 1e6,
        cd,
        cl,
        dp: pressure_drop(s, c),
        cd_max,
        cl_max,
        cd_min: None,
        cl_min: None,
        cd_mean: None,
        cl_mean: None,
        st,
        residual,
    }
}
