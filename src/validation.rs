//! Checks against known solutions:
//!
//! * **Poiseuille** — force-driven channel, exact parabolic profile.
//! * **Taylor–Green** — decaying periodic vortex array, exact exponential energy decay.
//! * **Lid-driven cavity** — centre-line velocity vs Ghia, Ghia & Shin (1982), Re = 100 / 1000.
//! * **Forced channel at τ = 0.55** — the Poiseuille profile again, far from τ = 1, where a
//!   forcing error in the regularized collision would show.
//! * **Cylinder** (`--full`) — Strouhal number of the von Kármán street at Re = 100.
//! * **Schäfer–Turek 2D-1 and 2D-2** (`--full`) — drag, lift, pressure drop and Strouhal number
//!   of the confined cylinder against the reference values of Schäfer & Turek (1996), with
//!   interpolated (Bouzidi) walls at D = 20 cells. The limits are what this resolution reaches;
//!   `nsim study cylinder` shows the errors falling at second order as D grows.

use crate::scenarios::{self, Params};
use crate::sim::Sim;
use crate::Real;
use std::f64::consts::PI;

pub struct Check {
    pub name: String,
    pub metric: String,
    pub value: f64,
    pub tolerance: f64,
    pub pass: bool,
    pub detail: String,
}

impl Check {
    fn below(name: &str, metric: &str, value: f64, tol: f64, detail: String) -> Check {
        Check {
            name: name.into(),
            metric: metric.into(),
            value,
            tolerance: tol,
            pass: value.is_finite() && value <= tol,
            detail,
        }
    }
}

// ---------------------------------------------------------------- Poiseuille

/// Relative L2 error of the centre-column profile against u(y) = F/(2ν)·y(H−y).
pub fn poiseuille_error(sim: &Sim) -> f64 {
    let l = &sim.lbm;
    let h = l.ny as f64;
    let nu = l.viscosity() as f64;
    let f = l.force[0] as f64;
    let x = l.nx / 2;
    let (mut num, mut den) = (0.0, 0.0);
    for y in 0..l.ny {
        let yc = y as f64 + 0.5; // halfway bounce-back puts the walls at y = 0 and y = H
        let exact = f / (2.0 * nu) * yc * (h - yc);
        let u = l.ux[l.idx(x, y)] as f64;
        num += (u - exact).powi(2);
        den += exact * exact;
    }
    (num / den).sqrt()
}

pub fn poiseuille(ny: usize) -> Check {
    let mut sim = scenarios::poiseuille(&Params { nx: Some(8), ny: Some(ny), ..Default::default() });
    let steps = (ny * ny * 40) as u64;
    for _ in 0..steps {
        sim.lbm.step();
    }
    let e = poiseuille_error(&sim);
    Check::below(
        "Poiseuille channel",
        "rel. L2 error",
        e,
        0.01,
        format!("{ny} cells across, {steps} steps"),
    )
}

// ---------------------------------------------------------------- Taylor–Green

/// Ratio E(t)/E_exact(t) − 1, where E_exact = E₀·exp(−4νk²t).
pub fn taylor_green_error(sim: &Sim) -> f64 {
    let l = &sim.lbm;
    let n = l.nx as f64;
    let k = 2.0 * PI / n;
    let nu = l.viscosity() as f64;
    let u0 = sim.u_ref as f64;
    let e0 = u0 * u0 / 4.0; // ½⟨u²+v²⟩ of the initial field
    let exact = e0 * (-4.0 * nu * k * k * l.time as f64).exp();
    crate::diagnostics::kinetic_energy(l) / exact - 1.0
}

pub fn taylor_green(n: usize) -> Check {
    let mut sim = scenarios::taylor_green(&Params { nx: Some(n), re: Some(n as f64 * 0.04 / 0.1), u: Some(0.04), ..Default::default() });
    let k = 2.0 * PI / n as f64;
    let nu = sim.lbm.viscosity() as f64;
    // Run until the energy has dropped to ~25 %.
    let steps = ((4.0f64).ln() / (4.0 * nu * k * k)) as u64;
    for _ in 0..steps {
        sim.lbm.step();
    }
    let e = taylor_green_error(&sim).abs();
    Check::below(
        "Taylor-Green vortex",
        "|E/E_exact - 1|",
        e,
        0.01,
        format!("{n}x{n}, {steps} steps, energy decayed to {:.0}%", 100.0 * (-4.0 * nu * k * k * steps as f64).exp()),
    )
}

// ---------------------------------------------------------------- Cavity

/// Ghia et al. (1982), u/U along the vertical centre line; y measured from the bottom.
const GHIA_Y: [f64; 17] = [
    1.0, 0.9766, 0.9688, 0.9609, 0.9531, 0.8516, 0.7344, 0.6172, 0.5, 0.4531, 0.2813, 0.1719, 0.1016, 0.0703,
    0.0625, 0.0547, 0.0,
];
const GHIA_U100: [f64; 17] = [
    1.0, 0.84123, 0.78871, 0.73722, 0.68717, 0.23151, 0.00332, -0.13641, -0.20581, -0.21090, -0.15662, -0.10150,
    -0.06434, -0.04775, -0.04192, -0.03717, 0.0,
];
const GHIA_U1000: [f64; 17] = [
    1.0, 0.65928, 0.57492, 0.51117, 0.46604, 0.33304, 0.18719, 0.05702, -0.06080, -0.10648, -0.27805, -0.38289,
    -0.29730, -0.22220, -0.20196, -0.18109, 0.0,
];

/// Max |u/U − Ghia| along the vertical centre line, or `None` if Re is not 100 or 1000.
pub fn ghia_error(sim: &Sim) -> Option<f64> {
    let re = sim.reynolds().round() as i64;
    let table = match re {
        100 => &GHIA_U100,
        1000 => &GHIA_U1000,
        _ => return None,
    };
    let l = &sim.lbm;
    let n = l.ny;
    let u = sim.u_ref as f64;
    // Profile at the centre column (average the two middle columns for even nx).
    let (c0, c1) = if l.nx.is_multiple_of(2) { (l.nx / 2 - 1, l.nx / 2) } else { (l.nx / 2, l.nx / 2) };
    // Points (y_from_bottom, u/U) including the walls.
    let mut prof: Vec<(f64, f64)> = vec![(0.0, 0.0)];
    for j in (0..n).rev() {
        let yb = 1.0 - (j as f64 + 0.5) / n as f64;
        let v = 0.5 * (l.ux[l.idx(c0, j)] + l.ux[l.idx(c1, j)]) as f64 / u;
        prof.push((yb, v));
    }
    prof.push((1.0, 1.0));
    let interp = |y: f64| {
        let i = prof.windows(2).position(|w| y >= w[0].0 && y <= w[1].0).unwrap_or(prof.len() - 2);
        let (a, b) = (prof[i], prof[i + 1]);
        a.1 + (b.1 - a.1) * (y - a.0) / (b.0 - a.0).max(1e-12)
    };
    Some(GHIA_Y.iter().zip(table).map(|(&y, &g)| (interp(y) - g).abs()).fold(0.0, f64::max))
}

/// Run a sim until max|Δu| over `every` steps drops below `tol·U`, or `max_steps` is hit.
pub fn run_to_steady(sim: &mut Sim, every: u64, tol: f64, max_steps: u64) -> u64 {
    let mut prev = sim.lbm.ux.clone();
    while sim.lbm.time < max_steps {
        for _ in 0..every {
            sim.lbm.step();
        }
        let d = sim
            .lbm
            .ux
            .iter()
            .zip(&prev)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0 as Real, Real::max) as f64;
        prev.copy_from_slice(&sim.lbm.ux);
        if d < tol * sim.u_ref as f64 {
            break;
        }
    }
    sim.lbm.time
}

pub fn cavity(n: usize, re: f64) -> Check {
    let mut sim = scenarios::cavity(&Params { nx: Some(n), re: Some(re), u: Some(0.1), ..Default::default() });
    sim.dye = None;
    let steps = run_to_steady(&mut sim, 500, 1e-5, 400_000);
    let e = ghia_error(&sim).unwrap_or(f64::NAN);
    Check::below(
        &format!("Lid-driven cavity Re={re}"),
        "max |u/U - Ghia|",
        e,
        if re > 500.0 { 0.04 } else { 0.02 },
        format!("{n}x{n}, steady after {steps} steps"),
    )
}

// ---------------------------------------------------------------- Cylinder

pub fn cylinder_strouhal(ny: usize) -> Check {
    let mut sim = scenarios::cylinder(&Params { ny: Some(ny), re: Some(100.0), ..Default::default() }).expect("default cylinder");
    sim.dye = None;
    let flow_throughs = 4.0; // one extra for the start-up ramp and wake onset
    let steps = (flow_throughs * sim.lbm.nx as f64 / sim.u_ref as f64) as u64;
    for _ in 0..steps {
        sim.step();
    }
    let st = sim.strouhal().unwrap_or(f64::NAN);
    // Unconfined Re=100: St ≈ 0.164-0.167; 12.5 % blockage raises it slightly.
    let err = (st - 0.175).abs();
    Check::below(
        "Cylinder wake Re=100",
        "|St - 0.175|",
        err,
        0.02,
        format!("St = {st:.4}, D = {:.0} cells, {steps} steps", sim.l_ref),
    )
}

// ---------------------------------------------------------------- forced channel, low τ

/// Force-driven channel at a given τ with the regularized collision (the default).
pub fn forced_channel(ny: usize, tau: f64) -> Check {
    use crate::lbm::{Boundary, Edges, Lbm};
    let nu = (tau - 0.5) / 3.0;
    let mut e = Edges::periodic();
    e.top = Boundary::Wall;
    e.bottom = Boundary::Wall;
    let mut l = Lbm::new(4, ny, nu as Real, e);
    let f = 8.0 * nu * 0.05 / (ny * ny) as f64;
    l.force[0] = f as Real;
    let steps = (1.5 * (ny * ny) as f64 / nu) as u64;
    for _ in 0..steps {
        l.step();
    }
    let h = ny as f64;
    let (mut num, mut den) = (0.0, 0.0);
    for y in 0..ny {
        let yc = y as f64 + 0.5;
        let exact = f / (2.0 * nu) * yc * (h - yc);
        num += (l.ux[l.idx(1, y)] as f64 - exact).powi(2);
        den += exact * exact;
    }
    Check::below(
        &format!("Forced channel, tau={tau}"),
        "rel. L2 error",
        (num / den).sqrt(),
        0.01,
        format!("{ny} cells across, {steps} steps, regularized collision"),
    )
}

// ---------------------------------------------------------------- Schäfer–Turek

fn rel(v: f64, r: f64) -> f64 {
    (v - r).abs() / r
}

/// Schäfer–Turek 2D-1 (Re = 20, steady): C_d and Δp relative errors. τ = 0.59.
pub fn schafer_turek_2d1(d: usize) -> Vec<Check> {
    use crate::benchmark::{run_steady, Case, Walls, REF_2D1_CD, REF_2D1_DP};
    let c = Case { d, re: 20.0, u_mean: 0.03 * 20.0 / d as f64, walls: Walls::Bouzidi, collision: crate::lbm::Collision::Regularized };
    let o = run_steady(&c, 1e-7, 400.0);
    let detail = |v: f64, r: f64| format!("{v:.4} vs {r:.4}, D = {d}, tau = {:.3}, {} steps", o.tau, o.steps);
    vec![
        Check::below("Schafer-Turek 2D-1 drag", "|C_d/ref - 1|", rel(o.cd, REF_2D1_CD.target()), CD_2D1_TOL, detail(o.cd, REF_2D1_CD.target())),
        Check::below("Schafer-Turek 2D-1 pressure drop", "|dp/ref - 1|", rel(o.dp, REF_2D1_DP.target()), DP_2D1_TOL, detail(o.dp, REF_2D1_DP.target())),
    ]
}

/// Schäfer–Turek 2D-2 (Re = 100, periodic): C_d,max, C_l,max and St. τ = 0.536.
pub fn schafer_turek_2d2(d: usize) -> Vec<Check> {
    use crate::benchmark::{run_periodic, Case, Walls, REF_2D2_CDMAX, REF_2D2_CLMAX, REF_2D2_ST};
    let c = Case { d, re: 100.0, u_mean: 0.06 * 20.0 / d as f64, walls: Walls::Bouzidi, collision: crate::lbm::Collision::Regularized };
    let o = run_periodic(&c, 60.0, 30.0);
    let (cd, cl, st) = (o.cd_max.unwrap_or(f64::NAN), o.cl_max.unwrap_or(f64::NAN), o.st.unwrap_or(f64::NAN));
    let detail = |v: f64, r: f64| format!("{v:.4} vs {r:.4}, D = {d}, tau = {:.3}, {} steps", o.tau, o.steps);
    vec![
        Check::below("Schafer-Turek 2D-2 peak drag", "|C_d,max/ref - 1|", rel(cd, REF_2D2_CDMAX.target()), CDMAX_2D2_TOL, detail(cd, REF_2D2_CDMAX.target())),
        Check::below("Schafer-Turek 2D-2 peak lift", "|C_l,max/ref - 1|", rel(cl, REF_2D2_CLMAX.target()), CLMAX_2D2_TOL, detail(cl, REF_2D2_CLMAX.target())),
        Check::below("Schafer-Turek 2D-2 Strouhal", "|St - ref|", (st - REF_2D2_ST.target()).abs(), ST_2D2_TOL, detail(st, REF_2D2_ST.target())),
    ]
}

/// Limits for the D = 20 Schäfer–Turek checks, 1.5–2 times the error measured there
/// (2D-1: C_d 0.88%, Δp 0.83%; 2D-2: C_d,max 2.7%, C_l,max 1.5%). St uses the half-width of
/// the published band, 0.295–0.305; the measured error is 6.5e-4.
const CD_2D1_TOL: f64 = 0.015;
const DP_2D1_TOL: f64 = 0.015;
const CDMAX_2D2_TOL: f64 = 0.04;
const CLMAX_2D2_TOL: f64 = 0.03;
const ST_2D2_TOL: f64 = 0.005;

pub fn run_all(full: bool) -> Vec<Check> {
    let mut v = vec![poiseuille(32), forced_channel(20, 0.55), taylor_green(64), cavity(64, 100.0)];
    if full {
        v.push(cavity(160, 1000.0));
        v.push(cylinder_strouhal(160));
        v.extend(schafer_turek_2d1(20));
        v.extend(schafer_turek_2d2(20));
    }
    v
}

