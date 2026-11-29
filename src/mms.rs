//! Method of manufactured solutions for forcing and curved walls.
//!
//! A steady velocity field is chosen in advance and the body force that makes it an exact
//! solution of the incompressible Navier–Stokes equations is computed from it. The solver is
//! then run with that force, and its steady state is compared with the chosen field. Taylor–Green
//! (`study::taylor_green`) checks the bulk scheme on a periodic box; this check adds the two
//! parts that it cannot reach: a force that varies in space, and walls that cut the lattice
//! at arbitrary distances.
//!
//! The domain is an annulus r₁ ≤ r ≤ r₂ centred in a periodic N × N box, with the cells outside
//! it solid. The flow comes from a stream function
//!
//! ψ = A s²(1 − s)² g(θ),  s = (r − r₁)/(r₂ − r₁),  g = 1 + ½ cos 2θ + 0.3 sin θ,
//!
//! with u = ∂ψ/∂y and v = −∂ψ/∂x. It is divergence-free by construction, and the double roots
//! of ψ at both circles make u = 0 there, so the no-slip condition holds on curved walls that the
//! lattice does not resolve. The g(θ) factor breaks the rotational symmetry, so the flow is not
//! Couette flow and the advective term (u·∇)u is not a pure pressure gradient. The pressure is
//! taken as zero, so the force is
//!
//! F = (u·∇)u − ν∇²u   (ρ = 1),
//!
//! and the lattice density should stay at 1 up to compressibility errors of order Ma².
//!
//! The derivatives of u in F are taken with fourth-order central differences of the analytic
//! stream function, in coordinates scaled by the gap width, which keeps F accurate to about
//! 10⁻⁸ relative: far below the discretisation errors being measured.

use crate::benchmark::Walls;
use crate::lbm::{Collision, Edges, Lbm};
use crate::Real;
use std::time::Instant;

/// Inner and outer radii as fractions of the box size. Chosen so that the walls cut the links
/// at irregular distances on every grid.
pub const R1: f64 = 0.17;
pub const R2: f64 = 0.43;

/// Steps between mass corrections.
const CORRECT: u64 = 8;

/// One manufactured-solution run.
#[derive(Clone, Debug)]
pub struct MmsPoint {
    pub n: usize,
    pub walls: Walls,
    pub collision: Collision,
    pub tau: f64,
    /// Peak speed of the manufactured field, in lattice units.
    pub u_max: f64,
    /// Reynolds number U_max·(r₂ − r₁)/ν.
    pub re: f64,
    pub steps: u64,
    /// Relative L2 error of the velocity over the fluid cells.
    pub l2: f64,
    /// Largest velocity error over the fluid cells, relative to U_max.
    pub linf: f64,
    /// Largest |ρ − 1| over the fluid cells.
    pub rho_dev: f64,
    /// Relative change of the velocity over the last check interval.
    pub residual: f64,
    pub seconds: f64,
}

/// A manufactured flow given by its stream function ψ(ξ, η) in scaled coordinates.
struct Field<P: Fn(f64, f64) -> f64> {
    psi: P,
}

impl<P: Fn(f64, f64) -> f64> Field<P> {
    /// Velocity (∂ψ/∂η, −∂ψ/∂ξ).
    fn vel(&self, x: f64, y: f64) -> [f64; 2] {
        let p = &self.psi;
        [d1(|t| p(x, t), y, 1e-3), -d1(|t| p(t, y), x, 1e-3)]
    }

    /// (u·∇)u − ν̂∇²u in scaled coordinates, for unit amplitude.
    fn force(&self, x: f64, y: f64, nu_hat: f64) -> [f64; 2] {
        const H: f64 = 1e-2;
        let u = self.vel(x, y);
        let mut f = [0.0; 2];
        for k in 0..2 {
            let ux = d1(|t| self.vel(t, y)[k], x, H);
            let uy = d1(|t| self.vel(x, t)[k], y, H);
            let lap = d2(|t| self.vel(t, y)[k], x, H) + d2(|t| self.vel(x, t)[k], y, H);
            f[k] = u[0] * ux + u[1] * uy - nu_hat * lap;
        }
        f
    }
}

/// The annulus stream function. It is polynomial in s, so it is smooth across the walls and
/// the difference stencils near them see no kink.
fn annulus_psi(a1: f64, a2: f64) -> impl Fn(f64, f64) -> f64 {
    move |x, y| {
        let r = (x * x + y * y).sqrt();
        let s = (r - a1) / (a2 - a1);
        let (c, sn) = (x / r, y / r);
        let g = 1.0 + 0.5 * (c * c - sn * sn) + 0.3 * sn;
        s * s * (1.0 - s) * (1.0 - s) * g
    }
}

/// Fourth-order central first derivative.
fn d1(f: impl Fn(f64) -> f64, x: f64, h: f64) -> f64 {
    (f(x - 2.0 * h) - 8.0 * f(x - h) + 8.0 * f(x + h) - f(x + 2.0 * h)) / (12.0 * h)
}

/// Fourth-order central second derivative.
fn d2(f: impl Fn(f64) -> f64, x: f64, h: f64) -> f64 {
    (-f(x - 2.0 * h) + 16.0 * f(x - h) - 30.0 * f(x) + 16.0 * f(x + h) - f(x + 2.0 * h)) / (12.0 * h * h)
}

/// Run the annulus on an n × n box at relaxation time τ and Reynolds number `re`, until the
/// velocity changes by less than `tol` (relative) over n²/8 steps, or `max_steps`.
pub fn annulus(n: usize, walls: Walls, collision: Collision, tau: f64, re: f64, tol: f64, max_steps: u64) -> MmsPoint {
    annulus_base(n, walls, collision, tau, re, tol, max_steps).0
}

/// [`annulus`], also returning the solver in its final state, for linearisation about it
/// (`crate::perturb`). A negative `re` reverses the field: its force is the exact one for
/// u → −u, since only the viscous part changes sign. `re` = 0 is the rest state.
pub fn annulus_base(n: usize, walls: Walls, collision: Collision, tau: f64, re: f64, tol: f64, max_steps: u64) -> (MmsPoint, Lbm) {
    let nf = n as f64;
    let (c, r1, r2) = (0.5 * nf, R1 * nf, R2 * nf);
    let g = r2 - r1;
    let (a1, a2) = (r1 / g, r2 / g);
    let field = Field { psi: annulus_psi(a1, a2) };
    // Peak speed of the unit-amplitude field, found on a fine polar sample.
    let mut vmax: f64 = 0.0;
    for i in 0..400 {
        for j in 0..=200 {
            let th = i as f64 * std::f64::consts::TAU / 400.0;
            let r = a1 + (a2 - a1) * j as f64 / 200.0;
            let v = field.vel(r * th.cos(), r * th.sin());
            vmax = vmax.max(v[0].hypot(v[1]));
        }
    }
    let inside = move |x: f64, y: f64| {
        let r = ((x - c).powi(2) + (y - c).powi(2)).sqrt();
        r < r1 || r > r2
    };
    solve(n, &field, g, c, vmax, Some(inside), false, walls, collision, tau, re, tol, max_steps)
}

/// Circular Couette flow in the annulus of [`annulus`], with the inner wall rotating and the
/// outer wall at rest: u_θ = A r + B/r, the exact steady solution, with ψ = −(A r²/2 + B ln r).
/// Unlike [`annulus`], the velocity at the inner wall is not zero, so this checks the
/// moving-wall term of each interpolated rule ([`Lbm::set_wall_velocity`]). With p = 0 the
/// force is the centripetal −u_θ²/r r̂, since ∇²u = 0. The Reynolds number uses the inner wall
/// speed and the gap.
pub fn couette(n: usize, walls: Walls, collision: Collision, tau: f64, re: f64, tol: f64, max_steps: u64) -> MmsPoint {
    let nf = n as f64;
    let (c, r1, r2) = (0.5 * nf, R1 * nf, R2 * nf);
    let g = r2 - r1;
    let (a1, a2) = (r1 / g, r2 / g);
    // u_θ(a1) = 1 and u_θ(a2) = 0.
    let a = a1 / (a1 * a1 - a2 * a2);
    let b = -a * a2 * a2;
    let field = Field {
        psi: move |x: f64, y: f64| {
            let r2_ = x * x + y * y;
            -(0.5 * a * r2_ + 0.5 * b * r2_.ln())
        },
    };
    let inside = move |x: f64, y: f64| {
        let r = ((x - c).powi(2) + (y - c).powi(2)).sqrt();
        r < r1 || r > r2
    };
    solve(n, &field, g, c, 1.0, Some(inside), true, walls, collision, tau, re, tol, max_steps).0
}

/// A wall-free check of the forcing alone: ψ = sin ξ sin η (1 + 0.3 cos ξ) on a periodic n × n
/// box with ξ = 2πx/n. The Reynolds number uses the length n/2π.
pub fn periodic(n: usize, collision: Collision, tau: f64, re: f64, tol: f64, max_steps: u64) -> MmsPoint {
    let field = Field { psi: |x: f64, y: f64| x.sin() * y.sin() * (1.0 + 0.3 * x.cos()) };
    let mut vmax: f64 = 0.0;
    for i in 0..400 {
        for j in 0..400 {
            let v = field.vel(i as f64 * std::f64::consts::TAU / 400.0, j as f64 * std::f64::consts::TAU / 400.0);
            vmax = vmax.max(v[0].hypot(v[1]));
        }
    }
    let g = n as f64 / std::f64::consts::TAU;
    solve(n, &field, g, 0.0, vmax, None::<fn(f64, f64) -> bool>, false, Walls::Staircase, collision, tau, re, tol, max_steps).0
}

/// Shared driver: the flow is `field` in coordinates ξ = (x − c)/g, with peak speed `vmax` at
/// unit amplitude. `inside` marks solid points; `None` is a fully periodic box. With `moving`,
/// the curved walls move with the exact field where each link crosses them.
#[allow(clippy::too_many_arguments)]
fn solve<P: Fn(f64, f64) -> f64>(
    n: usize,
    field: &Field<P>,
    g: f64,
    c: f64,
    vmax: f64,
    inside: Option<impl Fn(f64, f64) -> bool + Sync + Copy>,
    moving: bool,
    walls: Walls,
    collision: Collision,
    tau: f64,
    re: f64,
    tol: f64,
    max_steps: u64,
) -> (MmsPoint, Lbm) {
    let nu = (tau - 0.5) / 3.0;
    // U = Re ν / g, and the field amplitude that gives that peak speed.
    let u_max = re * nu / g;
    let amp = u_max / vmax;
    let inside = move |x: f64, y: f64| inside.is_some_and(|f| f(x, y));
    let mut l = Lbm::new(n, n, nu as Real, Edges::periodic());
    l.collision = collision;
    let mut solid = vec![false; n * n];
    let mut exact = vec![[0.0f64; 2]; n * n];
    let mut force = vec![[0.0 as Real; 2]; n * n];
    // In scaled coordinates u = amp·û and x = G·ξ, so (u·∇)u = amp²/G (û·∇̂)û and
    // ν∇²u = ν·amp/G² ∇̂²û. One call with ν̂ = ν/(amp·G) gives both up to the factor amp²/G.
    let nu_s = nu / (amp * g);
    for y in 0..n {
        for x in 0..n {
            let (px, py) = (x as f64 + 0.5, y as f64 + 0.5);
            let k = y * n + x;
            if inside(px, py) {
                solid[k] = true;
                continue;
            }
            let (xs, ys) = ((px - c) / g, (py - c) / g);
            let v = field.vel(xs, ys);
            exact[k] = [amp * v[0], amp * v[1]];
            // At rest (amp = 0) the force is zero; ν̂ would be infinite.
            let f = if amp == 0.0 { [0.0; 2] } else { field.force(xs, ys, nu_s) };
            force[k] = [(amp * amp / g * f[0]) as Real, (amp * amp / g * f[1]) as Real];
        }
    }
    l.set_solid_mask(solid.clone());
    if walls != Walls::Staircase && solid.iter().any(|&b| b) {
        l.set_curved_walls(inside);
        l.set_wall_scheme(walls.scheme());
        l.apply_cli_lag_env();
        if moving {
            l.set_wall_velocity(|x, y| {
                let v = field.vel((x - c) / g, (y - c) / g);
                (amp * v[0], amp * v[1])
            });
        }
    }
    l.force_field = Some(force);
    l.init(|x, y| {
        let e = exact[y * n + x];
        (1.0, e[0] as Real, e[1] as Real)
    });
    // Linear interpolated bounce-back leaks mass, and this domain is closed: restore the
    // initial mass every few steps (see `Lbm::add_mass`).
    let m0 = l.mass();
    let correct: u64 = std::env::var("NSIM_MMS_CORRECT").ok().and_then(|s| s.parse().ok()).unwrap_or(CORRECT);
    let every = ((n * n) as u64 / 8).max(200).div_ceil(correct) * correct;
    let mut injected = 0.0f64;
    let t0 = Instant::now();
    // Optional twin run a tiny distance away: the growth of the gap is the leading Lyapunov
    // exponent of the scheme about this flow (power iteration on the tangent map).
    let lyap_amp = 1e-9;
    let mut twin = std::env::var_os("NSIM_MMS_LYAP").map(|_| {
        let mut t = l.clone();
        let mut seed = 0x9E3779B97F4A7C15u64;
        t.init(|x, y| {
            let e = exact[y * n + x];
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            let r = (seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5;
            (1.0, (e[0] + 1e-3 * r) as Real, (e[1] - 1e-3 * r) as Real)
        });
        let d = t.scale_deviation_from(&l, 1.0);
        t.scale_deviation_from(&l, lyap_amp / d);
        t
    });
    let mut lyap = f64::NAN;
    let mut prev: Vec<[f64; 2]> = vel(&l);
    let (mut steps, mut residual) = (0u64, f64::INFINITY);
    while steps < max_steps {
        for k in 0..every {
            l.step();
            if let Some(t) = twin.as_mut() {
                t.step();
            }
            if (k + 1) % correct == 0 {
                let dm = m0 - l.mass();
                injected += dm;
                l.add_mass(dm);
                if let Some(t) = twin.as_mut() {
                    let dm = m0 - t.mass();
                    t.add_mass(dm);
                }
            }
        }
        if let Some(t) = twin.as_mut() {
            let d = t.scale_deviation_from(&l, 1.0);
            lyap = (d / lyap_amp).ln() / every as f64;
            t.scale_deviation_from(&l, lyap_amp / d);
        }
        steps += every;
        let cur = vel(&l);
        let (mut num, mut den) = (0.0, 0.0);
        for k in 0..n * n {
            if !solid[k] {
                num += (cur[k][0] - prev[k][0]).powi(2) + (cur[k][1] - prev[k][1]).powi(2);
                den += cur[k][0].powi(2) + cur[k][1].powi(2);
            }
        }
        residual = (num / den).sqrt();
        if std::env::var_os("NSIM_MMS_TRACE").is_some() {
            let (mut best, mut at) = (0.0f64, 0usize);
            for k in 0..n * n {
                let d = (cur[k][0] - prev[k][0]).hypot(cur[k][1] - prev[k][1]);
                if !solid[k] && d > best {
                    best = d;
                    at = k;
                }
            }
            let (ax, ay) = ((at % n) as f64 + 0.5 - c, (at / n) as f64 + 0.5 - c);
            eprintln!("  max change {best:.3e} at ({}, {}) r/n {:.4} theta {:.1}", at % n, at / n, ax.hypot(ay) / n as f64, ay.atan2(ax).to_degrees());
        }
        prev = cur;
        if std::env::var_os("NSIM_MMS_TRACE").is_some() {
            let mass: f64 = (0..n * n).filter(|&k| !solid[k]).map(|k| l.rho[k] as f64).sum();
            let um = prev.iter().map(|v| v[0].hypot(v[1])).fold(0.0, f64::max);
            eprintln!("step {steps} residual {residual:.3e} mass {mass:.6} max|u| {um:.4e} leak/step/u_max {:.4e} lyapunov/step {lyap:.4e}", injected / every as f64 / u_max);
        }
        injected = 0.0;
        if !l.is_healthy() || (residual < tol && std::env::var_os("NSIM_MMS_LYAP").is_none()) {
            break;
        }
    }
    let seconds = t0.elapsed().as_secs_f64();
    let (mut num, mut den, mut linf, mut rho_dev) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    for k in 0..n * n {
        if solid[k] {
            continue;
        }
        let (du, dv) = (prev[k][0] - exact[k][0], prev[k][1] - exact[k][1]);
        num += du * du + dv * dv;
        den += exact[k][0].powi(2) + exact[k][1].powi(2);
        linf = linf.max(du.hypot(dv));
        rho_dev = rho_dev.max((l.rho[k] as f64 - 1.0).abs());
    }
    if let Some(path) = std::env::var_os("NSIM_MMS_DUMP") {
        let mut csv = String::from("x,y,u,v,ue,ve,rho\n");
        for k in 0..n * n {
            if !solid[k] {
                use std::fmt::Write as _;
                let _ = writeln!(csv, "{},{},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e}", k % n, k / n, prev[k][0], prev[k][1], exact[k][0], exact[k][1], l.rho[k]);
            }
        }
        let _ = std::fs::write(path, csv);
    }
    if let (Some(t), Some(path)) = (twin.as_ref(), std::env::var_os("NSIM_MMS_LYAP_DUMP")) {
        use std::fmt::Write as _;
        let mut csv = String::from("x,y,i,d\n");
        for y in 0..n {
            for x in 0..n {
                if solid[y * n + x] {
                    continue;
                }
                let (a, b) = (t.populations(x, y), l.populations(x, y));
                for i in 0..9 {
                    let _ = writeln!(csv, "{x},{y},{i},{:.6e}", (a[i] - b[i]) as f64 / lyap_amp);
                }
            }
        }
        let _ = std::fs::write(path, csv);
    }
    if let Ok(which) = std::env::var("NSIM_MMS_SPECTRUM") {
        // Exact spectrum of the step about the converged flow (`crate::spectrum`). It is the
        // raw step map: the periodic mass correction is not part of it. `cli` switches the
        // wall to plain CLI first: damped CLI has exactly the same steady state, so a run with
        // `--walls cli-damped` gives plain CLI a base flow that it cannot converge to itself.
        if which == "cli" {
            l.set_wall_scheme(crate::lbm::WallScheme::Cli);
        }
        let e = crate::spectrum::spectrum(&l);
        let (mass, lead) = crate::spectrum::split_mass_mode(&e);
        let top: Vec<String> =
            e.iter().take(6).map(|z| format!("{:.10}@{:.4}pi", z.abs(), z.arg() / std::f64::consts::PI)).collect();
        let mass_rate = mass.map_or(f64::NAN, |z| z.abs().ln());
        let stag_rate = crate::spectrum::staggered(&e).map_or(f64::NAN, |z| z.abs().ln());
        eprintln!(
            "spectrum n={} mass_rate={:.4e} stag_rate={:.4e} lead |λ|={:.12} arg/π={:.4} rate={:.4e} top: {}",
            e.len(), mass_rate, stag_rate, lead.abs(), lead.arg() / std::f64::consts::PI, lead.abs().ln(), top.join(" ")
        );
    }
    if let Ok(which) = std::env::var("NSIM_MMS_ARNOLDI") {
        // The staggered mode alone, by matrix-free Arnoldi (`crate::arnoldi`), which reaches
        // grids the dense spectrum cannot. `cli` switches to plain CLI first, as above.
        if which == "cli" {
            l.set_wall_scheme(crate::lbm::WallScheme::Cli);
        }
        let mut opt = crate::arnoldi::ArnoldiOptions::default();
        if let Some(k) = std::env::var("NSIM_ARNOLDI_KRYLOV").ok().and_then(|s| s.parse().ok()) {
            opt.krylov = k;
        }
        let t = Instant::now();
        let m = crate::arnoldi::staggered_mode(&l, &opt);
        let ritz: Vec<String> = m.ritz.iter().map(|z| format!("{:.10}@{:.4}pi", z.abs(), z.arg() / std::f64::consts::PI)).collect();
        eprintln!(
            "arnoldi n={} u_max={:.6} lambda={:.12}{:+.3e}i abs={:.12} rate={:.5e} rate/u_max2={:.5} residual={:.2e} estimate={:.2e} matvecs={} cycles={} seconds={:.1} ritz: {}",
            m.n, u_max, m.lambda.re, m.lambda.im, m.lambda.abs(), m.rate(), m.rate() / (u_max * u_max), m.residual, m.estimate, m.matvecs, m.cycles,
            t.elapsed().as_secs_f64(), ritz.join(" ")
        );
        if m.estimate > opt.tol {
            eprintln!("warning: arnoldi did not converge (estimate {:.1e} > {:.0e}); raise NSIM_ARNOLDI_KRYLOV", m.estimate, opt.tol);
        }
    }
    let point = MmsPoint {
        n,
        walls,
        collision,
        tau,
        u_max,
        re,
        steps,
        l2: (num / den).sqrt(),
        linf: linf / u_max,
        rho_dev,
        residual,
        seconds,
    };
    (point, l)
}

fn vel(l: &Lbm) -> Vec<[f64; 2]> {
    l.ux.iter().zip(&l.uy).map(|(&u, &v)| [u as f64, v as f64]).collect()
}
