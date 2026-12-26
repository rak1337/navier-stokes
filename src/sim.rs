//! A simulation: the flow solver plus optional dye and temperature, reference scales and a
//! per-step history of measurements.

use crate::diagnostics::{dominant_frequency, region_fluctuation};
use crate::geometry::{rasterize_parts, Part};
use crate::tracers::Tracers;
use crate::lbm::{Boundary, Edges, Lbm};
use crate::render::Mode;
use crate::scalar::Scalar;
use crate::Real;
use std::io::Write;
use std::path::Path;

/// Boussinesq buoyancy: body force −gβ(T − T_ref)·ĝ, with ĝ the unit gravity direction.
pub struct Thermal {
    pub field: Scalar,
    /// g·β in lattice units.
    pub g_beta: Real,
    pub t_ref: Real,
    /// Unit vector pointing "down" (the grid is y-down, so usually [0, 1]).
    pub gravity: [Real; 2],
    /// Temperature difference driving the flow, used for the Nusselt number.
    pub delta_t: Real,
    /// Distance between the hot and cold plates in cells.
    pub height: Real,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Sample {
    pub step: u64,
    /// Force on obstacles, lattice units.
    pub fx: f64,
    pub fy: f64,
    /// Cross-flow velocity at the probe.
    pub probe: f64,
    /// Mean squared velocity fluctuation in the wake region.
    pub wake: f64,
}

/// Optional scenario-specific report (validation error, Nusselt number, ...).
pub type Report = fn(&Sim) -> Vec<String>;

pub struct Sim {
    pub name: String,
    pub lbm: Lbm,
    pub dye: Option<Scalar>,
    pub thermal: Option<Thermal>,
    /// Reference velocity and length for Re, force coefficients and Strouhal number.
    pub u_ref: Real,
    pub l_ref: Real,
    /// Unit vector of the free stream.
    pub flow_dir: [Real; 2],
    pub probe: Option<(usize, usize)>,
    pub wake: Option<[usize; 4]>,
    pub history: Vec<Sample>,
    pub default_mode: Mode,
    pub default_steps: u64,
    pub default_every: u64,
    pub notes: Vec<String>,
    pub report: Option<Report>,
    /// Steps over which inlet velocities ramp smoothly from 0 to full speed. An impulsive
    /// start sends a pressure pulse through the domain that low-viscosity runs never damp.
    pub ramp: u64,
    /// Vector parts of the obstacles, for drawing. Their solid cells are in `parts_mask`;
    /// solid cells outside it (drawn by hand, or from an image) are drawn as plain cells.
    pub parts: Vec<Part>,
    pub parts_mask: Vec<bool>,
    /// Streaklines or particle trails for the art view.
    pub tracers: Option<Tracers>,
    /// Rows shown in pictures, `(first, end)`. The rest of the grid lets the wake leave
    /// cleanly through the outlet without being shown.
    pub view: Option<(usize, usize)>,
    /// Steps run before the first frame is written.
    pub default_warmup: u64,
    inlets: Edges,
}

/// Peak lattice speed above which `summary` warns. The lattice Boltzmann method recovers
/// incompressible flow with errors of order Ma², and Ma = |u|·√3; at 0.15 that is Ma ≈ 0.26.
pub const PEAK_SPEED_LIMIT: Real = 0.15;

/// Extra relaxation time at the very edge of a sponge layer.
pub const SPONGE_TAU: Real = 0.5;

/// Per-cell τ increase that rises smoothly to `strength` towards every inlet and outflow edge,
/// over a layer of max(12, n/16) cells. A velocity inlet and a pressure outlet both reflect sound;
/// without the layers, pressure waves from vortex shedding pile up in low-viscosity runs.
pub fn sponge(l: &Lbm, strength: Real) -> Vec<Real> {
    let open = |b: Boundary| matches!(b, Boundary::Inlet { .. } | Boundary::Outflow);
    let e = l.edges;
    let wx = (l.nx / 16).max(12) as Real;
    let wy = (l.ny / 16).max(12) as Real;
    let ramp = |d: Real, w: Real| {
        let t = (1.0 - d / w).max(0.0);
        t * t * (3.0 - 2.0 * t)
    };
    let mut v = vec![0.0; l.nx * l.ny];
    for y in 0..l.ny {
        for x in 0..l.nx {
            let mut s: Real = 0.0;
            if open(e.left) {
                s = s.max(ramp(x as Real, wx));
            }
            if open(e.right) {
                s = s.max(ramp((l.nx - 1 - x) as Real, wx));
            }
            if open(e.top) {
                s = s.max(ramp(y as Real, wy));
            }
            if open(e.bottom) {
                s = s.max(ramp((l.ny - 1 - y) as Real, wy));
            }
            v[y * l.nx + x] = strength * s;
        }
    }
    v
}

impl Sim {
    pub fn new(name: &str, lbm: Lbm, u_ref: Real, l_ref: Real) -> Self {
        Sim {
            name: name.to_string(),
            lbm,
            dye: None,
            thermal: None,
            u_ref,
            l_ref,
            flow_dir: [1.0, 0.0],
            probe: None,
            wake: None,
            history: Vec::new(),
            default_mode: Mode::Dye,
            default_steps: 20_000,
            default_every: 50,
            notes: Vec::new(),
            report: None,
            ramp: 0,
            parts: Vec::new(),
            parts_mask: Vec::new(),
            tracers: None,
            view: None,
            default_warmup: 0,
            inlets: Edges::periodic(),
        }
        .with_inlets()
    }

    fn with_inlets(mut self) -> Self {
        let e = self.lbm.edges;
        self.inlets = e;
        let any = [e.left, e.right, e.top, e.bottom].iter().any(|b| matches!(b, Boundary::Inlet { .. }));
        if any {
            self.ramp = (2 * self.lbm.nx.max(self.lbm.ny)).max(1000) as u64;
            self.lbm.sponge = Some(sponge(&self.lbm, SPONGE_TAU));
        }
        self
    }

    /// Set the obstacle from vector parts: the solid ones become walls.
    pub fn set_parts(&mut self, parts: Vec<Part>) {
        let mask = rasterize_parts(&parts, self.lbm.nx, self.lbm.ny);
        self.lbm.set_solid_mask(mask.clone());
        self.parts = parts;
        self.parts_mask = mask;
    }

    /// Wall rule for the solid parts: `staircase` keeps halfway bounce-back on the cell mask;
    /// `bouzidi`, `cli` and `cli-damped` interpolate to where each link crosses the parts' true
    /// outline. Scenarios built from a mask (`custom`) have no outline and keep staircase walls.
    pub fn set_wall_rule(&mut self, name: &str) -> Result<(), String> {
        use crate::lbm::WallScheme;
        let scheme = match name {
            "staircase" => return Ok(()),
            "bouzidi" => WallScheme::Bouzidi,
            "cli" => WallScheme::Cli,
            "cli-damped" => WallScheme::CliDamped,
            _ => return Err(format!("unknown wall rule {name:?}; one of staircase, bouzidi, cli, cli-damped")),
        };
        let shapes: Vec<_> = self.parts.iter().filter(|p| p.solid).map(|p| p.shape.clone()).collect();
        if shapes.is_empty() {
            self.notes.push(format!("walls      staircase ({name} needs a scenario built from shapes)"));
            return Ok(());
        }
        let links = self.lbm.set_curved_walls(move |x, y| shapes.iter().any(|s| s.contains(x, y)));
        self.lbm.set_wall_scheme(scheme);
        self.notes.push(format!("walls      {name}, {links} curved links"));
        Ok(())
    }

    /// The boundaries at full speed (the inlet ramp scales `lbm.edges` down at the start).
    pub fn inlets(&self) -> Edges {
        self.inlets
    }

    /// Inlet ramp factor applied before the step taken at `time` (smoothstep, held after the ramp).
    pub fn ramp_factor(ramp: u64, time: u64) -> Real {
        if ramp == 0 {
            return 1.0;
        }
        let t = (time.min(ramp) + 1) as Real / ramp as Real;
        t * t * (3.0 - 2.0 * t)
    }

    /// Rows shown in pictures.
    pub fn view_rows(&self) -> (usize, usize) {
        self.view.unwrap_or((0, self.lbm.ny))
    }

    /// Start streaklines (flows with an inlet) or particle trails (closed flows) if there are
    /// none yet.
    pub fn enable_tracers(&mut self) {
        if self.tracers.is_some() {
            return;
        }
        let l = &self.lbm;
        let pitch = (l.nx as Real / 110.0).max(2.5);
        self.tracers = Tracers::streaks(l, pitch, 1.0).or_else(|| {
            let count = (l.nx * l.ny / 60).clamp(500, 12_000);
            let stride = (0.8 / self.u_ref.max(1e-3)).round().max(1.0) as u32;
            Some(Tracers::trails(l, count, 24, stride, 40 * stride))
        });
    }

    fn apply_ramp(&mut self) {
        if self.ramp == 0 || self.lbm.time > self.ramp {
            return;
        }
        let t = (self.lbm.time + 1) as Real / self.ramp as Real;
        let k = t * t * (3.0 - 2.0 * t);
        let scale = |b: Boundary| match b {
            Boundary::Inlet { ux, uy } => Boundary::Inlet { ux: ux * k, uy: uy * k },
            Boundary::MovingWall { ux, uy } => Boundary::MovingWall { ux: ux * k, uy: uy * k },
            other => other,
        };
        let e = self.inlets;
        self.lbm.edges.left = scale(e.left);
        self.lbm.edges.right = scale(e.right);
        self.lbm.edges.top = scale(e.top);
        self.lbm.edges.bottom = scale(e.bottom);
    }

    pub fn step(&mut self) {
        self.apply_ramp();
        if let Some(th) = &self.thermal {
            let n = self.lbm.nx * self.lbm.ny;
            let ff = self.lbm.force_field.get_or_insert_with(|| vec![[0.0; 2]; n]);
            for (v, &t) in ff.iter_mut().zip(&th.field.c) {
                let b = -th.g_beta * (t - th.t_ref);
                *v = [b * th.gravity[0], b * th.gravity[1]];
            }
        }
        self.lbm.step();
        if let Some(d) = &mut self.dye {
            d.step(&self.lbm.ux, &self.lbm.uy, self.lbm.solid());
        }
        if let Some(th) = &mut self.thermal {
            th.field.step(&self.lbm.ux, &self.lbm.uy, self.lbm.solid());
        }
        if let Some(t) = &mut self.tracers {
            t.step(&self.lbm);
        }
        self.record();
    }

    fn record(&mut self) {
        let perp = self.lift_dir();
        let probe = self.probe.map_or(0.0, |(x, y)| {
            let k = self.lbm.idx(x, y);
            (self.lbm.ux[k] * perp[0] + self.lbm.uy[k] * perp[1]) as f64
        });
        let wake = self
            .wake
            .map_or(0.0, |r| region_fluctuation(&self.lbm, r, self.u_ref, self.flow_dir));
        self.history.push(Sample {
            step: self.lbm.time,
            fx: self.lbm.obstacle_force[0],
            fy: self.lbm.obstacle_force[1],
            probe,
            wake,
        });
    }

    /// Direction of "lift": the free stream rotated so that +x flow lifts toward −y (up).
    pub fn lift_dir(&self) -> [Real; 2] {
        [self.flow_dir[1], -self.flow_dir[0]]
    }

    pub fn reynolds(&self) -> f64 {
        (self.u_ref * self.l_ref / self.lbm.viscosity()) as f64
    }

    pub fn mach(&self) -> f64 {
        self.u_ref as f64 * 3f64.sqrt()
    }

    /// (C_d, C_l) from one sample, per unit span with ρ = 1.
    pub fn coefficients(&self, s: &Sample) -> (f64, f64) {
        let q = 0.5 * (self.u_ref as f64).powi(2) * self.l_ref as f64;
        let d = self.flow_dir;
        let p = self.lift_dir();
        let drag = s.fx * d[0] as f64 + s.fy * d[1] as f64;
        let lift = s.fx * p[0] as f64 + s.fy * p[1] as f64;
        (drag / q, lift / q)
    }

    fn tail(&self) -> &[Sample] {
        &self.history[self.history.len() / 2..]
    }

    /// Mean (C_d, C_l) over the second half of the run.
    pub fn mean_coefficients(&self) -> Option<(f64, f64)> {
        let t = self.tail();
        if t.is_empty() || t.iter().all(|s| s.fx == 0.0 && s.fy == 0.0) {
            return None;
        }
        let (cd, cl) = t.iter().fold((0.0, 0.0), |a, s| {
            let c = self.coefficients(s);
            (a.0 + c.0, a.1 + c.1)
        });
        Some((cd / t.len() as f64, cl / t.len() as f64))
    }

    /// Strouhal number f·L/U from lift oscillations (or the probe when there is no obstacle).
    pub fn strouhal(&self) -> Option<f64> {
        let t = self.tail();
        let lift: Vec<f64> = t.iter().map(|s| self.coefficients(s).1).collect();
        let f = dominant_frequency(&lift).or_else(|| {
            let p: Vec<f64> = t.iter().map(|s| s.probe).collect();
            dominant_frequency(&p)
        })?;
        Some(f * self.l_ref as f64 / self.u_ref as f64)
    }

    /// Rayleigh number Ra = gβΔT·H³/(νκ) of thermal convection.
    pub fn rayleigh(&self) -> Option<f64> {
        let th = self.thermal.as_ref()?;
        let kappa = th.field.diffusivity as f64;
        Some(th.g_beta as f64 * th.delta_t as f64 * (th.height as f64).powi(3) / (self.lbm.viscosity() as f64 * kappa))
    }

    /// Nusselt number Nu = 1 + ⟨u_up·T⟩·H/(κ·ΔT) for thermal convection.
    pub fn nusselt(&self) -> Option<f64> {
        let th = self.thermal.as_ref()?;
        let l = &self.lbm;
        let mut s = 0.0f64;
        let mut n = 0usize;
        for k in 0..l.ux.len() {
            if l.solid()[k] {
                continue;
            }
            let up = -(l.ux[k] * th.gravity[0] + l.uy[k] * th.gravity[1]);
            s += (up * th.field.c[k]) as f64;
            n += 1;
        }
        let kappa = th.field.diffusivity as f64;
        Some(1.0 + (s / n as f64) * th.height as f64 / (kappa * th.delta_t as f64))
    }

    pub fn describe(&self) -> Vec<String> {
        let l = &self.lbm;
        let mut v = vec![
            format!("scenario   {}", self.name),
            format!("grid       {} x {} ({} cells)", l.nx, l.ny, l.nx * l.ny),
            format!(
                "flow       U = {:.4}, L = {:.1} cells, Re = {:.0}, Mach = {:.3}",
                self.u_ref,
                self.l_ref,
                self.reynolds(),
                self.mach()
            ),
            format!(
                "solver     nu = {:.5}, tau = {:.4}, LES C_s = {}",
                l.viscosity(),
                l.tau,
                if l.smagorinsky > 0.0 { format!("{:.3}", l.smagorinsky) } else { "off".into() }
            ),
        ];
        if l.tau < 0.51 && l.smagorinsky == 0.0 {
            v.push("warning    tau < 0.51 without LES is likely to blow up; add --les 0.15 or lower --re".into());
        }
        // A wall-bound checkerboard mode grows with the regularized collision beside an edge wall
        // sliding at U once τ − ½ falls below about 0.6 U (docs/verification.md §9).
        let e = self.inlets();
        let wall_u = [e.left, e.right, e.top, e.bottom]
            .iter()
            .filter_map(|b| match *b {
                Boundary::MovingWall { ux, uy } => Some((ux * ux + uy * uy).sqrt()),
                _ => None,
            })
            .fold(0.0 as Real, Real::max);
        if l.collision == crate::lbm::Collision::Regularized && wall_u > 0.0 && l.tau - 0.5 < 0.6 * wall_u {
            v.push("warning    the regularized collision is unstable beside a moving wall at this tau; use --collision bgk or trt".into());
        }
        if self.mach() > 0.3 {
            v.push("warning    Mach > 0.3: compressibility errors grow; lower --u".into());
        }
        v.extend(self.notes.iter().cloned());
        v
    }

    pub fn summary(&self) -> Vec<String> {
        let mut v = vec![format!(
            "steps      {} (t = {:.1} L/U)",
            self.lbm.time,
            self.lbm.time as f64 * self.u_ref as f64 / self.l_ref as f64
        )];
        let peak = self.lbm.max_speed() / self.u_ref;
        v.push(format!("max |u|    {:.4} ({:.2} U)", self.lbm.max_speed(), peak));
        if self.lbm.max_speed() > PEAK_SPEED_LIMIT {
            v.push(format!(
                "warning    peak speed {:.3} is above {PEAK_SPEED_LIMIT} in lattice units (Mach {:.2}). \
                 Compressibility errors are large here and the forces are not reliable. Lower --u, and \
                 lower --re with it to keep the same relaxation time.",
                self.lbm.max_speed(),
                self.lbm.max_speed() as f64 * 3f64.sqrt()
            ));
        } else if peak > 3.0 {
            v.push(
                "note       peak speed above 3 U, as near sharp edges and in small vortex cores. \
                 Check that the results do not change with a finer grid (--detail)."
                    .into(),
            );
        }
        if let Some((cd, cl)) = self.mean_coefficients() {
            v.push(format!("forces     C_d = {cd:.3}, C_l = {cl:.3} (mean over 2nd half, per L = {:.0})", self.l_ref));
        }
        if self.mean_coefficients().is_some() || self.probe.is_some() {
            if let Some(st) = self.strouhal() {
                v.push(format!("shedding   St = {st:.4}"));
            }
        }
        if let Some(nu) = self.nusselt() {
            v.push(format!("heat       Nu = {nu:.3}"));
        }
        if let Some(r) = self.report {
            v.extend(r(self));
        }
        v
    }

    pub fn write_history(&self, path: &Path) -> std::io::Result<()> {
        let mut f = std::io::BufWriter::new(std::fs::File::create(path)?);
        writeln!(f, "step,t_conv,fx,fy,cd,cl,probe,wake")?;
        for s in &self.history {
            let (cd, cl) = self.coefficients(s);
            writeln!(
                f,
                "{},{:.4},{:.6e},{:.6e},{:.5},{:.5},{:.6e},{:.6e}",
                s.step,
                s.step as f64 * self.u_ref as f64 / self.l_ref as f64,
                s.fx,
                s.fy,
                cd,
                cl,
                s.probe,
                s.wake
            )?;
        }
        Ok(())
    }
}
