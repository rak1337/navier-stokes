//! The analysis thread. The GPU solves and draws on the UI thread; this thread receives the
//! fields and force samples it reads back, measures every term of the equations, the forces,
//! the energy and the probe, and publishes them to the panels through `Shared`.
//!
//! It keeps a CPU [`Sim`] only as a container: its populations are never stepped. The GPU's
//! moments are copied into it so the CPU diagnostics (`terms`, `vorticity`, `strouhal`) apply
//! unchanged.

use super::terms::{self, COUNT};
use crate::diagnostics::{kinetic_energy, vorticity};
use crate::lattice::{feq, Q};
use crate::render::Mode;
use crate::sim::{Sample, Sim};
use crate::Real;
use std::sync::mpsc::Receiver;
use std::sync::{Arc, Mutex};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum View {
    Mode(Mode),
    /// A term of the equations (`terms::RESIDUAL` or a `mathtex::term` id).
    Term(u8),
}

pub enum Job {
    /// A new scenario (its moments are overwritten by the next `Fields`).
    Reset(Box<Sim>),
    /// The macroscopic field (ρ, ux, uy, T) after `step` and one step before.
    Fields { step: u64, mac: Vec<[f32; 4]>, macp: Vec<[f32; 4]> },
    Samples(Vec<Sample>),
    /// Cells whose solid flag changed: (x, y, solid).
    Solid(Vec<(usize, usize, bool)>),
    Viscosity(Real),
    Smagorinsky(Real),
    Probe { x: usize, y: usize, f: [f32; Q], mac: [f32; 4] },
    ClearProbe,
}

/// What the analysis measured last.
#[derive(Clone, Default)]
pub struct Analysis {
    pub step: u64,
    pub cd: f64,
    pub cl: f64,
    pub st: Option<f64>,
    pub peak: f64,
    pub rms: [f64; COUNT],
    pub has_forces: bool,
    pub healthy: bool,
}

#[derive(Clone, Default)]
pub struct ProbeData {
    pub x: usize,
    pub y: usize,
    pub solid: bool,
    pub rho: f64,
    pub u: [f64; 2],
    pub vort: f64,
    pub f: [f64; Q],
    pub feq: [f64; Q],
}

#[derive(Default)]
pub struct Series {
    pub t: Vec<f64>,
    pub cd: Vec<f64>,
    pub cl: Vec<f64>,
    pub energy: Vec<f64>,
    pub enstrophy: Vec<f64>,
    pub rms: [Vec<f64>; COUNT],
    /// (St, amplitude) of the lift signal.
    pub spectrum: Vec<[f64; 2]>,
}

impl Series {
    const MAX: usize = 6000;

    fn push(&mut self, t: f64, cd: f64, cl: f64, e: f64, z: f64, rms: &[f64; COUNT]) {
        self.t.push(t);
        self.cd.push(cd);
        self.cl.push(cl);
        self.energy.push(e);
        self.enstrophy.push(z);
        for i in 0..COUNT {
            self.rms[i].push(rms[i]);
        }
        if self.t.len() > Self::MAX {
            // Keep every other point: the plots cover the whole run at half the resolution.
            let half = |v: &mut Vec<f64>| *v = v.iter().step_by(2).copied().collect();
            half(&mut self.t);
            half(&mut self.cd);
            half(&mut self.cl);
            half(&mut self.energy);
            half(&mut self.enstrophy);
            for r in &mut self.rms {
                half(r);
            }
        }
    }
}

#[derive(Default)]
pub struct Shared {
    pub analysis: Analysis,
    pub probe: Option<ProbeData>,
    pub series: Series,
    pub log: Vec<String>,
}

/// Samples kept for the Strouhal number and the lift spectrum.
const HISTORY: usize = 300_000;

struct State {
    sim: Option<Box<Sim>>,
    prev: (Vec<Real>, Vec<Real>),
    w: Vec<Real>,
    analyses: u64,
    st: Option<f64>,
    probe: Option<(usize, usize, [f32; Q], [f32; 4])>,
}

pub fn spawn(rx: Receiver<Job>, shared: Arc<Mutex<Shared>>, ctx: eframe::egui::Context) {
    std::thread::Builder::new()
        .name("nsim-analysis".into())
        .spawn(move || {
            let mut st = State { sim: None, prev: (Vec::new(), Vec::new()), w: Vec::new(), analyses: 0, st: None, probe: None };
            while let Ok(first) = rx.recv() {
                // Take everything queued, keep only the newest field.
                let mut jobs = vec![first];
                jobs.extend(rx.try_iter());
                let last_field = jobs.iter().rposition(|j| matches!(j, Job::Fields { .. }));
                let mut field = None;
                for (i, j) in jobs.into_iter().enumerate() {
                    match j {
                        Job::Fields { .. } if Some(i) != last_field => {}
                        Job::Fields { step, mac, macp } => field = Some((step, mac, macp)),
                        Job::Reset(_) => {
                            field = None;
                            st.handle(j, &shared);
                        }
                        other => st.handle(other, &shared),
                    }
                }
                if let Some((step, mac, macp)) = field {
                    st.analyse(step, &mac, &macp, &shared);
                    ctx.request_repaint();
                }
                if st.probe.is_some() {
                    st.publish_probe(&shared);
                }
            }
        })
        .expect("spawn analysis thread");
}

impl State {
    fn handle(&mut self, j: Job, shared: &Arc<Mutex<Shared>>) {
        match j {
            Job::Reset(sim) => {
                let n = sim.lbm.nx * sim.lbm.ny;
                self.prev = (vec![0.0; n], vec![0.0; n]);
                self.w = vec![0.0; n];
                self.analyses = 0;
                self.st = None;
                self.probe = None;
                let mut s = shared.lock().unwrap();
                s.series = Series::default();
                s.probe = None;
                s.analysis = Analysis { healthy: true, ..Default::default() };
                s.log.extend(sim.describe());
                drop(s);
                self.sim = Some(sim);
            }
            Job::Samples(v) => {
                if let Some(sim) = &mut self.sim {
                    sim.history.extend(v);
                    if sim.history.len() > HISTORY + HISTORY / 4 {
                        let cut = sim.history.len() - HISTORY;
                        sim.history.drain(..cut);
                    }
                }
            }
            Job::Solid(cells) => {
                if let Some(sim) = &mut self.sim {
                    for (x, y, s) in cells {
                        sim.lbm.set_solid(x, y, s);
                    }
                }
            }
            Job::Viscosity(nu) => {
                if let Some(sim) = &mut self.sim {
                    sim.lbm.set_viscosity(nu);
                }
            }
            Job::Smagorinsky(cs) => {
                if let Some(sim) = &mut self.sim {
                    sim.lbm.smagorinsky = cs;
                }
            }
            Job::Probe { x, y, f, mac } => self.probe = Some((x, y, f, mac)),
            Job::ClearProbe => {
                self.probe = None;
                shared.lock().unwrap().probe = None;
            }
            Job::Fields { .. } => {}
        }
    }

    fn analyse(&mut self, step: u64, mac: &[[f32; 4]], macp: &[[f32; 4]], shared: &Arc<Mutex<Shared>>) {
        let Some(sim) = self.sim.as_deref_mut() else { return };
        let l = &mut sim.lbm;
        if mac.len() != l.nx * l.ny {
            return;
        }
        for (k, m) in mac.iter().enumerate() {
            l.rho[k] = m[0];
            l.ux[k] = m[1];
            l.uy[k] = m[2];
        }
        if let Some(th) = &mut sim.thermal {
            for (k, m) in mac.iter().enumerate() {
                th.field.c[k] = m[3];
            }
        }
        for (k, m) in macp.iter().enumerate() {
            self.prev.0[k] = m[1];
            self.prev.1[k] = m[2];
        }
        l.time = step;
        let sim = self.sim.as_deref().unwrap();
        let l = &sim.lbm;
        let healthy = l.is_healthy();
        let tm = terms::measure(l, &self.prev, sim.u_ref, sim.l_ref, None);
        let (u, len) = (sim.u_ref as f64, sim.l_ref as f64);
        self.w = vorticity(l);
        let solid = l.solid();
        let (z, nz) = self
            .w
            .iter()
            .zip(solid)
            .filter(|(_, &s)| !s)
            .fold((0.0f64, 0usize), |a, (w, _)| (a.0 + 0.5 * (*w as f64).powi(2), a.1 + 1));
        let enstrophy = z / nz.max(1) as f64 / (u / len).powi(2);
        let energy = kinetic_energy(l) / (0.5 * u * u);
        let t_conv = step as f64 * u / len;
        let (cd, cl) = sim.history.last().map_or((0.0, 0.0), |s| sim.coefficients(s));
        let has_forces = sim.history.iter().rev().take(50).any(|s| s.fx != 0.0 || s.fy != 0.0);

        self.analyses += 1;
        let recompute = has_forces && self.analyses % 12 == 1;
        let spectrum = if recompute { Some(lift_spectrum(sim)) } else { None };
        if recompute {
            self.st = sim.strouhal();
        }
        if !has_forces {
            self.st = None;
        }
        let peak = l.max_speed() as f64 / u;

        let mut s = shared.lock().unwrap();
        s.analysis = Analysis { step, cd, cl, st: self.st, peak, rms: tm.rms, has_forces, healthy };
        if healthy {
            s.series.push(t_conv, cd, cl, energy, enstrophy, &tm.rms);
        }
        if let Some(sp) = spectrum {
            s.series.spectrum = sp;
        }
    }

    fn publish_probe(&mut self, shared: &Arc<Mutex<Shared>>) {
        let (Some(sim), Some((x, y, f, mac))) = (self.sim.as_deref(), self.probe) else { return };
        let l = &sim.lbm;
        if x >= l.nx || y >= l.ny {
            return;
        }
        let k = l.idx(x, y);
        let (rho, ux, uy) = (mac[0], mac[1], mac[2]);
        let mut p = ProbeData {
            x,
            y,
            solid: l.solid()[k],
            rho: rho as f64,
            u: [ux as f64, uy as f64],
            vort: self.w.get(k).copied().unwrap_or(0.0) as f64,
            ..Default::default()
        };
        for i in 0..Q {
            p.f[i] = f[i] as f64;
            p.feq[i] = feq(i, rho, ux, uy) as f64;
        }
        shared.lock().unwrap().probe = Some(p);
    }
}

/// Amplitude spectrum of the lift coefficient over the last half of the history, against the
/// Strouhal number f·L/U. Hann window, plain DFT on a decimated signal.
fn lift_spectrum(sim: &Sim) -> Vec<[f64; 2]> {
    let h = &sim.history;
    let tail = &h[h.len() / 2..];
    if tail.len() < 256 {
        return Vec::new();
    }
    let dec = (tail.len() / 2048).max(1);
    let sig: Vec<f64> = tail.iter().step_by(dec).map(|s| sim.coefficients(s).1).collect();
    let n = sig.len();
    let mean = sig.iter().sum::<f64>() / n as f64;
    let win: Vec<f64> = sig
        .iter()
        .enumerate()
        .map(|(i, v)| (v - mean) * 0.5 * (1.0 - (2.0 * std::f64::consts::PI * i as f64 / (n - 1) as f64).cos()))
        .collect();
    let (u, len) = (sim.u_ref as f64, sim.l_ref as f64);
    // Frequencies in cycles per step; show St up to 1.5.
    let f_max = (1.5 * u / len).min(0.5 / dec as f64);
    let bins = 300;
    (1..=bins)
        .map(|b| {
            let f = f_max * b as f64 / bins as f64;
            let w = 2.0 * std::f64::consts::PI * f * dec as f64;
            let (mut re, mut im) = (0.0, 0.0);
            for (i, v) in win.iter().enumerate() {
                let a = w * i as f64;
                re += v * a.cos();
                im -= v * a.sin();
            }
            [f * len / u, 4.0 * (re * re + im * im).sqrt() / n as f64]
        })
        .collect()
}
