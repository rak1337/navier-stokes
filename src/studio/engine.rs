//! The GPU side of the studio: the [`Flow`] steps and the [`Painter`] draws on the UI thread,
//! straight into a texture egui shows. Nothing is copied to the CPU per frame. The fields and
//! forces come back asynchronously and go to the analysis thread.
//!
//! Pace: a playback speed of 1× moves the free stream across the visible width in about
//! [`CROSSING`] seconds. The GPU's capacity is measured when a scenario starts, and each frame
//! asks for at most [`BUDGET`] of a display refresh, so the frame rate stays steady.

use super::worker::{Job, View};
use crate::gpu::flow::{self, Flow, Kernels, Readout, MAX_SLOTS};
use crate::gpu::paint::{Look, Painter};
use crate::output::VideoOut;
use crate::render::Mode;
use crate::sim::Sim;
use crate::Real;
use eframe::egui;
use eframe::egui_wgpu::RenderState;
use std::collections::VecDeque;
use std::path::PathBuf;
use std::sync::mpsc::Sender;
use std::sync::Arc;
use std::time::Instant;

/// Seconds for the free stream to cross the view at 1×.
pub const CROSSING: f64 = 2.5;
/// Fraction of a frame the solver may use.
const BUDGET: f64 = 0.65;
pub const SPEED_MIN: f32 = 0.05;
pub const SPEED_MAX: f32 = 8.0;

pub struct Engine {
    rs: RenderState,
    kernels: Arc<Kernels>,
    pub flow: Flow,
    painter: Painter,
    pub tex: egui::TextureId,
    pub name: String,
    pub default_view: View,
    pub thermal: bool,
    pub re: f64,
    /// Rayleigh number of a thermal scenario.
    pub ra: Option<f64>,
    pub ma: f64,
    pub cs: f64,
    jobs: Sender<Job>,

    // Pace.
    pub playing: bool,
    pending: u64,
    pub speed: f32,
    /// Measured solver throughput, cell updates per second.
    capacity: f64,
    capacity_bench: f64,
    acc: f64,
    last: Instant,
    dts: VecDeque<f64>,
    dt_avg: f64,
    slow_frames: u32,
    /// Steps per second asked for now, and whether the GPU limits it.
    pub rate: f64,
    pub gpu_bound: bool,
    // Meters.
    meter: (Instant, u64, u32),
    pub steps_per_sec: f64,
    pub fps: f64,
    pub mlups: f64,

    last_fields: Instant,
    last_probe: Instant,
    pub probe_at: Option<(usize, usize)>,
    start: Instant,
    video: Option<(VideoOut, u32, u32, PathBuf)>,
    snapshot: bool,
    pub log: Vec<String>,
}

pub fn default_view(sim: &Sim) -> View {
    match sim.default_mode {
        Mode::Temperature => View::Mode(Mode::Temperature),
        _ => View::Mode(Mode::Art),
    }
}

/// Look id and `Flow::term` for a view.
pub fn look_of(v: View) -> (u32, u32) {
    match v {
        View::Mode(m) => (
            match m {
                Mode::Art => 0,
                Mode::Dye => 1,
                Mode::Vorticity => 2,
                Mode::Speed => 3,
                Mode::Pressure => 4,
                Mode::Temperature => 5,
            },
            flow::term::NONE,
        ),
        View::Term(id) => (6, id as u32),
    }
}

impl Engine {
    pub fn new(rs: RenderState, sim: Sim, jobs: Sender<Job>) -> Engine {
        let kernels = Kernels::new(&rs.device);
        let flow = Flow::new(kernels.clone(), &rs.device, &rs.queue, &sim);
        let painter = Painter::new(&rs.device, &rs.queue, &flow, &sim.parts, 640, 360);
        let tex = rs.renderer.write().register_native_texture(&rs.device, painter.output(), wgpu::FilterMode::Linear);
        let now = Instant::now();
        let mut e = Engine {
            rs,
            kernels,
            flow,
            painter,
            tex,
            name: String::new(),
            default_view: View::Mode(Mode::Art),
            thermal: false,
            re: 0.0,
            ra: None,
            ma: 0.0,
            cs: 0.0,
            jobs,
            playing: true,
            pending: 0,
            speed: 1.0,
            capacity: 1e8,
            capacity_bench: 1e8,
            acc: 0.0,
            last: now,
            dts: VecDeque::new(),
            dt_avg: 1.0 / 60.0,
            slow_frames: 0,
            rate: 0.0,
            gpu_bound: false,
            meter: (now, 0, 0),
            steps_per_sec: 0.0,
            fps: 0.0,
            mlups: 0.0,
            last_fields: now,
            last_probe: now,
            probe_at: None,
            start: now,
            video: None,
            snapshot: false,
            log: Vec::new(),
        };
        e.adopt(sim);
        e
    }

    /// Replace the scenario.
    pub fn reset(&mut self, sim: Sim) {
        self.stop_recording();
        let rs = &self.rs;
        self.flow = Flow::new(self.kernels.clone(), &rs.device, &rs.queue, &sim);
        let (w, h) = self.painter.size();
        self.painter = Painter::new(&rs.device, &rs.queue, &self.flow, &sim.parts, w, h);
        self.rs.renderer.write().update_egui_texture_from_wgpu_texture(
            &self.rs.device,
            self.painter.output(),
            wgpu::FilterMode::Linear,
            self.tex,
        );
        self.adopt(sim);
    }

    fn adopt(&mut self, sim: Sim) {
        self.name = sim.name.clone();
        self.default_view = default_view(&sim);
        self.thermal = sim.thermal.is_some();
        self.re = sim.reynolds();
        self.ra = sim.rayleigh();
        self.ma = sim.mach();
        self.cs = sim.lbm.smagorinsky as f64;
        self.probe_at = None;
        self.pending = 0;
        self.acc = 0.0;
        self.benchmark();
        let _ = self.jobs.send(Job::Reset(Box::new(sim)));
    }

    /// Time a few hundred steps to learn the GPU's throughput on this grid.
    fn benchmark(&mut self) {
        let cells = (self.flow.nx * self.flow.ny) as f64;
        self.flow.advance(1);
        let _ = self.flow.finish();
        let t = Instant::now();
        let mut steps = 0;
        while steps < 600 && (steps < 40 || t.elapsed().as_secs_f64() < 0.03) {
            let n = self.chunk().min(64);
            self.flow.advance(n);
            let _ = self.flow.finish();
            steps += n;
        }
        let c = cells * steps as f64 / t.elapsed().as_secs_f64().max(1e-6);
        self.capacity = c;
        self.capacity_bench = c;
        self.mlups = c / 1e6;
        self.log.push(format!("GPU: {:.0} MLUPS on {} × {}", c / 1e6, self.flow.nx, self.flow.ny));
    }

    /// Steps per `advance`: particles take one midpoint step per call, so keep that under a
    /// few cells of travel.
    fn chunk(&self) -> usize {
        ((3.0 / self.flow.u_ref.max(1e-3)).round() as usize).clamp(8, MAX_SLOTS - 1)
    }

    pub fn grid(&self) -> (usize, usize) {
        (self.flow.nx, self.flow.ny)
    }

    /// The default visible rectangle in cells: x0, y0, width, height.
    pub fn home_view(&self) -> [f32; 4] {
        let (y0, y1) = self.flow.rows;
        [0.0, y0 as f32, self.flow.nx as f32, (y1 - y0) as f32]
    }

    pub fn time_conv(&self) -> f64 {
        self.flow.time as f64 * self.flow.u_ref as f64 / self.flow.l_ref as f64
    }

    pub fn step_once(&mut self, n: u64) {
        self.playing = false;
        self.pending += n;
    }

    pub fn busy(&self) -> bool {
        self.playing || self.pending > 0
    }

    pub fn set_re(&mut self, re: f64) {
        if re > 0.0 {
            let nu = (self.flow.u_ref as f64 * self.flow.l_ref as f64 / re) as Real;
            self.ra = self.ra.map(|ra| ra * self.flow.viscosity() as f64 / nu as f64);
            self.flow.set_viscosity(nu);
            self.re = re;
            let _ = self.jobs.send(Job::Viscosity(nu));
        }
    }

    pub fn set_les(&mut self, cs: f64) {
        let cs = cs.max(0.0);
        self.flow.cs2 = (cs * cs) as Real;
        self.cs = cs;
        let _ = self.jobs.send(Job::Smagorinsky(cs as Real));
    }

    pub fn probe(&mut self, at: Option<(usize, usize)>) {
        self.probe_at = at;
        match at {
            Some((x, y)) => {
                self.flow.request_probe(x, y);
                self.last_probe = Instant::now();
            }
            None => {
                let _ = self.jobs.send(Job::ClearProbe);
            }
        }
    }

    /// Draw or erase a disc of obstacle cells.
    pub fn paint(&mut self, x: f32, y: f32, r: f32, solid: bool) {
        let (nx, ny) = self.grid();
        let ri = r.ceil() as i64;
        let mut cells = Vec::new();
        for dy in -ri..=ri {
            for dx in -ri..=ri {
                let (cx, cy) = (x as i64 + dx, y as i64 + dy);
                if cx < 0 || cy < 0 || cx >= nx as i64 || cy >= ny as i64 || (dx * dx + dy * dy) as f32 > r * r {
                    continue;
                }
                cells.push((cx as usize, cy as usize));
            }
        }
        if self.flow.paint(&cells, solid) {
            let s = self.flow.solid();
            let changed = cells.iter().map(|&(x, y)| (x, y, s[y * nx + x])).collect();
            let _ = self.jobs.send(Job::Solid(changed));
        }
    }

    pub fn snapshot(&mut self) {
        self.snapshot = true;
    }

    pub fn recording(&self) -> bool {
        self.video.is_some()
    }

    pub fn start_recording(&mut self) {
        if self.video.is_some() {
            return;
        }
        if !crate::output::ffmpeg_available() {
            self.log.push("recording needs ffmpeg on PATH".into());
            return;
        }
        let (w, h) = self.painter.size();
        // Even dimensions for the encoder.
        let (w, h) = (w & !1, h & !1);
        self.painter.resize(&self.rs.device, w, h);
        self.retexture();
        let dir = PathBuf::from("out").join("studio");
        let path = dir.join(format!("{}-{:07}.mp4", self.name, self.flow.time));
        match std::fs::create_dir_all(&dir)
            .map_err(|e| e.to_string())
            .and_then(|_| VideoOut::new(&path, w as usize, h as usize, 60).map_err(|e| e.to_string()))
        {
            Ok(v) => {
                self.log.push(format!("recording {}", path.display()));
                self.video = Some((v, w, h, path));
            }
            Err(e) => self.log.push(format!("recording failed: {e}")),
        }
    }

    pub fn stop_recording(&mut self) {
        if let Some((mut v, w, h, path)) = self.video.take() {
            for (cw, ch, px) in self.painter.captured(&self.rs.device, true) {
                if (cw, ch) == (w, h) {
                    let _ = v.push(&rgb(&px));
                }
            }
            match v.finish() {
                Ok(()) => self.log.push(format!("saved {}", path.display())),
                Err(e) => self.log.push(format!("recording failed: {e}")),
            }
        }
    }

    fn retexture(&mut self) {
        self.rs.renderer.write().update_egui_texture_from_wgpu_texture(
            &self.rs.device,
            self.painter.output(),
            wgpu::FilterMode::Linear,
            self.tex,
        );
    }

    /// Steps per second at playback speed 1×: the free stream crosses `view_w` cells in
    /// [`CROSSING`] seconds.
    pub fn nominal_rate(&self, view_w: f32) -> f64 {
        view_w as f64 / (self.flow.u_ref as f64 * CROSSING)
    }

    /// One display frame: collect readbacks, step, draw. `size` is the canvas in physical
    /// pixels, `view` the visible grid rectangle.
    pub fn frame(&mut self, size: [u32; 2], view: [f32; 4], look: &Look, term: u32) {
        let now = Instant::now();
        let dt = now.duration_since(self.last).as_secs_f64();
        self.last = now;

        for r in self.flow.poll() {
            match r {
                Readout::Samples(v) => {
                    let _ = self.jobs.send(Job::Samples(v));
                }
                Readout::Fields { step, mac, macp } => {
                    self.painter.observe(&self.flow, &mac);
                    let _ = self.jobs.send(Job::Fields { step, mac, macp });
                }
                Readout::Probe { x, y, f, mac, .. } => {
                    let _ = self.jobs.send(Job::Probe { x, y, f, mac });
                }
            }
        }

        // Refresh period: the shortest recent frame interval (vsync sets it).
        if dt < 0.25 {
            self.dts.push_back(dt);
            if self.dts.len() > 90 {
                self.dts.pop_front();
            }
            self.dt_avg = 0.9 * self.dt_avg + 0.1 * dt;
        }
        let period = self.dts.iter().copied().fold(f64::MAX, f64::min).clamp(1.0 / 250.0, 1.0 / 30.0);

        // Steps for this frame.
        let cells = (self.flow.nx * self.flow.ny) as f64;
        let gpu_max = BUDGET * self.capacity / cells;
        let want = self.speed as f64 * self.nominal_rate(view[2]);
        self.gpu_bound = want > gpu_max;
        self.rate = want.min(gpu_max);
        let mut n = 0usize;
        if self.playing {
            self.acc += self.rate * dt.clamp(0.5 * period, 2.0 * period);
            n = self.acc.floor() as usize;
            self.acc -= n as f64;
            // Frames slower than the refresh while stepping hard: the GPU is behind.
            if self.gpu_bound && dt < 0.25 && self.dt_avg > 1.3 * period {
                self.slow_frames += 1;
                if self.slow_frames > 20 {
                    self.capacity *= 0.85;
                    self.slow_frames = 0;
                }
            } else {
                self.slow_frames = 0;
                self.capacity = (self.capacity * 1.001).min(self.capacity_bench * 1.1);
            }
        } else if self.pending > 0 {
            n = (self.pending as usize).min((gpu_max * period).max(1.0) as usize);
            self.pending -= n as u64;
        }
        n = n.min(4 * (MAX_SLOTS - 1));

        self.flow.term = term;
        if n > 0 {
            let chunk = self.chunk();
            let mut left = n;
            while left > 0 {
                let s = left.min(chunk);
                self.flow.advance(s);
                left -= s;
            }
        } else {
            // Paused: keep the display fields current (the term or the walls may change).
            self.flow.render_fields();
        }

        if now.duration_since(self.last_fields).as_secs_f64() > 0.12 && self.flow.request_fields() {
            self.last_fields = now;
        }
        if let Some((x, y)) = self.probe_at {
            if now.duration_since(self.last_probe).as_secs_f64() > 0.1 {
                self.flow.request_probe(x, y);
                self.last_probe = now;
            }
        }

        // Draw.
        if self.video.is_none() {
            let (w, h) = (size[0].max(16), size[1].max(16));
            if (w, h) != self.painter.size() {
                self.painter.resize(&self.rs.device, w, h);
                self.retexture();
            }
        }
        let time = now.duration_since(self.start).as_secs_f32();
        self.painter.render(&self.rs.device, &self.rs.queue, &mut self.flow, view, look, time);

        if self.video.is_some() || self.snapshot {
            self.painter.capture(&self.rs.device, &self.rs.queue);
        }
        if self.snapshot {
            self.snapshot = false;
            let shots = self.painter.captured(&self.rs.device, true);
            let rec = self.video.as_ref().map(|v| (v.1, v.2));
            let mut saved = false;
            for (w, h, px) in shots {
                if let Some((v, vw, vh, _)) = &mut self.video {
                    if (w, h) == (*vw, *vh) {
                        let _ = v.push(&rgb(&px));
                    }
                }
                if !saved && (rec.is_none() || rec == Some((w, h))) {
                    saved = true;
                    let dir = PathBuf::from("out").join("studio");
                    let path = dir.join(format!("{}-{:07}.png", self.name, self.flow.time));
                    let res = std::fs::create_dir_all(&dir)
                        .map_err(|e| e.to_string())
                        .and_then(|_| crate::output::save_png(&path, w as usize, h as usize, &rgb(&px)).map_err(|e| e.to_string()));
                    self.log.push(match res {
                        Ok(()) => format!("saved {}", path.display()),
                        Err(e) => format!("snapshot failed: {e}"),
                    });
                }
            }
        } else if self.video.is_some() {
            let shots = self.painter.captured(&self.rs.device, false);
            if let Some((v, vw, vh, _)) = &mut self.video {
                for (w, h, px) in shots {
                    if (w, h) == (*vw, *vh) {
                        let _ = v.push(&rgb(&px));
                    }
                }
            }
        }

        // Meters, once a second.
        self.meter.1 += n as u64;
        self.meter.2 += 1;
        let span = now.duration_since(self.meter.0).as_secs_f64();
        if span >= 0.5 {
            self.steps_per_sec = self.meter.1 as f64 / span;
            self.fps = self.meter.2 as f64 / span;
            if self.steps_per_sec > 0.0 {
                self.mlups = self.capacity / 1e6;
            }
            self.meter = (now, 0, 0);
        }
    }
}

fn rgb(rgba: &[u8]) -> Vec<u8> {
    rgba.chunks_exact(4).flat_map(|p| [p[0], p[1], p[2]]).collect()
}
