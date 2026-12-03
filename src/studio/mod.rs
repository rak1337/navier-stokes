//! Interactive studio (egui on wgpu): watch a flow develop, steer it, and take the equations
//! apart while it runs.
//!
//! * The GPU solves and paints the flow straight into a texture the window shows, every
//!   display frame. The playback speed is yours: 1× moves the free stream across the view in a
//!   couple of seconds, up to whatever the GPU sustains.
//! * Click a term of the equations over the canvas, or in the Math panel, to paint that term.
//! * Tools: probe a cell (its D2Q9 populations against equilibrium), draw walls, erase walls.
//!   Scroll to zoom, right-drag to pan, F to fit.
//! * Re and the Smagorinsky constant change live; the other settings rebuild the scenario.
//! * Plots: forces, energy and enstrophy, the size of every term, and the lift spectrum. They
//!   are measured on a separate thread (`worker`) from fields the GPU reads back.

mod engine;
mod eqs;
mod guide;
mod terms;
mod worker;

use crate::gpu::paint::Look;
use crate::lattice::{CX, CY, Q, W};
use crate::mathtex::{self, term};
use crate::render::Mode;
use crate::scenarios::{self, Params};
use eframe::egui::{
    self, pos2, vec2, Align2, Color32, CursorIcon, FontFamily, FontId, PointerButton, Rect, RichText, Sense, Stroke,
    StrokeKind,
};
use eframe::egui_wgpu;
use egui_plot::{Legend, Line, Plot, PlotPoints, VLine};
use engine::{Engine, SPEED_MAX, SPEED_MIN};
use eqs::Eqs;
use guide::{Action, Guide, Live, Try};
use std::sync::mpsc::channel;
use std::sync::{Arc, Mutex};
use worker::{Analysis, ProbeData, Shared, View};

// Obsidian & Gold.

const GOLD: Color32 = Color32::from_rgb(217, 164, 65);
const STEEL: Color32 = Color32::from_rgb(150, 164, 188);
const BG: Color32 = Color32::from_rgb(11, 10, 9);
const PANEL: Color32 = Color32::from_rgb(22, 20, 18);
const DIM: Color32 = Color32::from_rgb(133, 124, 108);
const SERIF: &str = "serif";

/// The window and dock icon: docs/logo/logo-256.png, drawn by docs/logo/make_logo.py.
fn app_icon() -> egui::IconData {
    let img = image::load_from_memory(include_bytes!("../../docs/logo/logo-256.png")).expect("bundled icon is a valid PNG").into_rgba8();
    let (width, height) = img.dimensions();
    egui::IconData { rgba: img.into_raw(), width, height }
}

pub fn run(name: &str, p: Params) -> Result<(), String> {
    let sim = scenarios::build(name, &p)?;
    let opts = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            .with_inner_size([1600.0, 1000.0])
            .with_min_inner_size([960.0, 620.0])
            .with_title("nsim studio")
            .with_icon(Arc::new(app_icon())),
        renderer: eframe::Renderer::Wgpu,
        vsync: true,
        wgpu_options: egui_wgpu::WgpuConfiguration {
            present_mode: wgpu::PresentMode::AutoVsync,
            desired_maximum_frame_latency: Some(2),
            wgpu_setup: egui_wgpu::WgpuSetup::CreateNew(egui_wgpu::WgpuSetupCreateNew {
                power_preference: wgpu::PowerPreference::HighPerformance,
                // The solver wants the adapter's full limits (large storage buffers).
                device_descriptor: Arc::new(|a: &wgpu::Adapter| wgpu::DeviceDescriptor {
                    label: Some("navier-stokes"),
                    required_features: wgpu::Features::empty(),
                    required_limits: a.limits(),
                    memory_hints: Default::default(),
                }),
                ..Default::default()
            }),
            ..Default::default()
        },
        ..Default::default()
    };
    let mut sim = Some(sim);
    eframe::run_native(
        "nsim studio",
        opts,
        Box::new(move |cc| {
            let serif = install_fonts(&cc.egui_ctx);
            style(&cc.egui_ctx);
            let rs = cc.wgpu_render_state.clone().ok_or_else(|| "the studio needs the wgpu renderer".to_string())?;
            let (tx, rx) = channel();
            let shared = Arc::new(Mutex::new(Shared::default()));
            worker::spawn(rx, shared.clone(), cc.egui_ctx.clone());
            let engine = Engine::new(rs, sim.take().expect("app created once"), tx);
            Ok(Box::new(Studio::new(engine, shared, p.clone(), serif)))
        }),
    )
    .map_err(|e| e.to_string())
}


/// Add the serif text and math fonts used for the equations, so ∂, ∇ and ν render.
fn install_fonts(ctx: &egui::Context) -> bool {
    let (text, math) = mathtex::font_bytes();
    let mut defs = egui::FontDefinitions::default();
    let mut serif = Vec::new();
    for (key, bytes) in [("serif-text", text), ("serif-math", math)] {
        if let Some(b) = bytes {
            defs.font_data.insert(key.into(), Arc::new(egui::FontData::from_owned(b)));
            serif.push(key.to_string());
        }
    }
    if serif.is_empty() {
        return false;
    }
    for fam in [FontFamily::Proportional, FontFamily::Monospace] {
        let list = defs.families.entry(fam).or_default();
        list.extend(serif.iter().cloned());
    }
    let mut named = serif.clone();
    named.extend(defs.families[&FontFamily::Proportional].iter().cloned());
    defs.families.insert(FontFamily::Name(SERIF.into()), named);
    ctx.set_fonts(defs);
    true
}

fn style(ctx: &egui::Context) {
    let mut v = egui::Visuals::dark();
    v.panel_fill = PANEL;
    v.window_fill = PANEL;
    v.extreme_bg_color = BG;
    v.faint_bg_color = Color32::from_rgb(34, 31, 28);
    v.selection.bg_fill = Color32::from_rgb(112, 82, 32);
    v.selection.stroke = Stroke::new(1.0_f32, GOLD);
    v.hyperlink_color = GOLD;
    ctx.set_visuals(v);
    ctx.style_mut(|s| {
        s.spacing.item_spacing = vec2(8.0, 6.0);
        s.spacing.slider_width = 150.0;
        s.visuals.widgets.noninteractive.bg_stroke = Stroke::new(1.0_f32, Color32::from_rgb(40, 37, 33));
        use egui::TextStyle;
        s.text_styles = [
            (TextStyle::Heading, FontId::proportional(22.0)),
            (TextStyle::Body, FontId::proportional(15.5)),
            (TextStyle::Button, FontId::proportional(15.5)),
            (TextStyle::Small, FontId::proportional(13.0)),
            (TextStyle::Monospace, FontId::monospace(14.0)),
        ]
        .into();
        s.spacing.interact_size.y = 24.0;
        s.spacing.button_padding = vec2(7.0, 3.0);
    });
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Tool {
    Probe,
    Draw,
    Erase,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Side {
    Guide,
    Live,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum PlotTab {
    Forces,
    Energy,
    Terms,
    Spectrum,
}

/// The numbers the panels show, gathered once a frame.
#[derive(Clone, Default)]
struct Stats {
    re: f64,
    ma: f64,
    tau: f64,
    nu: f64,
    cs: f64,
    u_ref: f64,
    l_ref: f64,
    cd: f64,
    cl: f64,
    st: Option<f64>,
    peak: f64,
    nx: usize,
    ny: usize,
    has_forces: bool,
    rms: [f64; terms::COUNT],
}

/// The equations drawn over the canvas: (text, term id or none).
const EQUATION: [(&str, Option<u8>); 12] = [
    ("∂u/∂t", Some(term::DUDT)),
    ("  +  ", None),
    ("u·∇u", Some(term::ADVECTION)),
    ("  +  ", None),
    ("(1/ρ)∇p", Some(term::PRESSURE)),
    ("  =  ", None),
    ("g", Some(term::FORCE)),
    ("  +  ", None),
    ("ν∇·∇u", Some(term::VISCOUS)),
    ("          ", None),
    ("∇·u", Some(term::DIVERGENCE)),
    ("  =  0", None),
];

struct Studio {
    engine: Engine,
    shared: Arc<Mutex<Shared>>,
    serif: bool,
    stats: Stats,
    analysis: Analysis,
    probe: Option<ProbeData>,
    log: Vec<String>,
    // Scenario settings.
    scenario: String,
    re: f64,
    u: f64,
    les: f64,
    /// Grid resolution relative to the scenario default.
    detail: f64,
    /// `detail` of the running flow.
    built_detail: f64,
    /// The scenario's model settings (`scenarios::knobs`), by key.
    model: Vec<(&'static str, f64)>,
    shape: String,
    naca: String,
    /// Settings of the running flow, to tell whether Apply would change anything.
    applied: String,
    base: Params,
    eqs: Eqs,
    guide: Guide,
    side: Side,
    // View.
    view: View,
    look: Look,
    equations: bool,
    zoom: f32,
    centre: (f32, f32),
    tool: Tool,
    brush: f32,
    plot: PlotTab,
    hover_term: Option<u8>,
    warned: bool,
}

impl Studio {
    fn new(engine: Engine, shared: Arc<Mutex<Shared>>, base: Params, serif: bool) -> Self {
        let mut s = Studio {
            shared,
            serif,
            stats: Stats::default(),
            analysis: Analysis { healthy: true, ..Default::default() },
            probe: None,
            log: Vec::new(),
            scenario: engine.name.clone(),
            re: 0.0,
            u: 0.05,
            les: 0.0,
            detail: base.detail.unwrap_or(1.0),
            built_detail: base.detail.unwrap_or(1.0),
            model: Vec::new(),
            shape: base.shape.clone().unwrap_or_else(|| "circle".into()),
            naca: base.naca.clone().unwrap_or_else(|| "2412".into()),
            applied: String::new(),
            base,
            eqs: Eqs::new(),
            guide: Guide::new(),
            side: Side::Guide,
            view: View::Mode(Mode::Art),
            look: Look::default(),
            equations: true,
            zoom: 1.0,
            centre: (0.0, 0.0),
            tool: Tool::Probe,
            brush: 3.0,
            plot: PlotTab::Forces,
            hover_term: None,
            warned: false,
            engine,
        };
        s.reset_model();
        // Settings given on the command line.
        let b = s.base.clone();
        for (k, v) in s.model.iter_mut() {
            let given = match *k {
                "size" => b.size,
                "aspect" => b.aspect,
                "aoa" => b.aoa,
                "density" => b.density,
                "seed" => b.seed.map(|v| v as f64),
                "amp" => b.amp,
                "ra" => b.ra,
                "pr" => b.pr,
                _ => None,
            };
            if let Some(g) = given {
                *v = g;
            }
        }
        s.adopt();
        s
    }

    /// The scenario's model settings back to their defaults.
    fn reset_model(&mut self) {
        self.model = scenarios::knobs(&self.scenario).iter().map(|k| (k.key, k.default)).collect();
        self.shape = "circle".into();
        self.naca = "2412".into();
    }

    fn settings_key(&self) -> String {
        format!("{:?}|{}|{}|{:.3}|{:.4}", self.model, self.shape, self.naca, self.detail, self.u)
    }

    /// Take a freshly built scenario's settings as the slider values.
    fn adopt(&mut self) {
        let e = &self.engine;
        self.scenario = e.name.clone();
        self.re = e.re.round();
        self.u = e.flow.u_ref as f64;
        self.les = e.cs;
        self.view = e.default_view;
        self.probe = None;
        self.warned = false;
        self.applied = self.settings_key();
        self.fit();
    }

    fn fit(&mut self) {
        let h = self.engine.home_view();
        self.zoom = 1.0;
        self.centre = (h[0] + 0.5 * h[2], h[1] + 0.5 * h[3]);
    }

    /// The visible grid rectangle (x0, y0, w, h) in cells, kept inside the flow.
    fn view_rect(&mut self) -> [f32; 4] {
        let h = self.engine.home_view();
        let (w, hh) = (h[2] / self.zoom, h[3] / self.zoom);
        let x0 = (self.centre.0 - 0.5 * w).clamp(h[0], h[0] + h[2] - w);
        let y0 = (self.centre.1 - 0.5 * hh).clamp(h[1], h[1] + h[3] - hh);
        self.centre = (x0 + 0.5 * w, y0 + 0.5 * hh);
        [x0, y0, w, hh]
    }

    fn serif(&self, s: &str, size: f32) -> RichText {
        let r = RichText::new(s).size(size);
        if self.serif {
            r.family(FontFamily::Name(SERIF.into()))
        } else {
            r
        }
    }

    fn serif_font(&self, size: f32) -> FontId {
        if self.serif {
            FontId::new(size, FontFamily::Name(SERIF.into()))
        } else {
            FontId::proportional(size)
        }
    }

    fn set_view(&mut self, v: View) {
        self.view = v;
    }

    fn toggle_term(&mut self, id: u8) {
        let v = if self.view == View::Term(id) { self.engine.default_view } else { View::Term(id) };
        self.set_view(v);
    }

    /// Pull the newest numbers from the analysis thread and the engine.
    fn sync(&mut self) {
        {
            let mut s = self.shared.lock().unwrap();
            self.analysis = s.analysis.clone();
            self.probe = s.probe.clone();
            self.log.append(&mut s.log);
        }
        self.log.append(&mut self.engine.log);
        let n = self.log.len();
        if n > 200 {
            self.log.drain(..n - 200);
        }
        let e = &self.engine;
        let f = &e.flow;
        let a = &self.analysis;
        let nu = f.viscosity() as f64;
        self.stats = Stats {
            re: e.re,
            ma: e.ma,
            tau: 3.0 * nu + 0.5,
            nu,
            cs: e.cs,
            u_ref: f.u_ref as f64,
            l_ref: f.l_ref as f64,
            cd: a.cd,
            cl: a.cl,
            st: a.st,
            peak: a.peak,
            nx: f.nx,
            ny: f.ny,
            has_forces: a.has_forces,
            rms: a.rms,
        };
        // A blow-up: stop before the field fills with garbage. (The stale analysis of the
        // previous scenario has a later step than the new flow, so it is ignored.)
        if !a.healthy && !self.warned && a.step > 0 && a.step <= f.time {
            self.warned = true;
            self.engine.playing = false;
            self.log.push("unstable: the flow blew up. Lower Re, raise C_s or the grid, then Reset.".into());
        }
    }

    /// Build the scenario again. `fresh` (a new scenario) takes its default Re, U and C_s;
    /// otherwise the current ones carry over. Model settings and detail always apply.
    fn rebuild(&mut self, fresh: bool) {
        self.rebuild_at(fresh, None);
    }

    fn rebuild_at(&mut self, fresh: bool, re: Option<f64>) {
        let mut p = self.base.clone();
        // The grid follows `detail` from here on; a size given on the command line applied to
        // the first build only.
        p.nx = None;
        p.ny = None;
        p.detail = Some(self.detail);
        if !fresh {
            p.u = Some(self.u);
            p.les = Some(self.les);
            if self.scenario != "rayleigh-benard" {
                p.re = Some(self.re);
            }
        } else {
            p.re = None;
            p.u = None;
            p.les = None;
        }
        if let Some(re) = re {
            p.re = Some(re);
        }
        for &(k, v) in &self.model {
            p.set_knob(k, v);
        }
        if self.scenario == "cylinder" {
            p.shape = Some(self.shape.clone());
        }
        if self.scenario == "airfoil" {
            p.naca = Some(self.naca.clone());
        }
        match scenarios::build(&self.scenario, &p) {
            Ok(sim) => {
                self.engine.reset(sim);
                self.engine.playing = true;
                self.built_detail = self.detail;
                self.adopt();
            }
            Err(e) => self.log.push(format!("error: {e}")),
        }
    }

    /// Carry out what the guide asked for.
    fn act(&mut self, a: Action) {
        match a {
            Action::View(v) => self.set_view(v),
            Action::SetRe(re) => {
                self.re = re.round().clamp(10.0, 50_000.0);
                self.engine.set_re(self.re);
            }
            Action::Probe(x, y) => {
                self.tool = Tool::Probe;
                self.engine.probe(Some((x, y)));
            }
            Action::Try(t) => self.try_out(t),
        }
    }

    fn try_out(&mut self, t: Try) {
        self.scenario = t.scenario.to_string();
        self.reset_model();
        if let Some(s) = t.shape {
            self.shape = s.into();
        }
        for (k, v) in t.knobs {
            if let Some(m) = self.model.iter_mut().find(|m| m.0 == k) {
                m.1 = v;
            }
        }
        self.rebuild_at(true, t.re);
    }

    fn top_bar(&mut self, ui: &mut egui::Ui) {
        ui.horizontal_wrapped(|ui| {
            ui.label(RichText::new("nsim").strong().size(20.0).color(GOLD));
            ui.label(RichText::new("studio").size(20.0).color(DIM));
            ui.separator();
            let playing = self.engine.playing;
            if ui.button(if playing { "⏸ Pause" } else { "▶ Play" }).on_hover_text("Space").clicked() {
                self.engine.playing = !playing;
            }
            if ui.button("Step").on_hover_text("One frame of steps (→)").clicked() {
                self.step_frame();
            }
            if ui.button("+2k").on_hover_text("Run 2000 steps, then pause").clicked() {
                self.engine.step_once(2000);
            }
            if ui.button("⟲ Reset").on_hover_text("Rebuild the scenario with the current settings (R)").clicked() {
                self.rebuild(false);
            }
            ui.separator();
            ui.label("speed").on_hover_text(
                "Playback speed. 1× carries the free stream across the view in about 2.5 s. \
                 [ and ] change it.",
            );
            ui.spacing_mut().slider_width = 170.0;
            ui.add(
                egui::Slider::new(&mut self.engine.speed, SPEED_MIN..=SPEED_MAX)
                    .logarithmic(true)
                    .custom_formatter(|v, _| format!("{v:.2}×"))
                    .custom_parser(|s| s.trim_end_matches('×').trim().parse().ok()),
            );
            if ui.small_button("1×").clicked() {
                self.engine.speed = 1.0;
            }
            if ui.small_button("max").on_hover_text("As fast as the GPU goes").clicked() {
                self.engine.speed = SPEED_MAX;
            }
            let rate = if self.engine.busy() { self.engine.steps_per_sec } else { 0.0 };
            let txt = format!("{} steps/s", kilo(rate));
            let col = if self.engine.gpu_bound && playing { GOLD } else { DIM };
            ui.label(RichText::new(txt).monospace().color(col)).on_hover_text(if self.engine.gpu_bound {
                "The GPU is the limit at this speed."
            } else {
                "Solver steps per second of wall time."
            });
            ui.separator();
            ui.selectable_value(&mut self.tool, Tool::Probe, "🔍 Probe");
            ui.selectable_value(&mut self.tool, Tool::Draw, "✏ Wall");
            ui.selectable_value(&mut self.tool, Tool::Erase, "⌫ Erase");
            if self.tool != Tool::Probe {
                ui.add(egui::Slider::new(&mut self.brush, 1.0..=20.0).text("brush"));
            }
            ui.separator();
            if ui.button("📷").on_hover_text("Snapshot: PNG into out/studio (P)").clicked() {
                self.engine.snapshot();
            }
            let rec = self.engine.recording();
            let label = if rec { RichText::new("⏺ Stop").color(GOLD) } else { RichText::new("⏺ Rec") };
            if ui.button(label).on_hover_text("MP4 of the canvas into out/studio (needs ffmpeg)").clicked() {
                if rec {
                    self.engine.stop_recording();
                } else {
                    self.engine.start_recording();
                }
            }
            ui.separator();
            ui.label(RichText::new("Aa").strong()).on_hover_text("Text and interface size (⌘+ / ⌘−)");
            let mut z = ui.ctx().zoom_factor();
            ui.spacing_mut().slider_width = 90.0;
            if ui
                .add(egui::Slider::new(&mut z, 0.75..=2.0).custom_formatter(|v, _| format!("{:.0}%", v * 100.0)))
                .changed()
            {
                ui.ctx().set_zoom_factor(z);
            }
        });
    }

    fn step_frame(&mut self) {
        let v = self.view_rect();
        let n = (self.engine.nominal_rate(v[2]) / 60.0).round().max(1.0) as u64;
        self.engine.step_once(n);
    }

    fn left_panel(&mut self, ui: &mut egui::Ui) {
        ui.add_space(4.0);
        ui.heading("Scenario");
        let before = self.scenario.clone();
        egui::ComboBox::from_id_salt("scenario").width(200.0).selected_text(&self.scenario).show_ui(ui, |ui| {
            for s in scenarios::LIST.iter().filter(|s| s.name != "custom" || self.base.mask.is_some()) {
                ui.selectable_value(&mut self.scenario, s.name.to_string(), s.name).on_hover_text(s.about);
            }
        });
        if self.scenario != before {
            self.reset_model();
            self.rebuild(true);
        }
        if let Some(info) = scenarios::LIST.iter().find(|s| s.name == self.scenario) {
            ui.label(RichText::new(info.about).color(DIM));
        }
        ui.add_space(6.0);

        ui.add_space(6.0);
        ui.label(RichText::new("Flow").strong().size(17.0));
        if self.scenario != "rayleigh-benard" {
            ui.label("Re, Reynolds number");
            if ui.add(egui::Slider::new(&mut self.re, 10.0..=50_000.0).logarithmic(true)).changed() {
                self.engine.set_re(self.re);
            }
            help(ui, "Inertia over viscosity, U·L/ν. Low: smooth and steady. High: vortices, then turbulence. Changes live, by changing the viscosity.");
        }
        ui.label("C_s, turbulence model");
        if ui.add(egui::Slider::new(&mut self.les, 0.0..=0.3)).changed() {
            self.engine.set_les(self.les);
        }
        help(ui, "Smagorinsky constant: extra viscosity where eddies are smaller than a cell. 0 is off; 0.1–0.17 is usual. Needed above Re of a few thousand. Live.");
        ui.label("U, inflow speed (lattice units)");
        ui.add(egui::Slider::new(&mut self.u, 0.01..=0.1));
        help(ui, &format!("Ma = {:.3}. Lower is more incompressible but needs more steps per second of flow; Re stays the same. On Apply.", self.u * 3f64.sqrt()));

        ui.add_space(6.0);
        ui.label(RichText::new("Resolution").strong().size(17.0));
        ui.label("detail");
        ui.add(
            egui::Slider::new(&mut self.detail, 0.5..=3.0)
                .logarithmic(true)
                .custom_formatter(|v, _| format!("{v:.2}×"))
                .custom_parser(|s| s.trim_end_matches('×').trim().parse().ok()),
        );
        {
            let k = self.detail / self.built_detail.max(1e-6);
            let (nx, ny) = ((self.stats.nx as f64 * k).round(), (self.stats.ny as f64 * k).round());
            let cells = nx * ny;
            let mb = cells * 112.0 / 1e6;
            let rate = if self.engine.mlups > 1.0 { format!(", about {} steps/s", kilo(self.engine.mlups * 1e6 / cells)) } else { String::new() };
            help(
                ui,
                &format!(
                    "Grid {nx:.0} × {ny:.0} = {} cells, {:.0} across the {}, {mb:.0} MB on the GPU{rate}. More detail resolves thinner boundary layers and higher Re; time per step grows with the cell count. On Apply.",
                    kilo(cells),
                    self.stats.l_ref * k,
                    scenarios::LIST.iter().find(|s| s.name == self.scenario).map_or("body", |i| i.reference),
                ),
            );
        }

        let knobs = scenarios::knobs(&self.scenario);
        if !knobs.is_empty() || self.scenario == "cylinder" || self.scenario == "airfoil" {
            ui.add_space(6.0);
            ui.label(RichText::new("Model").strong().size(17.0));
        }
        if self.scenario == "cylinder" {
            ui.label("shape");
            egui::ComboBox::from_id_salt("shape").width(160.0).selected_text(&self.shape).show_ui(ui, |ui| {
                for s in scenarios::SHAPES {
                    ui.selectable_value(&mut self.shape, s.to_string(), *s);
                }
            });
            help(ui, shape_help(&self.shape));
        }
        if self.scenario == "airfoil" {
            ui.label("NACA profile");
            ui.add(egui::TextEdit::singleline(&mut self.naca).desired_width(80.0));
            help(ui, "Four digits: max camber in % of chord, its position in tenths, thickness in %. 0012 is symmetric and 12% thick; 2412 has 2% camber at 40%. Camber gives lift at zero angle.");
        }
        for k in knobs {
            if let Some(m) = self.model.iter_mut().find(|m| m.0 == k.key) {
                ui.label(k.label);
                let mut sl = egui::Slider::new(&mut m.1, k.min..=k.max).logarithmic(k.log);
                if k.integer {
                    sl = sl.integer();
                }
                ui.add(sl);
                help(ui, k.help);
            }
        }
        ui.add_space(4.0);
        let dirty = self.settings_key() != self.applied;
        ui.horizontal(|ui| {
            let b = egui::Button::new(if dirty { RichText::new("⟲ Apply and reset").strong() } else { RichText::new("⟲ Reset") }).fill(if dirty {
                Color32::from_rgb(112, 82, 32)
            } else {
                ui.visuals().widgets.inactive.weak_bg_fill
            });
            if ui.add(b).on_hover_text("Rebuild the flow from rest with these settings (R)").clicked() {
                self.rebuild(false);
            }
            if ui.button("Defaults").on_hover_text("This scenario's default settings").clicked() {
                self.reset_model();
                self.detail = 1.0;
                self.rebuild(true);
            }
        });
        if dirty {
            ui.label(RichText::new("Changed settings apply on reset.").color(GOLD));
        }

        ui.add_space(10.0);
        ui.heading("View");
        let mut v = self.view;
        ui.horizontal_wrapped(|ui| {
            for m in Mode::ALL {
                if m == Mode::Temperature && !self.engine.thermal {
                    continue;
                }
                ui.selectable_value(&mut v, View::Mode(m), m.name());
            }
        });
        if v != self.view {
            self.set_view(v);
        }
        ui.label(RichText::new(view_caption(self.view)).color(DIM));
        ui.add_space(4.0);
        ui.checkbox(&mut self.equations, "equations over the flow");
        ui.checkbox(&mut self.look.particles, "tracer particles");

        egui::CollapsingHeader::new("Look").default_open(true).show(ui, |ui| {
            let l = &mut self.look;
            egui::Grid::new("look").num_columns(2).spacing([8.0, 4.0]).show(ui, |ui| {
                let row = |ui: &mut egui::Ui, name: &str, tip: &str, v: &mut f32, r: std::ops::RangeInclusive<f32>, log: bool| {
                    ui.label(name).on_hover_text(tip);
                    ui.add(egui::Slider::new(v, r).logarithmic(log));
                    ui.end_row();
                };
                row(ui, "exposure", "Overall brightness", &mut l.exposure, 0.25..=4.0, true);
                row(ui, "bloom", "Glow around the bright parts", &mut l.bloom, 0.0..=1.5, false);
                row(ui, "glow", "Vorticity glow under the smoke", &mut l.glow, 0.0..=1.5, false);
                row(ui, "contours", "Vorticity contour lines", &mut l.contours, 0.0..=1.0, false);
                row(ui, "ink", "Dye density", &mut l.ink_gain, 0.2..=4.0, true);
                row(ui, "hue", "Rotate the palette", &mut l.hue, -0.5..=0.5, false);
                row(ui, "ω range", "Vorticity that saturates the colour, against the automatic scale", &mut l.vort_scale, 0.25..=4.0, true);
                if l.particles {
                    row(ui, "trail", "Comet length, in solver steps", &mut l.trail, 20.0..=800.0, true);
                    row(ui, "particles", "Particle brightness", &mut l.particle_gain, 0.02..=1.0, true);
                    row(ui, "width", "Comet width in pixels", &mut l.particle_width, 0.5..=3.0, false);
                    ui.label("colour");
                    ui.horizontal(|ui| {
                        ui.selectable_value(&mut l.particle_colour, 0, "speed");
                        ui.selectable_value(&mut l.particle_colour, 1, "white");
                    });
                    ui.end_row();
                }
                if self.view == View::Mode(Mode::Temperature) {
                    row(ui, "T low", "Temperature at the cold end of the palette", &mut l.t_lo, -0.5..=1.0, false);
                    row(ui, "T high", "Temperature at the hot end of the palette", &mut l.t_hi, 0.0..=1.5, false);
                }
            });
            if ui.small_button("defaults").clicked() {
                let particles = self.look.particles;
                self.look = Look { particles, ..Default::default() };
            }
        });

        ui.add_space(8.0);
        ui.heading("Log");
        egui::ScrollArea::vertical().stick_to_bottom(true).max_height(ui.available_height() - 4.0).show(ui, |ui| {
            for l in &self.log {
                let c = if l.starts_with("error") || l.contains("unstable") || l.contains("failed") { GOLD } else { DIM };
                ui.label(RichText::new(l).monospace().size(13.0).color(c));
            }
        });
    }

    fn canvas(&mut self, ui: &mut egui::Ui, ctx: &egui::Context) {
        let avail = ui.max_rect();
        let home = self.engine.home_view();
        // Fit the flow, keeping its aspect ratio.
        let aspect = home[2] / home[3];
        let mut size = vec2(avail.width(), avail.width() / aspect);
        if size.y > avail.height() {
            size = vec2(avail.height() * aspect, avail.height());
        }
        let rect = Rect::from_center_size(avail.center(), size);
        let resp = ui.allocate_rect(avail, Sense::click_and_drag());

        // Zoom about the cursor, pan with the right (or middle) button.
        if let Some(hp) = resp.hover_pos().filter(|p| rect.contains(*p)) {
            let scroll = ui.input(|i| i.smooth_scroll_delta.y + 120.0 * (i.zoom_delta() - 1.0));
            if scroll != 0.0 {
                let v = self.view_rect();
                let fx = (hp.x - rect.left()) / rect.width();
                let fy = (hp.y - rect.top()) / rect.height();
                let (cx, cy) = (v[0] + fx * v[2], v[1] + fy * v[3]);
                self.zoom = (self.zoom * (scroll * 0.003).exp()).clamp(1.0, 24.0);
                let (w, h) = (home[2] / self.zoom, home[3] / self.zoom);
                self.centre = (cx - fx * w + 0.5 * w, cy - fy * h + 0.5 * h);
            }
        }
        if resp.dragged_by(PointerButton::Secondary) || resp.dragged_by(PointerButton::Middle) {
            let d = resp.drag_delta();
            let v = self.view_rect();
            self.centre.0 -= d.x / rect.width() * v[2];
            self.centre.1 -= d.y / rect.height() * v[3];
            ctx.set_cursor_icon(CursorIcon::Grabbing);
        }
        let view = self.view_rect();

        // Look for this view.
        let (look_id, term) = engine::look_of(self.view);
        self.look.look = look_id;
        if let View::Term(id) = self.view {
            self.look.term_scale = (2.0 * self.analysis.rms[id as usize] as f32).max(1e-5);
        }

        // Step and paint on the GPU, into the texture shown below.
        let ppp = ctx.pixels_per_point();
        let px = [(rect.width() * ppp).round() as u32, (rect.height() * ppp).round() as u32];
        self.engine.frame(px, view, &self.look, term);

        let painter = ui.painter_at(avail);
        painter.rect_filled(avail, 0.0, BG);
        painter.image(self.engine.tex, rect, Rect::from_min_max(pos2(0.0, 0.0), pos2(1.0, 1.0)), Color32::WHITE);

        let to_cell = |p: egui::Pos2| {
            (view[0] + (p.x - rect.left()) / rect.width() * view[2], view[1] + (p.y - rect.top()) / rect.height() * view[3])
        };
        let from_cell = |x: f32, y: f32| {
            pos2(rect.left() + (x - view[0]) / view[2] * rect.width(), rect.top() + (y - view[1]) / view[3] * rect.height())
        };
        let px_per_cell = rect.width() / view[2];

        // The equations, with each term clickable.
        self.hover_term = None;
        let mut over_equation = false;
        if self.equations {
            let font = self.serif_font((rect.width() / 52.0).clamp(15.0, 26.0));
            let hover = resp.hover_pos();
            let galleys: Vec<_> = EQUATION
                .iter()
                .map(|(t, id)| {
                    let selected = id.is_some() && self.view == View::Term(id.unwrap());
                    let col = if selected { GOLD } else { Color32::from_gray(236) };
                    (painter.layout_no_wrap(t.to_string(), font.clone(), col), *id)
                })
                .collect();
            let w: f32 = galleys.iter().map(|g| g.0.size().x).sum();
            let h = galleys.iter().map(|g| g.0.size().y).fold(0.0, f32::max);
            let top = rect.top() + 18.0;
            let mut x = rect.center().x - 0.5 * w;
            let back = Rect::from_min_size(pos2(x, top), vec2(w, h + 18.0)).expand2(vec2(18.0, 8.0));
            painter.rect_filled(back, 10.0, Color32::from_black_alpha(120));
            for (g, id) in galleys {
                let r = Rect::from_min_size(pos2(x, top), g.size());
                if let Some(id) = id {
                    let hot = hover.is_some_and(|p| r.expand(4.0).contains(p));
                    if hot {
                        self.hover_term = Some(id);
                        painter.rect_stroke(r.expand(4.0), 5.0, Stroke::new(1.0_f32, GOLD.gamma_multiply(0.8)), StrokeKind::Outside);
                    }
                    if self.view == View::Term(id) {
                        painter.line_segment([r.left_bottom() + vec2(0.0, 2.0), r.right_bottom() + vec2(0.0, 2.0)], Stroke::new(1.5_f32, GOLD));
                    }
                }
                x += g.size().x;
                painter.galley(r.min, g, Color32::WHITE);
            }
            let e = &self.engine;
            let caption = format!(
                "Re {:.0}    step {}    t = {:.1} L/U    {:.2}×    {:.0} MLUPS    {:.0} fps",
                self.stats.re,
                e.flow.time,
                e.time_conv(),
                e.speed,
                e.mlups,
                e.fps
            );
            painter.text(pos2(rect.center().x, top + h + 4.0), Align2::CENTER_TOP, caption, FontId::monospace(13.0), DIM);
            over_equation = hover.is_some_and(|p| back.contains(p));
        }
        if let Some(id) = self.hover_term {
            ctx.set_cursor_icon(CursorIcon::PointingHand);
            if let Some(t) = terms::INFO.iter().find(|t| t.0 == id) {
                resp.clone().on_hover_text(format!("{}: {}\n\nClick to paint this term over the flow.", t.2, t.3));
            }
            if resp.clicked() {
                self.toggle_term(id);
            }
        } else if let Some(hp) = resp.hover_pos().filter(|p| rect.contains(*p) && !over_equation) {
            if !resp.dragged_by(PointerButton::Secondary) {
                ctx.set_cursor_icon(CursorIcon::Crosshair);
            }
            let (cx, cy) = to_cell(hp);
            if self.tool != Tool::Probe {
                painter.circle_stroke(hp, self.brush * px_per_cell, Stroke::new(1.0_f32, Color32::from_white_alpha(150)));
            }
            painter.text(
                rect.left_bottom() + vec2(10.0, -10.0),
                Align2::LEFT_BOTTOM,
                format!("cell {:.0}, {:.0}{}", cx.floor(), cy.floor(), if self.zoom > 1.01 { format!("   {:.1}× zoom", self.zoom) } else { String::new() }),
                FontId::monospace(13.0),
                DIM,
            );
            let primary = resp.clicked_by(PointerButton::Primary) || resp.dragged_by(PointerButton::Primary);
            if primary {
                let (nx, ny) = self.engine.grid();
                if cx >= 0.0 && cy >= 0.0 && cx < nx as f32 && cy < ny as f32 {
                    match self.tool {
                        Tool::Probe => self.engine.probe(Some((cx as usize, cy as usize))),
                        Tool::Draw | Tool::Erase => self.engine.paint(cx, cy, self.brush, self.tool == Tool::Draw),
                    }
                }
            }
        }

        if let Some((x, y)) = self.engine.probe_at {
            let at = from_cell(x as f32 + 0.5, y as f32 + 0.5);
            if rect.contains(at) {
                let s = Stroke::new(1.5_f32, Color32::WHITE);
                painter.circle_stroke(at, 7.0, s);
                for d in [vec2(1.0, 0.0), vec2(-1.0, 0.0), vec2(0.0, 1.0), vec2(0.0, -1.0)] {
                    painter.line_segment([at + d * 4.0, at + d * 12.0], s);
                }
            }
        }
        if self.engine.recording() {
            painter.circle_filled(rect.right_top() + vec2(-18.0, 18.0), 6.0, GOLD);
        }
    }

    fn keys(&mut self, ctx: &egui::Context) {
        if ctx.wants_keyboard_input() {
            return;
        }
        use egui::Key;
        let pressed = |k| ctx.input(|i| i.key_pressed(k));
        if pressed(Key::Space) {
            self.engine.playing = !self.engine.playing;
        }
        if pressed(Key::ArrowRight) {
            self.step_frame();
        }
        if pressed(Key::R) {
            self.rebuild(false);
        }
        if pressed(Key::P) {
            self.engine.snapshot();
        }
        if pressed(Key::F) {
            self.fit();
        }
        if pressed(Key::E) {
            self.equations = !self.equations;
        }
        if pressed(Key::OpenBracket) {
            self.engine.speed = (self.engine.speed / 1.5).max(SPEED_MIN);
        }
        if pressed(Key::CloseBracket) {
            self.engine.speed = (self.engine.speed * 1.5).min(SPEED_MAX);
        }
        if pressed(Key::Escape) {
            self.engine.probe(None);
        }
    }

    fn math_panel(&mut self, ui: &mut egui::Ui) {
        ui.add_space(4.0);
        ui.heading("The equations, live");
        ui.label(
            RichText::new(
                "The solver only streams and collides particle populations. Here every term of \
                 Navier–Stokes is measured on its field. Click one to paint it over the flow.",
            )
            .small()
            .color(DIM),
        );
        ui.add_space(4.0);
        let rms = self.stats.rms;
        let momentum_max = [term::DUDT, term::ADVECTION, term::PRESSURE, term::VISCOUS, term::FORCE, terms::RESIDUAL]
            .iter()
            .map(|&i| rms[i as usize])
            .fold(1e-12, f64::max);
        let mut clicked = None;
        for &(id, sym, name, about) in terms::INFO.iter() {
            let selected = self.view == View::Term(id);
            let hovered = self.hover_term == Some(id);
            let frame_col = if selected { Color32::from_rgb(52, 40, 20) } else { Color32::TRANSPARENT };
            let resp = egui::Frame::default()
                .fill(frame_col)
                .corner_radius(4.0)
                .inner_margin(egui::Margin::symmetric(6, 3))
                .show(ui, |ui| {
                    ui.horizontal(|ui| {
                        let col = if selected || hovered { GOLD } else { Color32::from_gray(230) };
                        ui.add_sized([100.0, 28.0], egui::Label::new(self.serif(sym, 21.0).color(col)).selectable(false));
                        ui.vertical(|ui| {
                            ui.label(RichText::new(name).size(15.0));
                            let v = rms[id as usize];
                            let frac = if id == term::DIVERGENCE {
                                (v / 0.05).min(1.0)
                            } else {
                                (v / momentum_max).min(1.0)
                            };
                            let (r, p) = ui.allocate_painter(vec2(150.0, 6.0), Sense::hover());
                            let rect = r.rect;
                            p.rect_filled(rect, 3.0, Color32::from_gray(48));
                            let mut fill = rect;
                            fill.set_width(rect.width() * frac as f32);
                            p.rect_filled(fill, 3.0, if selected { GOLD } else { Color32::from_gray(170) });
                        });
                        let unit = if id == term::DIVERGENCE { "U/L" } else { "U²/L" };
                        ui.label(RichText::new(format!("{:.3}\n{unit}", rms[id as usize])).monospace().size(12.5).color(DIM));
                    });
                })
                .response;
            let resp = resp.interact(Sense::click()).on_hover_text(about);
            if resp.clicked() {
                clicked = Some(id);
            }
        }
        if let Some(id) = clicked {
            self.toggle_term(id);
        }
        if let View::Term(id) = self.view {
            if let Some(&(_, sym, _, about)) = terms::INFO.iter().find(|t| t.0 == id) {
                ui.add_space(2.0);
                ui.label(RichText::new(about).small());
                let colour = if id == term::DIVERGENCE {
                    "gold: expanding, steel: compressing".to_string()
                } else {
                    format!("colour is u·({sym}): gold where it pushes along the flow, steel where it brakes it")
                };
                ui.label(RichText::new(colour).small().color(DIM));
            }
        }

        ui.add_space(8.0);
        egui::CollapsingHeader::new("Lattice numbers").default_open(true).show(ui, |ui| {
            let s = &self.stats;
            egui::Grid::new("nums").num_columns(4).spacing([10.0, 3.0]).show(ui, |ui| {
                let cell = |ui: &mut egui::Ui, k: &str, v: String, tip: &str| {
                    ui.label(self.serif(k, 15.0)).on_hover_text(tip);
                    ui.label(RichText::new(v).monospace());
                };
                cell(ui, "Re", format!("{:.0}", s.re), "Reynolds number U·L/ν");
                cell(ui, "Ma", format!("{:.3}", s.ma), "Mach number U/c_s, c_s = 1/√3. Keep below ~0.17.");
                ui.end_row();
                cell(ui, "τ", format!("{:.4}", s.tau), "Relaxation time: ν = (τ − ½)/3");
                cell(ui, "ν", format!("{:.2e}", s.nu), "Kinematic viscosity, lattice units");
                ui.end_row();
                cell(ui, "C_s", format!("{:.2}", s.cs), "Smagorinsky constant");
                cell(ui, "Re_Δ", format!("{:.1}", s.u_ref / s.nu.max(1e-12)), "Cell Reynolds number U·Δx/ν: above ~10 the LES carries the small scales");
                ui.end_row();
                cell(ui, "C_d", if s.has_forces { format!("{:+.3}", s.cd) } else { "–".into() }, "Drag coefficient, this step");
                cell(ui, "C_l", if s.has_forces { format!("{:+.3}", s.cl) } else { "–".into() }, "Lift coefficient, this step");
                ui.end_row();
                cell(ui, "St", s.st.map_or("–".into(), |v| format!("{v:.3}")), "Strouhal number f·L/U of the lift oscillation");
                cell(ui, "|u|max", format!("{:.2} U", s.peak), "Peak speed");
                ui.end_row();
                cell(ui, "grid", format!("{}×{}", s.nx, s.ny), "Cells");
                cell(ui, "L", format!("{:.0}", s.l_ref), "Reference length in cells");
                ui.end_row();
            });
        });

        ui.add_space(6.0);
        egui::CollapsingHeader::new("Probe: the lattice at one cell").default_open(true).show(ui, |ui| {
            match self.probe.clone() {
                None => {
                    ui.label(RichText::new("Pick the probe tool and click the flow.").small().color(DIM));
                }
                Some(p) => self.probe_view(ui, &p),
            }
        });

        ui.add_space(6.0);
        egui::CollapsingHeader::new("How the lattice solves it").default_open(false).show(ui, |ui| {
            for line in [
                "Each cell holds 9 populations f_i: the amount of fluid moving with lattice velocity c_i.",
                "Stream: every f_i hops one cell along c_i. Walls bounce it straight back (no-slip).",
                "Collide: f_i relaxes towards the equilibrium f_i^eq(ρ, u) at rate 1/τ.",
                "ρ = Σ f_i and ρu = Σ f_i c_i. To second order this is exactly Navier–Stokes with ν = (τ − ½)/3 and p = ρ/3.",
                "The LES raises τ locally where the strain is large, standing in for eddies smaller than a cell.",
            ] {
                ui.label(RichText::new(format!("• {line}")).small());
            }
        });
    }

    fn probe_view(&self, ui: &mut egui::Ui, p: &ProbeData) {
        let u = self.stats.u_ref.max(1e-9);
        ui.label(
            RichText::new(format!(
                "cell ({}, {}){}   ρ = {:.4}   u = ({:+.2}, {:+.2}) U   ω = {:+.2} U/L",
                p.x,
                p.y,
                if p.solid { "  wall" } else { "" },
                p.rho,
                p.u[0] / u,
                p.u[1] / u,
                p.vort * self.stats.l_ref / u
            ))
            .monospace()
            .size(13.0),
        );
        let size = 190.0;
        let (resp, painter) = ui.allocate_painter(vec2(ui.available_width(), size), Sense::hover());
        let c = pos2(resp.rect.left() + size * 0.5 + 4.0, resp.rect.center().y);
        let r = size * 0.42;
        painter.circle_stroke(c, r, Stroke::new(1.0_f32, Color32::from_gray(50)));
        // Length r·(0.55 + k·(f/w − 1)): f/w − 1 ≈ 3c·u, so k scales the 3U variation to ±0.35.
        let k = 0.35 / (3.0 * u * 1.5);
        let len = |f: f64, i: usize| (r * (0.55 + k * (f / W[i] as f64 - 1.0)) as f32).clamp(4.0, r * 1.15);
        for i in 1..Q {
            let d = vec2(CX[i] as f32, CY[i] as f32).normalized();
            let le = len(p.feq[i], i);
            let lf = len(p.f[i], i);
            painter.line_segment([c, c + d * le], Stroke::new(5.0_f32, Color32::from_gray(70)));
            let col = if p.f[i] >= p.feq[i] { GOLD } else { STEEL };
            painter.arrow(c, d * lf, Stroke::new(1.8_f32, col));
        }
        painter.circle_filled(c, 3.0 + 4.0 * (p.f[0] / W[0] as f64) as f32, Color32::from_gray(200));
        // Non-equilibrium parts, which carry the viscous stress.
        let x0 = c.x + r + 26.0;
        let top = resp.rect.top() + 8.0;
        painter.text(pos2(x0, top), Align2::LEFT_TOP, "f_i − f_i^eq", FontId::proportional(13.5), DIM);
        let neq: Vec<f64> = (0..Q).map(|i| p.f[i] - p.feq[i]).collect();
        let m = neq.iter().fold(1e-12f64, |a, v| a.max(v.abs()));
        let bw = (resp.rect.right() - x0 - 40.0).max(30.0);
        let names = ["0", "→", "↓", "←", "↑", "↘", "↙", "↖", "↗"];
        for i in 0..Q {
            let y = top + 20.0 + i as f32 * 18.0;
            painter.text(pos2(x0, y), Align2::LEFT_CENTER, names[i], FontId::proportional(13.5), DIM);
            let mid = x0 + 18.0 + bw * 0.5;
            let wv = (neq[i] / m) as f32 * bw * 0.5;
            let rr = Rect::from_min_max(pos2(mid.min(mid + wv), y - 5.0), pos2(mid.max(mid + wv), y + 5.0));
            painter.rect_filled(rr, 2.0, if neq[i] >= 0.0 { GOLD } else { STEEL });
            painter.line_segment([pos2(mid, y - 7.0), pos2(mid, y + 7.0)], Stroke::new(1.0_f32, Color32::from_gray(70)));
        }
        ui.label(
            RichText::new(
                "Arrows: populations f_i (grey bars: equilibrium f_i^eq). Their imbalance is the \
                 stress the collision relaxes away; its rate sets the viscosity.",
            )
            .small()
            .color(DIM),
        );
    }

    fn plots(&mut self, ui: &mut egui::Ui) {
        ui.horizontal(|ui| {
            ui.selectable_value(&mut self.plot, PlotTab::Forces, "Forces");
            ui.selectable_value(&mut self.plot, PlotTab::Energy, "Energy");
            ui.selectable_value(&mut self.plot, PlotTab::Terms, "Term sizes");
            ui.selectable_value(&mut self.plot, PlotTab::Spectrum, "Lift spectrum");
        });
        let s = self.shared.lock().unwrap();
        let ser = &s.series;
        let pts = |y: &[f64]| -> PlotPoints<'static> {
            PlotPoints::new(ser.t.iter().zip(y).map(|(&t, &v)| [t, v]).collect())
        };
        let plot = Plot::new(("plot", self.plot as u8)).legend(Legend::default()).allow_scroll(false).height(ui.available_height());
        match self.plot {
            PlotTab::Forces => {
                let (cd, cl) = (pts(&ser.cd), pts(&ser.cl));
                plot.x_axis_label("t · U/L").show(ui, |p| {
                    p.line(Line::new("C_d", cd).color(GOLD));
                    p.line(Line::new("C_l", cl).color(STEEL));
                });
            }
            PlotTab::Energy => {
                let (e, z) = (pts(&ser.energy), pts(&ser.enstrophy));
                plot.x_axis_label("t · U/L").show(ui, |p| {
                    p.line(Line::new("kinetic energy  ⟨|u|²⟩/U²", e).color(Color32::from_gray(230)));
                    p.line(Line::new("enstrophy  ⟨ω²⟩/2 · (L/U)²", z).color(GOLD));
                });
            }
            PlotTab::Terms => {
                let lines: Vec<_> = terms::INFO
                    .iter()
                    .filter(|t| t.0 != term::DIVERGENCE)
                    .map(|&(id, sym, _, _)| {
                        let y: Vec<f64> = ser.rms[id as usize].iter().map(|v| v.max(1e-9).log10()).collect();
                        (sym, pts(&y), id)
                    })
                    .collect();
                plot.x_axis_label("t · U/L").y_axis_label("log₁₀ RMS / (U²/L)").show(ui, |p| {
                    for (sym, pp, id) in lines {
                        p.line(Line::new(sym, pp).color(term_colour(id)));
                    }
                });
            }
            PlotTab::Spectrum => {
                let sp = PlotPoints::new(ser.spectrum.clone());
                let st = s.analysis.st;
                plot.x_axis_label("Strouhal number f · L/U").show(ui, |p| {
                    p.line(Line::new("|Ĉ_l|", sp).color(GOLD));
                    if let Some(st) = st {
                        p.vline(VLine::new(format!("St = {st:.3}"), st).color(Color32::from_gray(150)));
                    }
                });
            }
        }
    }
}

/// An explanation under a control.
fn help(ui: &mut egui::Ui, s: &str) {
    ui.label(RichText::new(s).size(13.0).color(DIM));
    ui.add_space(4.0);
}

fn shape_help(s: &str) -> &'static str {
    match s {
        "circle" => "Round: the separation point moves with Re. The textbook case; St ≈ 0.2, C_d ≈ 1.2–1.4.",
        "square" => "Separates at the front corners at any Re. Higher drag (C_d ≈ 2 in 2D) and lower St ≈ 0.13.",
        "diamond" => "A square turned 45°: separates at the side corners, a narrower wake than the square.",
        "ellipse" => "Twice as long as it is tall: more streamlined, a thinner wake and less drag than the circle.",
        "plate" => "A flat plate across the stream: the bluffest body, C_d ≈ 2 or more, big slow vortices.",
        "wedge" => "Point first: the flow follows the faces and separates at the back corners.",
        _ => "",
    }
}

fn term_colour(id: u8) -> Color32 {
    match id {
        term::DUDT => Color32::from_rgb(239, 230, 210),
        term::ADVECTION => GOLD,
        term::PRESSURE => STEEL,
        term::VISCOUS => Color32::from_rgb(150, 178, 140),
        term::FORCE => Color32::from_rgb(200, 128, 104),
        _ => Color32::from_gray(200),
    }
}

fn view_caption(v: View) -> &'static str {
    match v {
        View::Mode(Mode::Art) => "Dye lines coloured by speed (steel slow, ivory free stream, gold fast) over vorticity.",
        View::Mode(Mode::Dye) => "Injected dye concentration, coloured by local speed.",
        View::Mode(Mode::Vorticity) => "Vorticity ω = ∂v/∂x − ∂u/∂y: gold and steel spin opposite ways.",
        View::Mode(Mode::Speed) => "Speed |u| relative to the free stream.",
        View::Mode(Mode::Pressure) => "Pressure p = ρ/3 relative to the mean.",
        View::Mode(Mode::Temperature) => "Temperature (thermal scenarios).",
        View::Term(_) => "One term of the equations painted over the flow.",
    }
}

/// 12 345 as "12.3k".
fn kilo(v: f64) -> String {
    if v >= 1e6 {
        format!("{:.2}M", v / 1e6)
    } else if v >= 1e4 {
        format!("{:.0}k", v / 1e3)
    } else if v >= 1e3 {
        format!("{:.1}k", v / 1e3)
    } else {
        format!("{v:.0}")
    }
}

impl eframe::App for Studio {
    fn update(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        self.sync();
        self.keys(ctx);
        egui::TopBottomPanel::top("top").show(ctx, |ui| {
            ui.add_space(4.0);
            self.top_bar(ui);
            ui.add_space(2.0);
        });
        egui::SidePanel::left("left").resizable(true).default_width(280.0).show(ctx, |ui| {
            egui::ScrollArea::vertical().id_salt("left").show(ui, |ui| self.left_panel(ui));
        });
        egui::SidePanel::right("math").resizable(true).default_width(460.0).min_width(320.0).show(ctx, |ui| {
            ui.add_space(4.0);
            ui.horizontal(|ui| {
                for (side, name) in [(Side::Guide, "📖 Guide"), (Side::Live, "📈 Live math")] {
                    let on = self.side == side;
                    let txt = RichText::new(name).size(17.0);
                    if ui.selectable_label(on, if on { txt.strong().color(GOLD) } else { txt }).clicked() {
                        self.side = side;
                    }
                }
            });
            ui.separator();
            match self.side {
                Side::Live => {
                    egui::ScrollArea::vertical().id_salt("live").show(ui, |ui| self.math_panel(ui));
                }
                Side::Guide => {
                    let info = scenarios::LIST.iter().find(|s| s.name == self.scenario);
                    let st = &self.stats;
                    let live = Live {
                        scenario: &self.scenario,
                        reference: info.map_or("body", |i| i.reference),
                        re: st.re,
                        ma: st.ma,
                        tau: st.tau,
                        nu: st.nu,
                        cs: st.cs,
                        u_ref: st.u_ref,
                        l_ref: st.l_ref,
                        cd: st.cd,
                        cl: st.cl,
                        st: st.st,
                        has_forces: st.has_forces,
                        nx: st.nx,
                        ny: st.ny,
                        probe: self.probe.as_ref(),
                        view: self.view,
                        thermal: self.engine.thermal,
                    };
                    let chapter = self.guide.chapter;
                    let actions = egui::ScrollArea::vertical()
                        .id_salt(("guide", chapter))
                        .show(ui, |ui| self.guide.show(ui, &mut self.eqs, &live))
                        .inner;
                    for a in actions {
                        self.act(a);
                    }
                }
            }
        });
        egui::TopBottomPanel::bottom("plots").resizable(true).default_height(220.0).show(ctx, |ui| self.plots(ui));
        egui::CentralPanel::default().frame(egui::Frame::default().fill(BG)).show(ctx, |ui| self.canvas(ui, ctx));
        if self.engine.busy() || self.engine.recording() {
            ctx.request_repaint();
        }
    }

    fn on_exit(&mut self) {
        self.engine.stop_recording();
    }
}
