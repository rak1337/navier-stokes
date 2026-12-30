//! The Guide: what the Navier–Stokes equations say, what each term means, how this program
//! solves them with the lattice Boltzmann method, and what solving them is good for. Numbers
//! in the text come from the running flow where they can.

use super::eqs::Eqs;
use super::worker::{ProbeData, View};
use super::{DIM, GOLD, STEEL};
use crate::lattice::{CX, CY, Q, W};
use crate::mathtex::{frac, i, op, row, sp, sub, subsup, sup, t, term, vecn, Node};
use crate::render::Mode;
use eframe::egui::{self, pos2, vec2, Align2, Color32, FontId, RichText, Sense, Stroke};

/// Something the reader asked the studio to do.
pub enum Action {
    View(View),
    Try(Try),
    SetRe(f64),
    Probe(usize, usize),
}

/// Switch to a scenario with some settings, from a "Try" button.
#[derive(Clone, Default)]
pub struct Try {
    pub scenario: &'static str,
    pub re: Option<f64>,
    pub shape: Option<&'static str>,
    pub knobs: Vec<(&'static str, f64)>,
}

/// The running flow, for numbers in the text.
pub struct Live<'a> {
    pub scenario: &'a str,
    pub reference: &'a str,
    pub re: f64,
    pub ma: f64,
    pub tau: f64,
    pub nu: f64,
    pub cs: f64,
    pub u_ref: f64,
    pub l_ref: f64,
    pub cd: f64,
    pub cl: f64,
    pub st: Option<f64>,
    pub has_forces: bool,
    pub nx: usize,
    pub ny: usize,
    pub probe: Option<&'a ProbeData>,
    pub view: View,
    pub thermal: bool,
    pub ra: Option<f64>,
}

pub const CHAPTERS: [&str; 11] = [
    "Start here",
    "The equations",
    "Each term",
    "Re and friends",
    "Why it is hard",
    "How we solve it",
    "One step, live",
    "Walls and turbulence",
    "What it is for",
    "This scenario",
    "Colours and words",
];

pub struct Guide {
    pub chapter: usize,
    fluid: usize,
    speed: f64,
    size: f64,
}

const EQ: f32 = 23.0;
const WHITE: Color32 = Color32::from_rgb(239, 230, 210);

impl Guide {
    pub fn new() -> Self {
        Guide { chapter: 0, fluid: 0, speed: 10.0, size: 0.1 }
    }

    pub fn show(&mut self, ui: &mut egui::Ui, eqs: &mut Eqs, live: &Live) -> Vec<Action> {
        let mut out = Vec::new();
        ui.horizontal_wrapped(|ui| {
            ui.spacing_mut().item_spacing = vec2(4.0, 4.0);
            for (k, name) in CHAPTERS.iter().enumerate() {
                let txt = RichText::new(format!("{} {name}", k + 1));
                if ui.selectable_label(self.chapter == k, txt).clicked() {
                    self.chapter = k;
                }
            }
        });
        ui.separator();
        ui.label(RichText::new(CHAPTERS[self.chapter]).size(24.0).strong().color(WHITE));
        ui.add_space(4.0);
        match self.chapter {
            0 => start(ui, eqs, live, &mut out),
            1 => equations(ui, eqs),
            2 => each_term(ui, eqs, live, &mut out),
            3 => numbers(ui, eqs, live, &mut out),
            4 => hard(ui, eqs),
            5 => method(ui, eqs),
            6 => one_step(ui, eqs, live, &mut out),
            7 => walls(ui, eqs, live),
            8 => self.purpose(ui, eqs, live, &mut out),
            9 => scenario(ui, live, &mut out),
            _ => colours(ui, live, &mut out),
        }
        ui.add_space(14.0);
        ui.horizontal(|ui| {
            if self.chapter > 0 && ui.button(format!("← {}", CHAPTERS[self.chapter - 1])).clicked() {
                self.chapter -= 1;
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if self.chapter + 1 < CHAPTERS.len() && ui.button(format!("{} →", CHAPTERS[self.chapter + 1])).clicked() {
                    self.chapter += 1;
                }
            });
        });
        ui.add_space(8.0);
        out
    }

    fn purpose(&mut self, ui: &mut egui::Ui, eqs: &mut Eqs, live: &Live, out: &mut Vec<Action>) {
        p(ui, "Solving these equations replaces experiments that are slow, expensive or impossible: a wind tunnel for every wing, a tank for every hull, a full-size town for every new tower. A solver answers the questions engineers and scientists actually ask:");
        bullets(ui, &[
            ("Forces.", "Drag on a car, a cyclist, a truck: fuel and top speed. Lift and downforce on a wing: whether it flies, how fast a car corners."),
            ("Vibration.", "Vortices shed alternately from a chimney, cable or riser push it side to side at f = St·U/D. If that matches the structure's own frequency it resonates. This is why tall chimneys carry helical strakes."),
            ("Comfort and safety in cities.", "Towers push fast wind down into streets. Planners check that pedestrians can still walk, and where pollution collects."),
            ("Heat.", "Convection cools electronics, engines and buildings, and carries heat through the oceans and the air. Rayleigh–Bénard is its laboratory version."),
            ("Weather and climate.", "Forecast models solve the same momentum balance on a rotating planet, plus heat and moisture."),
            ("Mixing.", "Shear layers (Kelvin–Helmholtz) mix the ocean, make clouds billow and decide how fast fuel and air mix in an engine."),
            ("Medicine.", "Blood flow through narrowed or bulging arteries, airflow in lungs, drug delivery."),
        ]);
        h(ui, "Scale it to the real world");
        p(ui, "A flow is fixed by its Reynolds number, not by its size. Pick a fluid, a speed and a size: if the simulation runs at the same Re, its coefficients (C_d, C_l, St) carry over, and these turn them into newtons and hertz.");
        eqs.centred(ui, "force", || row(vec![i("F"), op("="), frac(t("1"), t("2")), i("ρ"), sup(i("U"), t("2")), sub(i("C"), i("d")), i("L"), sp(0.8), i("f"), op("="), frac(row(vec![i("St"), sp(0.1), i("U")]), i("L"))]), EQ, WHITE, "F = ½ρU²C_d L    f = St·U/L");
        ui.add_space(4.0);
        const FLUIDS: [(&str, f64, f64); 3] = [("air", 1.2, 1.5e-5), ("water", 1000.0, 1.0e-6), ("honey", 1420.0, 7e-3)];
        egui::Grid::new("units").num_columns(2).spacing([10.0, 6.0]).show(ui, |ui| {
            ui.label("fluid");
            ui.horizontal(|ui| {
                for (k, f) in FLUIDS.iter().enumerate() {
                    ui.selectable_value(&mut self.fluid, k, f.0);
                }
            });
            ui.end_row();
            ui.label("speed");
            ui.add(egui::Slider::new(&mut self.speed, 0.01..=100.0).logarithmic(true).suffix(" m/s"));
            ui.end_row();
            ui.label(format!("size ({})", live.reference));
            ui.add(egui::Slider::new(&mut self.size, 0.001..=100.0).logarithmic(true).suffix(" m"));
            ui.end_row();
        });
        let (name, rho, nu) = FLUIDS[self.fluid];
        let re = self.speed * self.size / nu;
        let cd = if live.has_forces && live.cd.abs() > 1e-3 { live.cd } else { 1.2 };
        let st = live.st.unwrap_or(0.2);
        let force = 0.5 * rho * self.speed * self.speed * cd * self.size;
        let f = st * self.speed / self.size;
        ui.add_space(4.0);
        card(ui, |ui| {
            mono(ui, &format!("Re (real)        {}", sci(re)));
            mono(ui, &format!("Re (simulation)  {}", sci(live.re)));
            mono(ui, &format!("drag per metre   {} N/m   (C_d = {cd:.2}{})", sci(force), if live.has_forces { ", live" } else { ", typical" }));
            mono(ui, &format!("shedding         {} Hz    (St = {st:.3}{})", sci(f), if live.st.is_some() { ", live" } else { ", typical" }));
        });
        let ratio = re / live.re.max(1.0);
        if (0.8..1.25).contains(&ratio) {
            note(ui, "The simulation matches this flow's Re, so its coefficients apply directly.");
        } else if (10.0..=50_000.0).contains(&re) {
            note(ui, &format!("{name} at this speed and size has Re {}. The simulation runs at {}; match them to make the numbers above valid.", sci(re), sci(live.re)));
            if ui.button(format!("Run the simulation at Re {}", sci(re))).clicked() {
                out.push(Action::SetRe(re));
            }
        } else {
            note(ui, "This Re is beyond what a 2D grid of this size resolves directly. Above about 10⁵ real flows are three-dimensional and turbulent; the LES here gives the trends, not certified numbers.");
        }
        note(ui, "These are 2D results: a 2D wake sheds in perfect lockstep along the span, so it overestimates the force fluctuations of a real 3D body, typically by 20–40% above Re ≈ 200.");
    }
}

// ---------- chapters ----------

fn start(ui: &mut egui::Ui, eqs: &mut Eqs, live: &Live, out: &mut Vec<Action>) {
    p(ui, "This studio solves the equations that govern every everyday fluid: the air around a car, water in a pipe, smoke from a chimney, wind between buildings. They are the Navier–Stokes equations, written in 1822–1845:");
    eqs.centred(ui, "ns", crate::mathtex::navier_stokes, EQ, WHITE, "∂u/∂t + u·∇u + (1/ρ)∇p = g + ν∇²u");
    eqs.centred(ui, "cont", crate::mathtex::continuity, EQ, WHITE, "∇·u = 0");
    p(ui, "The first is Newton's second law, F = ma, written for a small parcel of fluid: its acceleration on the left, the forces per unit mass on the right. The second says the fluid is not squeezed: whatever flows into a small box flows out again.");
    p(ui, "The unknowns are fields, one value at every point: the velocity u(x, t) and the pressure p(x, t). Solving the equations means finding those fields, step by step in time, given the shape of the walls and how fast the fluid comes in.");
    h(ui, "What you are looking at");
    bullets(ui, &[
        ("Centre:", "the flow, computed live on the GPU. Colours show dye, spin or speed (left panel, View)."),
        ("Over the flow:", "the equations. Click a term to paint where it is large."),
        ("Left:", "the scenario and its model settings. Each setting says what it changes."),
        ("Right, Live:", "every term measured on the running flow, the key numbers, and a probe of one cell."),
        ("Bottom:", "forces, energy and spectra over time."),
    ]);
    h(ui, "A ten-minute tour");
    let tour = [
        ("1", "Read 'The equations' and 'Each term' to know what is being solved."),
        ("2", "Click u·∇u over the flow: the nonlinear term lives in the vortices."),
        ("3", "Read 'Re and friends', then change Re on the left and watch the wake change."),
        ("4", "Read 'How we solve it' and 'One step, live' to see the arithmetic."),
        ("5", "'What it is for' turns the numbers into newtons and hertz."),
    ];
    for (n, s) in tour {
        ui.horizontal_wrapped(|ui| {
            ui.label(RichText::new(n).strong().color(GOLD));
            ui.label(s);
        });
    }
    ui.add_space(6.0);
    if live.scenario != "cylinder"
        && ui.button("Start with the classic: flow past a cylinder at Re 150").clicked() {
            out.push(Action::Try(Try { scenario: "cylinder", re: Some(150.0), ..Default::default() }));
        }
    note(ui, "Text too small or too large? Use the Aa slider in the top bar, or ⌘+ / ⌘−.");
}

fn equations(ui: &mut egui::Ui, eqs: &mut Eqs) {
    p(ui, "Take a small parcel of fluid, a cube a fraction of a millimetre across, and follow it as it moves. Newton says its mass times its acceleration equals the forces on it. Divide by its mass and you get the momentum equation:");
    eqs.centred(ui, "ns", crate::mathtex::navier_stokes, EQ, WHITE, "∂u/∂t + u·∇u + (1/ρ)∇p = g + ν∇²u");
    h(ui, "The left side: acceleration");
    p(ui, "The parcel's acceleration has two parts. It speeds up because the flow at a fixed point changes in time (∂u/∂t), and because it moves to a place where the flow is different (u·∇u). Together they are the material derivative:");
    eqs.centred(ui, "material", || row(vec![frac(row(vec![t("D"), u()]), row(vec![t("D"), i("t")])), op("="), d(u(), i("t")), op("+"), u(), op("·"), t("∇"), u()]), EQ, WHITE, "Du/Dt = ∂u/∂t + u·∇u");
    p(ui, "A river flowing steadily through a narrowing has ∂u/∂t = 0 everywhere, yet a leaf on it speeds up in the narrows. That speed-up is u·∇u.");
    h(ui, "The right side: forces per unit mass");
    bullets(ui, &[
        ("−(1/ρ)∇p", "pressure pushes from high to low pressure (written on the left with a plus sign above, which is the same thing)."),
        ("g", "body forces acting on the whole volume: gravity, buoyancy, a driving pressure gradient."),
        ("ν∇²u", "viscous friction between neighbouring layers moving at different speeds. ν is the kinematic viscosity: 1.5·10⁻⁵ m²/s for air, 10⁻⁶ for water."),
    ]);
    h(ui, "The constraint: incompressibility");
    eqs.centred(ui, "cont", crate::mathtex::continuity, EQ, WHITE, "∇·u = 0");
    p(ui, "Mass is conserved. For a liquid, or a gas well below the speed of sound, the density barely changes, so the volume flowing into any small box equals the volume flowing out. There is no separate equation for the pressure: it is whatever it must be to keep ∇·u = 0 everywhere, instantly. That is what makes the equations hard to solve directly.");
    h(ui, "In two dimensions, written out");
    p(ui, "The studio's flows are 2D: velocity u = (u, v) in the plane. Written component by component, that is three equations for three unknowns u, v, p:");
    eqs.centred(ui, "xmom", || row(vec![d(i("u"), i("t")), op("+"), i("u"), d(i("u"), i("x")), op("+"), i("v"), d(i("u"), i("y")), op("="), t("−"), frac(t("1"), i("ρ")), d(i("p"), i("x")), op("+"), i("ν"), row(vec![t("("), d2(i("u"), i("x")), op("+"), d2(i("u"), i("y")), t(")")])]), 20.0, WHITE, "∂u/∂t + u ∂u/∂x + v ∂u/∂y = −(1/ρ)∂p/∂x + ν(∂²u/∂x² + ∂²u/∂y²)");
    eqs.centred(ui, "ymom", || row(vec![d(i("v"), i("t")), op("+"), i("u"), d(i("v"), i("x")), op("+"), i("v"), d(i("v"), i("y")), op("="), t("−"), frac(t("1"), i("ρ")), d(i("p"), i("y")), op("+"), i("ν"), row(vec![t("("), d2(i("v"), i("x")), op("+"), d2(i("v"), i("y")), t(")")])]), 20.0, WHITE, "∂v/∂t + u ∂v/∂x + v ∂v/∂y = −(1/ρ)∂p/∂y + ν(∂²v/∂x² + ∂²v/∂y²)");
    eqs.centred(ui, "cont2", || row(vec![d(i("u"), i("x")), op("+"), d(i("v"), i("y")), op("="), t("0")]), 20.0, WHITE, "∂u/∂x + ∂v/∂y = 0");
    h(ui, "The same physics as spin: vorticity");
    p(ui, "Vorticity ω measures how fast a parcel spins (twice its angular velocity). Taking the curl of the momentum equation removes the pressure entirely:");
    eqs.centred(ui, "omega", || row(vec![i("ω"), op("="), d(i("v"), i("x")), op("−"), d(i("u"), i("y"))]), EQ, WHITE, "ω = ∂v/∂x − ∂u/∂y");
    eqs.centred(ui, "vorteq", || row(vec![d(i("ω"), i("t")), op("+"), u(), op("·"), t("∇"), i("ω"), op("="), i("ν"), sup(t("∇"), t("2")), i("ω")]), EQ, WHITE, "∂ω/∂t + u·∇ω = ν∇²ω");
    p(ui, "In 2D, spin is only carried along by the flow and smeared out by viscosity; it is never created inside the fluid. All of it is born at walls, in the thin boundary layers, and then shed into the wake. That is exactly what the Vorticity view shows: gold and steel sheets peel off the body and roll up.");
}

/// A term card: its tag, name, typeset form, plain form, meaning and an everyday picture.
type TermCard = (u8, &'static str, fn() -> Node, &'static str, &'static str, &'static str);
/// A dimensionless number: name, typeset form, plain form, meaning and live value.
type NumberRow = (&'static str, fn() -> Node, &'static str, &'static str, String);

fn each_term(ui: &mut egui::Ui, eqs: &mut Eqs, live: &Live, out: &mut Vec<Action>) {
    p(ui, "Each term is a different physical effect. The solver never computes them separately, but the studio measures each one on the running field so you can see where it matters. Paint one to colour the flow by it: gold where it pushes the fluid along its motion, steel where it brakes it.");
    let cards: [TermCard; 6] = [
        (term::DUDT, "local acceleration", || d(u(), i("t")), "∂u/∂t", "How fast the velocity at one fixed point changes. Zero in a steady flow.", "Standing on a bridge watching the river: if the current at your spot pulses, that is ∂u/∂t. In a vortex street it flips sign every half period behind the body."),
        (term::ADVECTION, "advection (inertia)", || row(vec![u(), op("·"), t("∇"), u()]), "u·∇u", "The flow carrying its own momentum from one place to another. It is velocity times velocity: the one nonlinear term, and the source of all the complexity.", "A leaf speeding up as the river narrows. It wraps the wake into vortices, steepens gradients, and passes energy from large eddies to small ones (the cascade)."),
        (term::PRESSURE, "pressure gradient", || row(vec![frac(t("1"), i("ρ")), t("∇"), i("p")]), "(1/ρ)∇p", "Fluid is pushed from high pressure to low. Pressure is the enforcer of incompressibility: it rises where flow would pile up and drops where it would empty out.", "Air piles up in front of a car (high pressure, slows it) and is sucked into the low-pressure cores of vortices. Lift on a wing is this term integrated over its surface."),
        (term::VISCOUS, "viscous diffusion", || row(vec![i("ν"), sup(t("∇"), t("2")), u()]), "ν∇²u", "Friction between layers. It smooths velocity differences, the way heat spreads from hot to cold. ∇²u compares a point with the average of its neighbours.", "Honey is all viscosity; air almost none. But at a wall the fluid must stop (no-slip), and in that thin boundary layer viscosity always matters. It is also where the energy of the smallest eddies ends up as heat."),
        (term::FORCE, "body force", || vecn(i("g")), "g", "Forces on the whole volume: gravity, buoyancy, or a constant push that drives a channel flow.", "Warm air rising (Rayleigh–Bénard), or the pressure drop that pushes water through a pipe (Poiseuille). Zero in the open-flow scenarios."),
        (term::DIVERGENCE, "divergence", || row(vec![t("∇"), op("·"), u()]), "∇·u", "Net outflow from a point. Zero for an incompressible fluid. The lattice is very slightly compressible, so it is not exactly zero here: it carries sound waves, and its size measures how close to incompressible the solver is.", "Pumping up a tyre has ∇·u ≠ 0. Water in a pipe has ∇·u = 0."),
    ];
    for (id, name, node, fallback, what, example) in cards {
        card(ui, |ui| {
            ui.horizontal(|ui| {
                eqs.show(ui, &format!("term{id}"), node, 22.0, GOLD, fallback);
                ui.label(RichText::new(name).size(18.0).strong());
            });
            ui.label(what);
            ui.label(RichText::new(example).color(DIM));
            let on = live.view == View::Term(id);
            if ui.selectable_label(on, if on { "● painted on the flow" } else { "Paint it on the flow" }).clicked() {
                out.push(Action::View(if on { View::Mode(Mode::Art) } else { View::Term(id) }));
            }
        });
    }
    h(ui, "The balance");
    p(ui, "At every point the left side equals the right side. The Live tab measures all of them; their sizes tell you what kind of flow you have. Near walls viscosity balances pressure; in the wake advection dominates; in a steady flow ∂u/∂t vanishes. The residual (LHS − RHS) measures how far the lattice is from obeying the equations exactly: it is small, and it is mostly sound waves.");
    let on = live.view == View::Term(crate::studio::terms::RESIDUAL);
    if ui.selectable_label(on, "Paint the residual").clicked() {
        out.push(Action::View(if on { View::Mode(Mode::Art) } else { View::Term(crate::studio::terms::RESIDUAL) }));
    }
}

fn numbers(ui: &mut egui::Ui, eqs: &mut Eqs, live: &Live, out: &mut Vec<Action>) {
    p(ui, "Measure lengths in L (the body size), speeds in U (the free stream) and pressure in ρU². The equation keeps its form and one number is left over:");
    eqs.centred(ui, "nondim", || row(vec![d(u(), i("t")), op("+"), u(), op("·"), t("∇"), u(), op("="), t("−"), t("∇"), i("p"), op("+"), frac(t("1"), i("Re")), sup(t("∇"), t("2")), u()]), EQ, WHITE, "∂u/∂t + u·∇u = −∇p + (1/Re)∇²u");
    eqs.centred(ui, "re", || row(vec![i("Re"), op("="), frac(row(vec![i("U"), i("L")]), i("ν")), op("="), frac(t("inertia"), t("viscosity"))]), EQ, WHITE, "Re = UL/ν");
    p(ui, &format!("This is the most important idea in fluid mechanics. Two flows with the same shape and the same Re are the same flow, at any size and in any fluid. A 1 cm wire in a 1.5 cm/s breeze and a 1 m pillar in a 0.15 mm/s current of air are both at Re 10: identical patterns. The {} here is at Re {:.0}. That is why wind tunnels use scale models, and why the studio can work in lattice units.", live.scenario, live.re));
    h(ui, "What Re does: the cylinder");
    let regimes = [
        ("< 5", "Creeping flow. Viscosity wins; the flow hugs the body front and back.", f64::NAN),
        ("5 – 47", "Two steady vortices sit behind the body; they grow with Re.", 30.0),
        ("47 – 190", "The pair goes unstable and sheds alternately: the von Kármán vortex street. St ≈ 0.12–0.2.", 150.0),
        ("190 – 3·10⁵", "In 3D the wake turns turbulent; the boundary layer still separates laminar. C_d ≈ 1–1.2, St ≈ 0.2.", 3000.0),
        ("≈ 3·10⁵", "Drag crisis: the boundary layer turns turbulent, clings on longer, and C_d drops to ~0.3. Why golf balls have dimples.", f64::NAN),
    ];
    for (k, (range, what, re)) in regimes.into_iter().enumerate() {
        trow(ui, k, 96.0, 74.0,
            |ui| { ui.label(RichText::new(range).monospace().color(GOLD)); },
            |ui| { ui.add(egui::Label::new(what).wrap()); },
            |ui| {
                if re.is_finite() {
                    if ui.small_button(format!("Re {re:.0}")).on_hover_text("Run the cylinder here").clicked() {
                        out.push(Action::Try(Try { scenario: "cylinder", re: Some(re), ..Default::default() }));
                    }
                }
            });
    }
    note(ui, "The studio's flows are 2D, so the 3D turbulence above Re ≈ 190 appears as 2D eddies; the large-scale picture holds, the details do not.");
    h(ui, "The other numbers");
    let rows: [NumberRow; 6] = [
        ("Mach", || row(vec![i("Ma"), op("="), frac(i("U"), sub(i("c"), i("s")))]), "Ma = U/c_s", "Speed over the speed of sound. Incompressible flow needs Ma ≪ 1; the lattice keeps it below 0.17.", format!("{:.3}", live.ma)),
        ("Strouhal", || row(vec![i("St"), op("="), frac(row(vec![i("f"), i("L")]), i("U"))]), "St = fL/U", "Shedding frequency, made dimensionless. About 0.2 for almost any bluff body over a huge range of Re.", live.st.map_or("–".into(), |v| format!("{v:.3}"))),
        ("Drag", || row(vec![sub(i("C"), i("d")), op("="), frac(sub(i("F"), i("d")), row(vec![frac(t("1"), t("2")), i("ρ"), sup(i("U"), t("2")), i("L")]))]), "C_d = F_d / (½ρU²L)", "Force along the stream, divided by the dynamic pressure times the size.", if live.has_forces { format!("{:+.3}", live.cd) } else { "–".into() }),
        ("Lift", || row(vec![sub(i("C"), i("l")), op("="), frac(sub(i("F"), i("l")), row(vec![frac(t("1"), t("2")), i("ρ"), sup(i("U"), t("2")), i("L")]))]), "C_l = F_l / (½ρU²L)", "Force across the stream. Oscillates in a vortex street; steady and positive on a lifting wing.", if live.has_forces { format!("{:+.3}", live.cl) } else { "–".into() }),
        ("Rayleigh", || row(vec![i("Ra"), op("="), frac(row(vec![i("g"), i("β"), t("Δ"), i("T"), sp(0.05), sup(i("H"), t("3"))]), row(vec![i("ν"), i("κ")]))]), "Ra = gβΔT·H³/(νκ)", "Buoyancy against diffusion of heat and momentum. Convection starts at Ra ≈ 1708.", live.ra.map_or("–".into(), sci)),
        ("Prandtl", || row(vec![i("Pr"), op("="), frac(i("ν"), i("κ"))]), "Pr = ν/κ", "How fast momentum spreads compared with heat. Air 0.71, water 7, oils 100+.", "–".into()),
    ];
    for (name, node, fallback, what, val) in rows {
        card(ui, |ui| {
            ui.horizontal(|ui| {
                ui.label(RichText::new(name).strong().size(17.0));
                eqs.show(ui, &format!("num-{name}"), node, 20.0, WHITE, fallback);
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    ui.label(RichText::new(val).monospace().color(GOLD));
                });
            });
            ui.label(RichText::new(what).color(DIM));
        });
    }
}

fn hard(ui: &mut egui::Ui, eqs: &mut Eqs) {
    p(ui, "The equations fit on one line, yet no one can solve them with pen and paper except in a few simple cases (a straight pipe, a spinning cylinder). Three things make them hard.");
    h(ui, "1. They are nonlinear");
    p(ui, "u·∇u is velocity times velocity. Double the speed and this term quadruples, so solutions cannot be added together, and small disturbances can feed on the flow and grow. That is how a smooth wake turns into a vortex street, and a vortex street into turbulence.");
    h(ui, "2. Everything is coupled through pressure");
    p(ui, "Incompressibility means a push anywhere is felt everywhere at once: pressure is set by the whole flow, through a Poisson equation ∇²p = −ρ∇·(u·∇u). Solving it is the expensive part of most classical solvers.");
    h(ui, "3. Turbulence spans a huge range of scales");
    p(ui, "Large eddies, the size of the body, break into smaller ones, which break into smaller ones still, until viscosity turns the motion into heat at the Kolmogorov scale η. The higher Re, the wider the gap:");
    eqs.centred(ui, "kolmo", || row(vec![frac(i("η"), i("L")), t(" ∼ "), sup(i("Re"), t("−3/4")), sp(1.0), i("N"), t(" ∼ "), sup(i("Re"), t("9/4"))]), EQ, WHITE, "η/L ~ Re^(−3/4)     N ~ Re^(9/4)");
    p(ui, "N is the number of grid points a 3D simulation needs to resolve everything. A car at highway speed has Re ≈ 10⁷: about 10¹⁶ points, far beyond any computer. So engineers model the smallest eddies instead of resolving them, which is what the LES here does (see 'Walls and turbulence').");
    h(ui, "And a million-dollar question");
    p(ui, "Nobody has proved that smooth 3D solutions always exist, or that they never develop an infinite velocity in finite time. It is one of the seven Clay Millennium Prize problems. In 2D it is settled: solutions stay smooth, which is part of why 2D flows like these are a good place to learn.");
}

fn method(ui: &mut egui::Ui, eqs: &mut Eqs) {
    p(ui, "Classical solvers discretise the equations directly and solve a pressure equation every step. This program uses the lattice Boltzmann method (LBM) instead: it simulates a simplified gas of particles whose average behaviour is Navier–Stokes. Each step is purely local, so it runs very fast on a GPU.");
    h(ui, "The idea");
    p(ui, "Real fluids are molecules. You do not need to track them all: you need how many are moving in each direction. LBM keeps, in each cell of a square grid, 9 numbers f_i: the amount of fluid moving with velocity c_i, where c_i points to the cell itself or one of its 8 neighbours (the D2Q9 lattice).");
    d2q9(ui);
    h(ui, "One time step: stream, then collide");
    eqs.centred(ui, "lbe", || {
        let f = |a: Node| row(vec![sub(i("f"), i("i")), t("("), a, t(")")]);
        row(vec![
            f(row(vec![vecn(i("x")), op("+"), sub(vecn(i("c")), i("i")), t("Δ"), i("t"), t(", "), i("t"), op("+"), t("Δ"), i("t")])),
            op("="),
            f(row(vec![vecn(i("x")), t(", "), i("t")])),
            op("−"),
            frac(t("1"), i("τ")),
            t("["),
            sub(i("f"), i("i")),
            op("−"),
            subsup(i("f"), i("i"), t("eq")),
            t("]"),
            op("+"),
            sub(i("F"), i("i")),
        ])
    }, 20.0, WHITE, "f_i(x + c_iΔt, t + Δt) = f_i(x, t) − (1/τ)[f_i − f_i^eq] + F_i");
    bullets(ui, &[
        ("Collide (right side):", "in every cell, the populations relax towards an equilibrium f_i^eq by a fraction 1/τ. This is the particles bumping into each other. F_i adds body forces."),
        ("Stream (left side):", "every population moves one cell along its direction c_i. Nothing else: no equations to solve, no pressure iteration."),
    ]);
    h(ui, "The equilibrium");
    p(ui, "f_i^eq is what the populations would settle to if left alone: a discrete version of the Maxwell–Boltzmann distribution of molecular speeds, for the local density and velocity.");
    eqs.centred(ui, "feq", || {
        let cu = || row(vec![sub(vecn(i("c")), i("i")), op("·"), u()]);
        row(vec![
            subsup(i("f"), i("i"), t("eq")),
            op("="),
            sub(i("w"), i("i")),
            i("ρ"),
            t("["),
            t("1"),
            op("+"),
            t("3"),
            cu(),
            op("+"),
            frac(t("9"), t("2")),
            sup(row(vec![t("("), cu(), t(")")]), t("2")),
            op("−"),
            frac(t("3"), t("2")),
            sup(row(vec![t("|"), u(), t("|")]), t("2")),
            t("]"),
        ])
    }, 20.0, WHITE, "f_i^eq = w_i ρ [1 + 3c_i·u + (9/2)(c_i·u)² − (3/2)|u|²]");
    h(ui, "Getting the fluid back");
    p(ui, "The density and velocity are simply the sum and the momentum of the populations:");
    eqs.centred(ui, "moments", || {
        let s = || sub(t("Σ"), i("i"));
        row(vec![i("ρ"), op("="), s(), sub(i("f"), i("i")), sp(1.2), i("ρ"), u(), op("="), s(), sub(i("f"), i("i")), sub(vecn(i("c")), i("i"))])
    }, EQ, WHITE, "ρ = Σ f_i      ρu = Σ f_i c_i");
    h(ui, "Why this is Navier–Stokes");
    p(ui, "Collisions conserve mass and momentum, as in a real gas. A multi-scale expansion (Chapman–Enskog) of the update shows that, for slow flow on a fine grid, ρ and u obey exactly the compressible Navier–Stokes equations with");
    eqs.centred(ui, "ce", || {
        let cs2 = || subsup(i("c"), i("s"), t("2"));
        row(vec![i("ν"), op("="), cs2(), t("("), i("τ"), op("−"), frac(t("1"), t("2")), t(")"), sp(1.0), i("p"), op("="), cs2(), i("ρ"), sp(1.0), cs2(), op("="), frac(t("1"), t("3"))])
    }, EQ, WHITE, "ν = c_s²(τ − ½)    p = c_s²ρ    c_s² = 1/3");
    p(ui, "So the viscosity is set by how slowly the populations relax: τ close to ½ is a nearly inviscid fluid (high Re), large τ is syrup. Pressure is just density: a fluid squeezed by 1% has 1% more pressure. The method is weakly compressible; at Mach below about 0.15 the density varies by under 1% and the flow is incompressible to within the errors of the method.");
    h(ui, "What this program adds");
    bullets(ui, &[
        ("Regularized collision.", "Before relaxing, the non-equilibrium part is rebuilt from the stress alone, dropping ghost modes that make plain BGK unstable at high Re (Latt & Chopard 2006)."),
        ("Guo forcing.", "Adds g with second-order accuracy, for gravity and buoyancy."),
        ("Fused kernel.", "Each GPU thread pulls its 9 populations from the neighbours, collides, and writes once. Memory traffic is the cost, so this is about as fast as LBM gets."),
        ("Smagorinsky LES.", "Raises τ locally where the strain is large, to stand in for eddies smaller than a cell."),
    ]);
    h(ui, "How we know it is right");
    p(ui, "nsim validate compares the solver with exact solutions and published benchmarks:");
    egui::Grid::new("valid").num_columns(3).spacing([12.0, 4.0]).striped(true).show(ui, |ui| {
        for (case, what, err) in [
            ("Poiseuille", "parabolic channel profile, exact", "4.0·10⁻⁴"),
            ("Taylor–Green", "decaying vortex array, exact", "1.3·10⁻³"),
            ("Cavity Re 100", "Ghia et al. 1982 centrelines", "6.0·10⁻³"),
            ("Cavity Re 1000", "Ghia et al. 1982 centrelines", "9.2·10⁻³"),
            ("Cylinder Re 100", "Strouhal 0.175 at this blockage", "St 0.177"),
        ] {
            ui.label(RichText::new(case).strong());
            ui.label(RichText::new(what).color(DIM));
            ui.label(RichText::new(err).monospace().color(STEEL));
            ui.end_row();
        }
    });
    note(ui, "The Poiseuille error is a relative L2 norm, Taylor–Green the relative error in energy, and the cavities the largest velocity difference. Halving the cell size cuts them about fourfold: the method is second-order accurate.");
}

fn one_step(ui: &mut egui::Ui, eqs: &mut Eqs, live: &Live, out: &mut Vec<Action>) {
    p(ui, "Here is the actual arithmetic of one cell of the running flow. The probe reads its 9 populations from the GPU about ten times a second.");
    let Some(pr) = live.probe else {
        note(ui, "No cell is probed yet. Pick the 🔍 Probe tool in the top bar and click the flow, or:");
        if ui.button("Probe a cell in the wake").clicked() {
            let x = ((live.nx as f64) * 0.42) as usize;
            let y = ((live.ny as f64) * 0.55) as usize;
            out.push(Action::Probe(x.min(live.nx.saturating_sub(1)), y.min(live.ny.saturating_sub(1))));
        }
        return;
    };
    if pr.solid {
        note(ui, "This cell is inside a wall: it holds no fluid. Probe a fluid cell.");
        return;
    }
    let u = live.u_ref.max(1e-9);
    let rho: f64 = pr.f.iter().sum();
    let jx: f64 = (0..Q).map(|k| pr.f[k] * CX[k] as f64).sum();
    let jy: f64 = (0..Q).map(|k| pr.f[k] * CY[k] as f64).sum();
    ui.label(RichText::new(format!("cell ({}, {})", pr.x, pr.y)).strong());
    h(ui, "1. Moments: the fluid in this cell");
    mono(ui, &format!("ρ  = Σ f_i       = {rho:.5}"));
    mono(ui, &format!("ρu = Σ f_i c_i   = ({jx:+.5}, {jy:+.5})"));
    mono(ui, &format!("u  = ({:+.5}, {:+.5})  = ({:+.2}, {:+.2}) U", jx / rho, jy / rho, jx / rho / u, jy / rho / u));
    mono(ui, &format!("p  = ρ/3         = {:.5}   (ρ − 1 = {:+.1e})", rho / 3.0, rho - 1.0));
    h(ui, "2. Collide: relax towards equilibrium");
    p(ui, &format!("τ = {:.4} here, so each population moves 1/τ = {:.0}% of the way to its equilibrium (plus the LES and regularisation, which adjust this per cell).", live.tau, 100.0 / live.tau));
    let names = ["0 ·", "1 →", "2 ↓", "3 ←", "4 ↑", "5 ↘", "6 ↙", "7 ↖", "8 ↗"];
    egui::Grid::new("step").num_columns(6).spacing([10.0, 3.0]).striped(true).show(ui, |ui| {
        for hd in ["i", "w_i", "f_i", "f_i^eq", "f_i − f_i^eq", "after"] {
            ui.label(RichText::new(hd).color(DIM));
        }
        ui.end_row();
        for k in 0..Q {
            let neq = pr.f[k] - pr.feq[k];
            let post = pr.f[k] - neq / live.tau;
            ui.label(RichText::new(names[k]).monospace());
            ui.label(RichText::new(weight(k)).monospace().color(DIM));
            ui.label(RichText::new(format!("{:.5}", pr.f[k])).monospace());
            ui.label(RichText::new(format!("{:.5}", pr.feq[k])).monospace());
            ui.label(RichText::new(format!("{neq:+.1e}")).monospace().color(if neq >= 0.0 { GOLD } else { STEEL }));
            ui.label(RichText::new(format!("{post:.5}")).monospace());
            ui.end_row();
        }
    });
    p(ui, "The differences f_i − f_i^eq are tiny, but they are the physics: their pattern is the viscous stress in this cell. The collision shrinks them by the factor (1 − 1/τ), and the rate at which it does so sets the viscosity.");
    h(ui, "3. Stream: move to the neighbours");
    p(ui, "The 'after' values now leave: population 1 goes to the cell on the right, 4 to the cell above, 5 to the lower-right diagonal, and so on, while this cell receives its neighbours' populations in return. Then the next step begins. That is all the solver does, about a billion times a second.");
    eqs.centred(ui, "stream", || row(vec![sub(i("f"), i("i")), t("("), vecn(i("x")), op("+"), sub(vecn(i("c")), i("i")), t(", "), i("t"), op("+"), t("1"), t(")"), op("←"), subsup(i("f"), i("i"), t("after")), t("("), vecn(i("x")), t(", "), i("t"), t(")")]), 20.0, WHITE, "f_i(x + c_i, t + 1) ← f_i^after(x, t)");
}

fn walls(ui: &mut egui::Ui, eqs: &mut Eqs, live: &Live) {
    p(ui, "The equations alone have infinitely many solutions. What singles out one flow is what happens at its edges: the walls, the inlet and the outlet.");
    h(ui, "Solid walls: bounce-back");
    p(ui, "A population that would stream into a wall cell is sent straight back where it came from, reversed. Halfway between the two cells the velocity is then zero: the no-slip condition, the reason a boundary layer forms. It works for any shape, which is why you can draw walls with the ✏ tool.");
    eqs.centred(ui, "bb", || row(vec![sub(i("f"), row(vec![t("−"), i("i")])), t("("), sub(vecn(i("x")), t("fluid")), t(", "), i("t"), op("+"), t("1"), t(")"), op("="), subsup(i("f"), i("i"), t("after")), t("("), sub(vecn(i("x")), t("fluid")), t(", "), i("t"), t(")")]), 20.0, WHITE, "f_−i(x, t+1) = f_i^after(x, t)");
    note(ui, "−i is the direction opposite to i (c₋ᵢ = −cᵢ). Forces on a body come free: they are the momentum the bounced populations carry back (momentum exchange).");
    h(ui, "Inlet, outlet and sides");
    bullets(ui, &[
        ("Inlet.", "The left edge is set to the equilibrium of the free stream: density 1, velocity U."),
        ("Outlet.", "The right edge holds the pressure and lets the velocity leave freely. (A zero-gradient outflow was tried: it gave a cylinder Strouhal number that was too low.)"),
        ("Sides.", "Free-slip: fluid slides along without friction, like a wide channel."),
        ("Sponge.", "A layer before the outlet with raised viscosity, so vortices and sound waves leave without reflecting back."),
        ("Ramp.", "Flows start from rest and the inlet speeds up smoothly over a few hundred steps; an impulsive start would ring with sound waves."),
    ]);
    h(ui, "Turbulence: Smagorinsky LES");
    p(ui, "At high Re the eddies get smaller than a cell. The grid cannot carry them, and without help their energy piles up at the grid scale until the simulation blows up. Large-eddy simulation (LES) resolves the large eddies and models the small ones as an extra 'eddy viscosity' wherever the flow is strongly strained:");
    eqs.centred(ui, "smag", || row(vec![sub(i("ν"), i("t")), op("="), sup(row(vec![t("("), sub(i("C"), i("s")), t("Δ"), t(")")]), t("2")), t("|"), i("S"), t("|"), sp(1.0), sub(i("τ"), t("eff")), op("="), t("3"), t("("), i("ν"), op("+"), sub(i("ν"), i("t")), t(")"), op("+"), frac(t("1"), t("2"))]), EQ, WHITE, "ν_t = (C_sΔ)²|S|     τ_eff = 3(ν + ν_t) + ½");
    p(ui, &format!("|S| is the strain rate, which LBM gets locally from f_i − f_i^eq without any finite differences. C_s (left panel, now {:.2}) is the model constant: 0.1–0.17 is usual; 0 turns the model off.", live.cs));
    h(ui, "Staying stable and accurate");
    {
        let mut n = 0;
        let mut row = |ui: &mut egui::Ui, k: &str, v: String, why: &str| {
            trow(ui, n, 150.0, 0.0,
                |ui| {
                    ui.label(RichText::new(k).strong());
                    ui.label(RichText::new(v).monospace().color(GOLD));
                },
                |ui| { ui.add(egui::Label::new(RichText::new(why).color(DIM)).wrap()); },
                |_| {});
            n += 1;
        };
        row(ui, "τ > ½", format!("{:.4}", live.tau), "Viscosity must be positive. Close to ½ the fluid is nearly inviscid and needs the LES.");
        row(ui, "Ma < 0.17", format!("{:.3}", live.ma), "U·√3. Faster flows are compressible and the method's error grows as Ma².");
        row(ui, "Re_Δ", format!("{:.1}", live.u_ref / live.nu.max(1e-12)), "Cell Reynolds number U·Δx/ν. Above ~10 the grid does not resolve the smallest eddies: raise Detail or use LES.");
        row(ui, "cells/L", format!("{:.0}", live.l_ref), "Cells across the body. Boundary layers are about L/√Re thick and need a few cells.");
    }
}

fn scenario(ui: &mut egui::Ui, live: &Live, out: &mut Vec<Action>) {
    let mut tries: Vec<(String, Try)> = Vec::new();
    let tr = |scenario: &'static str| Try { scenario, ..Default::default() };
    match live.scenario {
        "cylinder" => {
            p(ui, "A body in a uniform stream. The textbook flow: everything in 'Re and friends' can be seen here.");
            watch(ui, &[
                "The two shear layers leaving the top and bottom of the body, and how they roll up alternately.",
                "C_l in the Forces plot: a clean sine at the shedding frequency. C_d oscillates at twice that.",
                "The lift spectrum: one sharp peak at St ≈ 0.17–0.2.",
                "Paint u·∇u: it lives in the vortex cores. Paint ν∇²u: it lives in the boundary layers and shear layers.",
            ]);
            reference(ui, "At Re 100 an unbounded cylinder has St ≈ 0.165 and C_d ≈ 1.35. With the walls of this channel (blockage D/H = 1/8) the reference is St ≈ 0.175, and the solver gives 0.177.");
            for re in [30.0, 100.0, 300.0, 3000.0] {
                tries.push((format!("Re {re:.0}"), Try { re: Some(re), ..tr("cylinder") }));
            }
            for s in ["square", "plate", "ellipse", "wedge"] {
                tries.push((s.into(), Try { shape: Some(s), ..tr("cylinder") }));
            }
        }
        "airfoil" => {
            p(ui, "A wing section (NACA 4-digit) at an angle of attack α. It turns the flow downward; by Newton the air pushes the wing up. Equivalently, pressure is low over the top and high underneath.");
            watch(ui, &[
                "C_l and C_d in the Forces plot. Their ratio L/D is the wing's efficiency.",
                "Pressure view: the suction peak near the leading edge on the upper surface.",
                "At high α the flow can no longer follow the upper surface; it separates and sheds big vortices. That is stall: lift drops and drag jumps.",
            ]);
            reference(ui, "Thin-aerofoil theory: C_l ≈ 2π(α − α₀), α₀ ≈ −2° for a 2412, so C_l ≈ 1.1 at 8°. At the low Re here the boundary layer is laminar and lift is lower and stall earlier than for a full-size wing (Re ~ 10⁶).");
            for a in [0.0, 4.0, 12.0, 20.0] {
                tries.push((format!("α {a:.0}°"), Try { knobs: vec![("aoa", a)], ..tr("airfoil") }));
            }
        }
        "racecar" => {
            p(ui, "An open-wheel car seen from above, at the height of the wheels. Exposed wheels shed strong wakes and are a big share of the drag; bodywork tries to steer air around them.");
            watch(ui, &[
                "The wake behind each wheel and how they merge behind the car.",
                "Dye: where the air from the nose ends up.",
                "Drag in the Forces plot; it scales with U² at fixed C_d.",
            ]);
            reference(ui, "Top-down 2D cuts show the wakes, not the downforce: that needs the side view and 3D.");
            tries.push(("narrow channel".into(), Try { knobs: vec![("size", 0.5)], ..tr("racecar") }));
        }
        "ground-effect" => {
            p(ui, "The same kind of car seen from the side, cut through a sidepod. The body is an upside-down wing, raked nose-down: air squeezed into the narrow gap at its lowest point speeds up and its pressure drops, then the rising underside behind it slows the air again, like a diffuser. The rear wing adds more. The wheels sit outboard of this cut, so they are drawn but the air passes under the body between them.");
            watch(ui, &[
                "Speed view: the fast jet under the body's lowest point, and the wake shed by the rear wing.",
                "Lift in the Forces plot is negative: that is downforce.",
                "Switch the rolling road off: a boundary layer grows along the road and chokes the gap. At a low ride the car loses about a third of its downforce.",
            ]);
            reference(ui, "On a real road the ground moves at the car's speed relative to the car, so it carries no boundary layer. Wind tunnels use a rolling belt for this; without one they misjudge the underbody's downforce. At this Re the boundary layer is far thicker than at full scale, so the effect here is exaggerated.");
            tries.push(("fixed road".into(), Try { knobs: vec![("road", 0.0)], ..tr("ground-effect") }));
            tries.push(("low ride".into(), Try { knobs: vec![("ride", 0.02)], ..tr("ground-effect") }));
            tries.push(("high ride".into(), Try { knobs: vec![("ride", 0.1)], ..tr("ground-effect") }));
        }
        "city" => {
            p(ui, "Wind through blocks of buildings, seen from above at street level. Wind engineers check that new buildings do not make streets unpleasant or dangerous to walk in.");
            watch(ui, &[
                "Speed view: fast jets along streets aligned with the wind (channelling), and calm pockets behind blocks.",
                "Corners: the flow separates and gusts; that is where pedestrians feel it.",
                "Change density and seed in the model settings to try other towns.",
            ]);
            reference(ui, "Comfort criteria (e.g. Lawson) use how often the speed exceeds about 5 m/s; the Speed view in units of U shows where that happens first.");
            tries.push(("sparse".into(), Try { knobs: vec![("density", 0.5)], ..tr("city") }));
            tries.push(("dense".into(), Try { knobs: vec![("density", 1.0)], ..tr("city") }));
        }
        "cavity" => {
            p(ui, "A square box full of fluid whose lid slides to the right. The simplest closed flow, and the standard test of a solver.");
            watch(ui, &[
                "One big central vortex, and small counter-rotating ones in the bottom corners.",
                "As Re rises the main vortex moves towards the centre and the corner vortices grow.",
            ]);
            reference(ui, "Ghia, Ghia & Shin (1982) tabulated the centreline velocities; nsim validate matches them to under 1%.");
            for re in [100.0, 1000.0, 5000.0] {
                tries.push((format!("Re {re:.0}"), Try { re: Some(re), ..tr("cavity") }));
            }
        }
        "poiseuille" => {
            p(ui, "Fluid pushed along a channel by a constant force: the flow in a pipe, in 2D. One of the few exact solutions.");
            watch(ui, &["The velocity profile: a parabola, fastest in the middle, zero at the walls.", "Paint g and ν∇²u: they cancel exactly; nothing else is left."]);
            reference(ui, "u(y) = (g/2ν)·y(H − y). The solver matches it to 3·10⁻⁴.");
        }
        "taylor-green" => {
            p(ui, "A periodic array of counter-rotating vortices decaying under viscosity. An exact solution: the pattern stays, its strength dies away.");
            watch(ui, &["The Energy plot: a straight line on a log scale, decay rate set by ν."]);
            reference(ui, "u = U sin(kx) cos(ky), v = −U cos(kx) sin(ky), with amplitude ∝ exp(−2νk²t) and energy ∝ exp(−4νk²t).");
        }
        "kelvin-helmholtz" => {
            p(ui, "Two streams sliding past each other. The interface is unstable: any ripple grows, rolls up into billows, and the billows merge into bigger ones. Seen in clouds, ocean currents, Jupiter's bands.");
            watch(ui, &["The early growth of the ripple, then roll-up.", "Merging (pairing) of neighbouring billows.", "The Energy plot: enstrophy rises during roll-up, then decays."]);
            reference(ui, "A sharp interface grows at rate kΔU/2. A layer of thickness δ grows fastest at a wavelength of about 14δ (Michalke 1964).");
            tries.push(("thin layer".into(), Try { knobs: vec![("size", 0.006)], ..tr("kelvin-helmholtz") }));
            tries.push(("thick layer".into(), Try { knobs: vec![("size", 0.03)], ..tr("kelvin-helmholtz") }));
        }
        "rayleigh-benard" => {
            p(ui, "A fluid layer heated from below and cooled from above. Warm fluid is lighter and rises, cool fluid sinks, and above a threshold this organises into convection rolls. Heat is carried by the motion, much faster than by conduction.");
            watch(ui, &["Temperature view: rising plumes and falling sheets.", "At higher Ra the rolls break into chaotic plumes."]);
            reference(ui, "Convection starts at Ra ≈ 1708. The Boussinesq approximation adds a buoyancy force g·β(T − T₀) to the momentum equation and an advection–diffusion equation for T, solved here on a second lattice.");
            for ra in [3e3, 1e5, 3e6] {
                tries.push((format!("Ra {}", sci(ra)), Try { knobs: vec![("ra", ra)], ..tr("rayleigh-benard") }));
            }
        }
        _ => {
            p(ui, "A body from your own image (dark pixels are solid), in a stream from left to right.");
            watch(ui, &["Where the flow separates from the body, and the size of the wake."]);
        }
    }
    if !tries.is_empty() {
        h(ui, "Try");
        ui.horizontal_wrapped(|ui| {
            for (label, t) in tries {
                if ui.button(&label).clicked() {
                    out.push(Action::Try(t));
                }
            }
        });
        note(ui, "Each button rebuilds the scenario with that setting; the rest goes back to the defaults.");
    }
}

fn colours(ui: &mut egui::Ui, live: &Live, out: &mut Vec<Action>) {
    h(ui, "Views");
    for m in Mode::ALL {
        if m == Mode::Temperature && !live.thermal {
            continue;
        }
        let (name, what) = match m {
            Mode::Art => ("Art", "Dye released upstream, coloured by speed (steel slow, ivory at the free stream, gold fast), over a glow of vorticity. The prettiest, and good for seeing the large structures."),
            Mode::Dye => ("Dye", "Concentration of a passive dye carried by the flow, exactly as smoke or ink in a wind tunnel. It shows where fluid came from, not what it is doing now."),
            Mode::Vorticity => ("Vorticity", "Local spin ω: gold turns anticlockwise, steel clockwise. Shows boundary layers, shear layers and vortex cores most clearly."),
            Mode::Speed => ("Speed", "|u| relative to the free stream. Dark is still, bright is fast."),
            Mode::Pressure => ("Pressure", "p relative to the mean: high in front of bodies, low in vortex cores and over wings."),
            Mode::Temperature => ("Temperature", "Hot (gold) to cold (slate) in thermal scenarios."),
        };
        ui.horizontal_wrapped(|ui| {
            let on = live.view == View::Mode(m);
            if ui.selectable_label(on, RichText::new(name).strong()).clicked() {
                out.push(Action::View(View::Mode(m)));
            }
            ui.label(what);
        });
        ui.add_space(2.0);
    }
    h(ui, "Glossary");
    for (w, d) in [
        ("boundary layer", "The thin layer next to a wall where the fluid slows to rest. Thickness ~ L/√Re."),
        ("separation", "The boundary layer leaving the surface, usually where pressure rises downstream. Creates the wake."),
        ("wake", "The slow, eddying region behind a body. Most bluff-body drag comes from its low pressure."),
        ("vortex street", "Alternating vortices shed behind a bluff body (von Kármán)."),
        ("bluff body", "A body whose wake is as wide as itself (cylinder, car, building), as opposed to streamlined (wing)."),
        ("Reynolds number", "Inertia over viscosity, U·L/ν. Same Re, same flow."),
        ("lattice units", "The solver's units: cell size 1, time step 1, density 1. Speeds stay below 0.1."),
        ("population f_i", "Amount of fluid in a cell moving with lattice velocity c_i."),
        ("relaxation time τ", "How slowly populations approach equilibrium; sets ν = (τ − ½)/3."),
        ("LES", "Large-eddy simulation: resolve the big eddies, model the small ones."),
        ("enstrophy", "Mean of ω²/2: how much spin the flow holds. Rises when vortices are stretched or sheared, decays by viscosity."),
        ("Strouhal number", "Shedding frequency times L/U."),
        ("MLUPS", "Million lattice-cell updates per second: the solver's speed."),
    ] {
        ui.horizontal_wrapped(|ui| {
            ui.label(RichText::new(w).strong().color(GOLD));
            ui.label(d);
        });
    }
}

// ---------- pieces ----------

fn u() -> Node {
    vecn(i("u"))
}

/// ∂a/∂b
fn d(a: Node, b: Node) -> Node {
    frac(row(vec![t("∂"), a]), row(vec![t("∂"), b]))
}

/// ∂²a/∂b²
fn d2(a: Node, b: Node) -> Node {
    frac(row(vec![sup(t("∂"), t("2")), a]), row(vec![t("∂"), sup(b, t("2"))]))
}

fn h(ui: &mut egui::Ui, s: &str) {
    ui.add_space(10.0);
    ui.label(RichText::new(s).size(19.0).strong().color(WHITE));
    ui.add_space(2.0);
}

fn p(ui: &mut egui::Ui, s: &str) {
    ui.label(s);
    ui.add_space(3.0);
}

fn note(ui: &mut egui::Ui, s: &str) {
    ui.label(RichText::new(s).color(DIM));
}

fn mono(ui: &mut egui::Ui, s: &str) {
    ui.label(RichText::new(s).monospace());
}

fn bullets(ui: &mut egui::Ui, items: &[(&str, &str)]) {
    for (head, body) in items {
        ui.horizontal_wrapped(|ui| {
            ui.label(RichText::new("•").color(GOLD));
            ui.label(RichText::new(*head).strong());
            ui.label(*body);
        });
    }
    ui.add_space(3.0);
}

fn watch(ui: &mut egui::Ui, items: &[&str]) {
    h(ui, "What to watch");
    for s in items {
        ui.horizontal_wrapped(|ui| {
            ui.label(RichText::new("•").color(GOLD));
            ui.label(*s);
        });
    }
}

fn reference(ui: &mut egui::Ui, s: &str) {
    h(ui, "Reference");
    p(ui, s);
}

fn card(ui: &mut egui::Ui, add: impl FnOnce(&mut egui::Ui)) {
    egui::Frame::default()
        .fill(Color32::from_rgb(28, 26, 23))
        .corner_radius(6.0)
        .inner_margin(egui::Margin::symmetric(10, 8))
        .show(ui, |ui| {
            ui.set_width(ui.available_width());
            add(ui)
        });
    ui.add_space(6.0);
}

fn weight(k: usize) -> &'static str {
    match k {
        0 => "4/9",
        1..=4 => "1/9",
        _ => "1/36",
    }
}

/// The D2Q9 velocity set with its weights.
fn d2q9(ui: &mut egui::Ui) {
    let size = 210.0;
    let (resp, painter) = ui.allocate_painter(vec2(ui.available_width(), size), Sense::hover());
    let c = pos2(resp.rect.left() + size * 0.5 + 10.0, resp.rect.center().y);
    let s = size * 0.36;
    for gx in -1..=1 {
        for gy in -1..=1 {
            painter.circle_filled(c + vec2(gx as f32, gy as f32) * s, 3.5, Color32::from_gray(90));
        }
    }
    for k in 1..Q {
        let dir = vec2(CX[k] as f32, CY[k] as f32);
        let col = if k <= 4 { GOLD } else { STEEL };
        painter.arrow(c, dir * s * 0.92, Stroke::new(2.0_f32, col));
        painter.text(c + dir * s * 1.18, Align2::CENTER_CENTER, format!("{k}"), FontId::proportional(14.0), Color32::from_gray(200));
    }
    painter.circle_filled(c, 6.0, Color32::from_gray(220));
    let x = c.x + s * 1.6 + 10.0;
    let lines = [
        (Color32::from_gray(220), "rest, c₀ = (0, 0)", format!("w = 4/9 = {:.3}", W[0])),
        (GOLD, "axes, |c| = 1", format!("w = 1/9 = {:.3}", W[1])),
        (STEEL, "diagonals, |c| = √2", format!("w = 1/36 = {:.4}", W[5])),
    ];
    for (k, (col, a, b)) in lines.iter().enumerate() {
        let y = resp.rect.top() + 40.0 + k as f32 * 46.0;
        painter.circle_filled(pos2(x, y + 8.0), 5.0, *col);
        painter.text(pos2(x + 14.0, y), Align2::LEFT_TOP, *a, FontId::proportional(15.0), Color32::from_gray(230));
        painter.text(pos2(x + 14.0, y + 19.0), Align2::LEFT_TOP, b, FontId::monospace(13.5), DIM);
    }
    note(ui, "The weights w_i make the lattice isotropic: with them, the moments of f_i^eq up to second order are those of a continuous gas, so the fluid has no preferred direction even though the grid does.");
}

fn sci(v: f64) -> String {
    let a = v.abs();
    if a == 0.0 {
        "0".into()
    } else if (0.01..10_000.0).contains(&a) {
        if a >= 100.0 {
            format!("{v:.0}")
        } else if a >= 1.0 {
            format!("{v:.2}")
        } else {
            format!("{v:.3}")
        }
    } else {
        let e = a.log10().floor() as i32;
        format!("{:.2}·10{}", v / 10f64.powi(e), superscript(e))
    }
}

fn superscript(e: i32) -> String {
    e.to_string()
        .chars()
        .map(|c| match c {
            '-' => '⁻',
            '0' => '⁰',
            '1' => '¹',
            '2' => '²',
            '3' => '³',
            '4' => '⁴',
            '5' => '⁵',
            '6' => '⁶',
            '7' => '⁷',
            '8' => '⁸',
            _ => '⁹',
        })
        .collect()
}

/// One table row: a fixed left column, a wrapping middle column that takes the rest of the width,
/// and a fixed right column, on alternating faint backgrounds. egui's `Grid` collapses a column of
/// wrapping labels, so the tables with long text use this instead.
fn trow(ui: &mut egui::Ui, n: usize, lw: f32, rw: f32, left: impl FnOnce(&mut egui::Ui), mid: impl FnOnce(&mut egui::Ui), right: impl FnOnce(&mut egui::Ui)) {
    let gap = 10.0;
    let mw = (ui.available_width() - 8.0 - lw - rw - if rw > 0.0 { 2.0 } else { 1.0 } * gap).max(120.0);
    let fill = if n % 2 == 1 { ui.visuals().faint_bg_color } else { egui::Color32::TRANSPARENT };
    egui::Frame::new().fill(fill).inner_margin(egui::Margin::symmetric(4, 4)).show(ui, |ui| {
        ui.horizontal_top(|ui| {
            ui.spacing_mut().item_spacing.x = gap;
            let col = |ui: &mut egui::Ui, w: f32, f: &mut dyn FnMut(&mut egui::Ui)| {
                ui.allocate_ui_with_layout(egui::vec2(w, 0.0), egui::Layout::top_down(egui::Align::Min), |ui| {
                    ui.set_width(w);
                    f(ui)
                });
            };
            let (mut left, mut mid, mut right) = (Some(left), Some(mid), Some(right));
            col(ui, lw, &mut |ui| left.take().unwrap()(ui));
            col(ui, mw, &mut |ui| mid.take().unwrap()(ui));
            if rw > 0.0 {
                col(ui, rw, &mut |ui| right.take().unwrap()(ui));
            }
        });
    });
}
