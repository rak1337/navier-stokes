//! Ready-made cases. Each builder reads optional overrides from [`Params`] and returns a
//! configured [`Sim`]. `--re` always means the Reynolds number on that scenario's reference
//! length, which `nsim list` names.

use crate::geometry::{city_blocks, mask_from_image, race_car, race_car_side, Lcg, Part, Role, Shape};
use crate::lbm::{Boundary, Collision, Edges, Lbm};
use crate::render::Mode;
use crate::scalar::Scalar;
use crate::sim::{Sim, Thermal};
use crate::validation;
use crate::Real;
use std::f64::consts::PI;
use std::path::PathBuf;

#[derive(Clone, Debug, Default)]
pub struct Params {
    pub nx: Option<usize>,
    pub ny: Option<usize>,
    pub re: Option<f64>,
    pub u: Option<f64>,
    pub les: Option<f64>,
    pub mask: Option<PathBuf>,
    pub naca: Option<String>,
    pub aoa: Option<f64>,
    pub ra: Option<f64>,
    pub pr: Option<f64>,
    /// Resolution multiplier on the scenario's default grid (1 = default). `nx`/`ny` win.
    pub detail: Option<f64>,
    /// Body shape for `cylinder`: circle, square, diamond, ellipse, plate, wedge.
    pub shape: Option<String>,
    /// Body size as a fraction of the domain: cylinder D/H, airfoil chord/H, city building/H,
    /// race car length/width, Kelvin–Helmholtz shear thickness/box.
    pub size: Option<f64>,
    /// Random seed (`city` layout).
    pub seed: Option<u64>,
    /// Fill fraction (`city`: share of plots with a building).
    pub density: Option<f64>,
    /// Initial perturbation amplitude (`kelvin-helmholtz`), fraction of U.
    pub amp: Option<f64>,
    /// Domain width over height (`rayleigh-benard`, `cylinder`).
    pub aspect: Option<f64>,
    /// Road under `ground-effect`: 1 rolls with the air (a moving belt), 0 is fixed to the car.
    pub road: Option<f64>,
    /// Ride height of `ground-effect`: gap from the body's lowest point to the road, over the car length.
    pub ride: Option<f64>,
    /// Wall rule for the scenario's bodies: staircase (the default), bouzidi, cli or cli-damped.
    pub walls: Option<String>,
    /// Collision operator in place of the scenario's own: bgk, rbgk, trt or trt:<Λ>.
    pub collision: Option<String>,
}

/// Shapes the `cylinder` scenario can place in the stream.
pub const SHAPES: &[&str] = &["circle", "square", "diamond", "ellipse", "plate", "wedge"];

/// A grid size scaled by `detail`.
fn sz(p: &Params, n: usize) -> usize {
    ((n as f64 * p.detail.unwrap_or(1.0)).round() as usize).max(16)
}

/// A numeric model setting a scenario reads from [`Params`], for interfaces that offer them.
/// `default` matches what the builder uses when the field is unset.
pub struct Knob {
    pub key: &'static str,
    pub label: &'static str,
    pub default: f64,
    pub min: f64,
    pub max: f64,
    pub log: bool,
    pub integer: bool,
    pub help: &'static str,
}

const fn knob(key: &'static str, label: &'static str, default: f64, min: f64, max: f64, log: bool, help: &'static str) -> Knob {
    Knob { key, label, default, min, max, log, integer: false, help }
}

/// The model settings of each scenario beyond Re, U, C_s and the grid.
pub fn knobs(name: &str) -> &'static [Knob] {
    const CYL: &[Knob] = &[
        knob("size", "size D/H", 1.0 / 8.0, 0.04, 0.3, false, "Body size across the stream over the channel height. Bigger bodies block more of the channel (blockage) and raise the drag and shedding frequency."),
        knob("aspect", "length/height", 4.0, 2.0, 8.0, false, "Domain length over height. A longer domain lets the wake develop further before the outlet."),
    ];
    const AIR: &[Knob] = &[
        knob("aoa", "α (deg)", 8.0, -10.0, 25.0, false, "Angle of attack. Lift grows roughly as 2πα (radians) until the flow separates from the upper surface and the wing stalls, near 12–16°."),
        knob("size", "chord/H", 0.42, 0.15, 0.7, false, "Chord over the domain height. A longer chord resolves the boundary layer with more cells but the walls get closer."),
    ];
    const CAR: &[Knob] = &[knob("size", "length/width", 0.2, 0.08, 0.85, false, "Car length over the channel width. The car is about half as wide as it is long, so the blockage is 0.49 times this. Larger values squeeze the flow between the car and the side walls and raise the drag.")];
    const GROUND: &[Knob] = &[
        Knob { key: "road", label: "rolling road", default: 1.0, min: 0.0, max: 1.0, log: false, integer: true, help: "1: the road moves under the car at the air's speed, as it does on a real road or a wind tunnel's rolling belt. 0: the road is fixed to the car, like a tunnel without a belt; a boundary layer grows along it and chokes the gap under the body." },
        knob("ride", "ride height/L", 0.05, 0.01, 0.15, false, "Gap between the lowest point of the body and the road over the car length. On a real car a lower ride speeds the air up under the body and gains downforce, until friction chokes the gap. At this Re the boundary layers are thick, so the whole range here is on the choked side: raising the car gains downforce."),
    ];
    const CITY: &[Knob] = &[
        knob("size", "building/H", 0.1, 0.04, 0.2, false, "Building size over the domain height. Re is measured on this length."),
        knob("density", "density", 0.88, 0.2, 1.0, false, "Share of plots that hold a building. Dense blocks channel the wind into fast streets; sparse ones let it through."),
        Knob { key: "seed", label: "layout seed", default: 7.0, min: 1.0, max: 999.0, log: false, integer: true, help: "Random seed of the layout. Each number gives a different town." },
    ];
    const KH: &[Knob] = &[
        knob("size", "shear thickness", 1.0 / 80.0, 0.004, 0.06, true, "Shear-layer thickness δ over the box (u = U·tanh(y/δ)). The fastest-growing wave is about 14δ long: thin layers roll up into many small billows, thick ones into a few large ones."),
        knob("amp", "kick", 0.05, 0.0, 0.3, false, "Size of the initial sideways wobble, as a fraction of U. Larger kicks roll up sooner; zero leaves only round-off to grow."),
    ];
    const RB: &[Knob] = &[
        Knob { key: "ra", label: "Ra", default: 1e5, min: 1e3, max: 1e7, log: true, integer: false, help: "Rayleigh number gβΔT·H³/(νκ): buoyancy against diffusion. Below about 1708 nothing moves; above it rolls form, and they turn turbulent near 10⁷." },
        Knob { key: "pr", label: "Pr", default: 0.71, min: 0.1, max: 10.0, log: true, integer: false, help: "Prandtl number ν/κ: how fast momentum diffuses against heat. Air 0.71, water about 7." },
        knob("aspect", "width/height", 4.0, 1.0, 8.0, false, "Width of the layer over its height. Rolls are roughly as wide as the layer is high."),
    ];
    match name {
        "cylinder" => CYL,
        "airfoil" => AIR,
        "racecar" => CAR,
        "ground-effect" => GROUND,
        "city" => CITY,
        "kelvin-helmholtz" => KH,
        "rayleigh-benard" => RB,
        _ => &[],
    }
}

impl Params {
    /// Set the field a [`Knob`] names.
    pub fn set_knob(&mut self, key: &str, v: f64) {
        match key {
            "size" => self.size = Some(v),
            "aspect" => self.aspect = Some(v),
            "aoa" => self.aoa = Some(v),
            "density" => self.density = Some(v),
            "seed" => self.seed = Some(v.round().max(0.0) as u64),
            "amp" => self.amp = Some(v),
            "ra" => self.ra = Some(v),
            "pr" => self.pr = Some(v),
            "road" => self.road = Some(v.round().clamp(0.0, 1.0)),
            "ride" => self.ride = Some(v),
            _ => {}
        }
    }

    /// The field a [`Knob`] names, if it is set.
    pub fn knob(&self, key: &str) -> Option<f64> {
        match key {
            "size" => self.size,
            "aspect" => self.aspect,
            "aoa" => self.aoa,
            "density" => self.density,
            "seed" => self.seed.map(|v| v as f64),
            "amp" => self.amp,
            "ra" => self.ra,
            "pr" => self.pr,
            "road" => self.road,
            "ride" => self.ride,
            _ => None,
        }
    }
}

pub struct Info {
    pub name: &'static str,
    pub kind: &'static str,
    pub about: &'static str,
    pub reference: &'static str,
}

pub const LIST: &[Info] = &[
    Info { name: "racecar", kind: "engineering", about: "Air around a top-down open-wheel race car, dye + wake sound (LES)", reference: "car length" },
    Info { name: "ground-effect", kind: "engineering", about: "Side section of a race car on a rolling or fixed road (--road, --ride): downforce from an inverted-wing underbody", reference: "car length" },
    Info { name: "cylinder", kind: "classic", about: "Von Karman vortex street behind a circular cylinder", reference: "diameter" },
    Info { name: "airfoil", kind: "engineering", about: "NACA 4-digit wing section at an angle of attack: lift, drag, stall", reference: "chord" },
    Info { name: "city", kind: "engineering", about: "Wind through a block of buildings (plan view), pedestrian-level gusts", reference: "building size" },
    Info { name: "cavity", kind: "benchmark", about: "Lid-driven cavity; compares with Ghia et al. at Re 100 / 1000", reference: "box size" },
    Info { name: "poiseuille", kind: "benchmark", about: "Force-driven channel; exact parabolic profile", reference: "channel height" },
    Info { name: "taylor-green", kind: "benchmark", about: "Decaying periodic vortex array; exact energy decay", reference: "box size" },
    Info { name: "kelvin-helmholtz", kind: "physics", about: "Double shear layer rolling up into Kelvin-Helmholtz billows", reference: "box size" },
    Info { name: "rayleigh-benard", kind: "physics", about: "Thermal convection between a hot floor and cold lid (--ra, --pr)", reference: "layer height" },
    Info { name: "custom", kind: "engineering", about: "Any obstacle from an image (--mask file.png, dark = solid), flow left to right", reference: "obstacle height" },
];

pub fn build(name: &str, p: &Params) -> Result<Sim, String> {
    let mut s = build_scenario(name, p)?;
    if let Some(w) = &p.walls {
        s.set_wall_rule(w)?;
    }
    if let Some(c) = &p.collision {
        s.lbm.collision = crate::lbm::Collision::parse(c)?;
    }
    Ok(s)
}

fn build_scenario(name: &str, p: &Params) -> Result<Sim, String> {
    Ok(match name {
        "racecar" | "car" => racecar(p),
        "ground-effect" | "side" => ground_effect(p),
        "cylinder" => cylinder(p)?,
        "airfoil" | "wing" => airfoil(p)?,
        "city" => city(p),
        "cavity" => cavity(p),
        "poiseuille" => poiseuille(p),
        "taylor-green" | "tg" => taylor_green(p),
        "kelvin-helmholtz" | "kh" => kelvin_helmholtz(p),
        "rayleigh-benard" | "rb" => rayleigh_benard(p),
        "custom" => custom(p)?,
        _ => return Err(format!("unknown scenario {name:?}; run `nsim list`")),
    })
}

fn r(v: f64) -> Real {
    v as Real
}

/// Dye streaks held at the inlet: alternating bands `band` cells wide.
fn streaks_left(nx: usize, ny: usize, band: usize) -> Scalar {
    let mut d = Scalar::new(nx, ny);
    d.decay = 0.9998;
    d.fix(|x, y| (x < 2).then(|| if (y / band).is_multiple_of(2) { 1.0 } else { 0.0 }));
    d
}

fn streaks_top(nx: usize, ny: usize, band: usize) -> Scalar {
    let mut d = Scalar::new(nx, ny);
    d.decay = 0.9998;
    d.fix(|x, y| (y < 2).then(|| if (x / band).is_multiple_of(2) { 1.0 } else { 0.0 }));
    d
}

fn clamp_rect(r: [f64; 4], nx: usize, ny: usize) -> [usize; 4] {
    [
        r[0].max(0.0) as usize,
        r[1].max(0.0) as usize,
        (r[2].max(0.0) as usize).min(nx),
        (r[3].max(0.0) as usize).min(ny),
    ]
}

/// External flow: uniform start with a tiny cross-flow kick to break symmetry.
/// Start at rest with a tiny cross-flow perturbation to break symmetry; `Sim` ramps the
/// inlet up to `u`.
fn init_uniform(l: &mut Lbm, u: f64, dir: [f64; 2]) {
    let (nx, ny) = (l.nx, l.ny);
    l.init(|x, y| {
        let kick = 0.002 * u * (2.0 * PI * (x as f64 / nx as f64 + y as f64 / ny as f64)).sin();
        (1.0, r(-kick * dir[1]), r(kick * dir[0]))
    });
}

pub fn racecar(p: &Params) -> Sim {
    // The car is 0.49 car lengths wide, so `size` (car length over channel width) sets the
    // blockage: 0.49·size. The car length is fixed by the resolution (205 cells at detail 1),
    // and the channel is as wide as `size` asks. The nose sits 1.5 car lengths below the inlet
    // and the outlet 4 car lengths behind the tail, both clear of the sponges.
    let size = p.size.unwrap_or(0.2).clamp(0.08, 0.85);
    let (nx, ny) = match (p.nx, p.ny) {
        (Some(x), Some(y)) => (x, y),
        (Some(x), None) => (x, (6.5 * size * x as f64).round() as usize),
        (None, y) => {
            let x = (0.4 * sz(p, 512) as f64 / size).round() as usize;
            (x, y.unwrap_or((6.5 * size * x as f64).round() as usize))
        }
    };
    // The sharp front-wing tips accelerate the flow to 5-8 U, so U is set well below the
    // usual 0.05 to keep the peak lattice speed near 0.1-0.15. At U = 0.05 the peaks reach
    // 0.3-0.4 (Mach 0.5-0.7) and the run blows up. Re is lowered with U so that the
    // relaxation time stays near 0.5 + 3·0.02·205/1500 = 0.508.
    let u = p.u.unwrap_or(0.02);
    let len = size * nx as f64;
    let re = p.re.unwrap_or(1500.0);
    let mut l = Lbm::new(nx, ny, r(u * len / re), Edges::channel_down(r(u)));
    l.smagorinsky = r(p.les.unwrap_or(0.17));
    // The inlet density stays pinned at 1. Letting it float with the interior (0.6.0 and
    // earlier) turned the channel into a quarter-wave resonator, period 4·ny/c_s, which the
    // start-up rang at a drag amplitude of about ±5 (docs/verification.md §11). The pinned inlet
    // delivers 0.99 of the flux even at 39% blockage (`examples/racecar_inlet.rs`).
    let nose = [nx as f64 / 2.0 + 0.3, (1.5 * len).min(0.25 * (ny as f64 - len)).max(2.0)];
    init_uniform(&mut l, u, [0.0, 1.0]);
    let mut s = Sim::new("racecar", l, r(u), r(len));
    s.set_parts(race_car(nose, len));
    s.flow_dir = [0.0, 1.0];
    // A square picture from just above the nose down the wake.
    let top = (nose[1] - 0.4 * len).max(0.0) as usize;
    s.view = Some((top, (top + nx).min(ny)));
    s.dye = Some(streaks_top(nx, ny, (nx / 48).max(2)));
    let (cx, tail) = (nose[0], nose[1] + len);
    s.probe = Some(((cx + 0.12 * len) as usize, ((tail + 0.15 * len) as usize).min(ny - 1)));
    s.wake = Some(clamp_rect([cx - 0.3 * len, tail, cx + 0.3 * len, tail + 0.4 * len], nx, ny));
    s.default_mode = Mode::Art;
    // Three flow-throughs of the car (L/U steps each) to settle, then six to measure: the
    // force means are taken over the second half.
    let through = len / u;
    s.default_warmup = ((3.0 * through / 1000.0).round() as u64 * 1000).max(1000);
    s.default_steps = ((6.0 * through / 1000.0).round() as u64 * 1000).max(1000);
    s.default_every = (s.default_steps / 480).max(1);
    s.notes.push("geometry   2D slice of an open-wheel car seen from above; wind blows down the screen".into());
    s.notes.push(format!("geometry   L = {len:.0} cells, blockage (car width / channel) = {:.3}", 0.493 * size));
    s
}

/// A race car seen from the side, on a road that either moves with the air (the real case,
/// and a wind tunnel's rolling belt) or is fixed to the car (a tunnel without one).
pub fn ground_effect(p: &Params) -> Sim {
    // L = 300 cells at detail 1. The nose is 1.5 L behind the inlet and the outlet 2.5 L
    // behind the rear wing; the free-slip lid is 1.25 L above the road, about seven times
    // the height of the car.
    let len = p.nx.map_or(sz(p, 300) as f64, |x| x as f64 / 5.0);
    let nx = p.nx.unwrap_or((5.0 * len).round() as usize);
    let ny = p.ny.unwrap_or((1.25 * len).round() as usize);
    let rolling = p.road.unwrap_or(1.0) >= 0.5;
    let ride = p.ride.unwrap_or(0.05).clamp(0.005, 0.2);
    // Under the body's throat the air runs at about 2 U, so U is kept at 0.03.
    let u = p.u.unwrap_or(0.03);
    let re = p.re.unwrap_or(3000.0);
    let mut e = Edges::channel_x(r(u));
    e.top = Boundary::FreeSlip;
    e.bottom = if rolling { Boundary::MovingWall { ux: r(u), uy: 0.0 } } else { Boundary::Wall };
    let mut l = Lbm::new(nx, ny, r(u * len / re), e);
    l.smagorinsky = r(p.les.unwrap_or(0.17));
    // BGK, not the default regularized collision: next to a wall moving at U, the regularized
    // collision is unstable at this τ (≈ 0.505) and leaves a band of reverse flow over the
    // road. Both roads use BGK so that they differ only in the road.
    l.collision = Collision::Bgk;
    init_uniform(&mut l, u, [1.0, 0.0]);
    let x0 = 1.5 * len;
    let ground = ny as f64;
    let mut s = Sim::new("ground-effect", l, r(u), r(len));
    s.set_parts(race_car_side(x0, ground, len, ride));
    s.default_mode = Mode::Art;
    s.dye = Some(streaks_left(nx, ny, (ny / 40).max(2)));
    let tail = x0 + len;
    s.probe = Some(((tail + 0.3 * len) as usize, (ground - 0.12 * len) as usize));
    s.wake = Some(clamp_rect([tail, ground - 0.4 * len, tail + 0.6 * len, ground], nx, ny));
    let through = len / u;
    s.default_warmup = ((3.0 * through / 1000.0).round() as u64 * 1000).max(1000);
    s.default_steps = ((6.0 * through / 1000.0).round() as u64 * 1000).max(1000);
    s.default_every = (s.default_steps / 480).max(1);
    s.report = Some(|s| match s.mean_coefficients() {
        Some((cd, cl)) => vec![format!("downforce  C_L = {:.3} per car length (−C_l), L/D = {:.2}", -cl, -cl / cd)],
        None => vec![],
    });
    let road = if rolling { "rolling (moves at U with the air)" } else { "fixed to the car (no-slip, at rest)" };
    s.notes.push(format!("geometry   2D sidepod section of a ground-effect car (inverted NACA 4412 body, two-element rear wing), L = {len:.0} cells, ride height {ride:.3} L = {:.1} cells", ride * len));
    s.notes.push(format!("road       {road}"));
    s.notes.push("wheels     outboard of the section: drawn, not solid".into());
    s
}

/// A bluff body of frontal height `d` centred on (cx, cy), for a flow in +x.
pub fn bluff_body(shape: &str, cx: f64, cy: f64, d: f64) -> Result<Shape, String> {
    Ok(match shape {
        "circle" => Shape::Circle { cx, cy, r: d / 2.0 },
        "square" => Shape::Rect { cx, cy, w: d, h: d, angle: 0.0 },
        "diamond" => Shape::Rect { cx, cy, w: d / 2f64.sqrt(), h: d / 2f64.sqrt(), angle: PI / 4.0 },
        "ellipse" => Shape::Ellipse { cx, cy, rx: d, ry: d / 2.0, angle: 0.0 },
        "plate" => Shape::Rect { cx, cy, w: (d / 8.0).max(2.0), h: d, angle: 0.0 },
        "wedge" => Shape::Polygon(vec![[cx - 0.6 * d, cy], [cx + 0.4 * d, cy - d / 2.0], [cx + 0.4 * d, cy + d / 2.0]]),
        _ => return Err(format!("unknown shape {shape:?}; one of {}", SHAPES.join(", "))),
    })
}

pub fn cylinder(p: &Params) -> Result<Sim, String> {
    let ny = p.ny.unwrap_or(sz(p, 240));
    let nx = p.nx.unwrap_or((ny as f64 * p.aspect.unwrap_or(4.0)).round() as usize);
    let d = ny as f64 * p.size.unwrap_or(1.0 / 8.0).clamp(0.02, 0.5);
    let u = p.u.unwrap_or(0.08);
    let re = p.re.unwrap_or(150.0);
    let mut l = Lbm::new(nx, ny, r(u * d / re), Edges::channel_x(r(u)));
    l.smagorinsky = r(p.les.unwrap_or(if re > 1000.0 { 0.15 } else { 0.0 }));
    let (cx, cy) = (nx as f64 * 0.2, ny as f64 * 0.5 + 0.37);
    init_uniform(&mut l, u, [1.0, 0.0]);
    let mut s = Sim::new("cylinder", l, r(u), r(d));
    let shape = p.shape.as_deref().unwrap_or("circle");
    s.set_parts(vec![Part::body(bluff_body(shape, cx, cy, d)?)]);
    s.default_mode = Mode::Art;
    s.dye = Some(streaks_left(nx, ny, (ny / 30).max(2)));
    s.probe = Some(((cx + 3.0 * d) as usize, cy as usize));
    s.wake = Some(clamp_rect([cx + d, cy - 1.5 * d, cx + 6.0 * d, cy + 1.5 * d], nx, ny));
    s.default_steps = 24_000;
    s.default_every = 60;
    s.notes.push(format!("geometry   {shape}, D = {d:.0} cells, blockage D/H = {:.3}", d / ny as f64));
    Ok(s)
}

pub fn airfoil(p: &Params) -> Result<Sim, String> {
    let ny = p.ny.unwrap_or(sz(p, 360));
    let nx = p.nx.unwrap_or(ny * 5 / 2);
    let chord = p.size.unwrap_or(0.42).clamp(0.1, 0.7) * ny as f64;
    let u = p.u.unwrap_or(0.05);
    let re = p.re.unwrap_or(6000.0);
    let code = p.naca.clone().unwrap_or_else(|| "2412".into());
    let aoa = p.aoa.unwrap_or(8.0);
    let mut l = Lbm::new(nx, ny, r(u * chord / re), Edges::channel_x(r(u)));
    l.smagorinsky = r(p.les.unwrap_or(0.15));
    let (qx, qy) = (0.28 * nx as f64, 0.5 * ny as f64);
    let wing = Shape::naca4(&code, chord, qx, qy, aoa)?;
    init_uniform(&mut l, u, [1.0, 0.0]);
    let mut s = Sim::new("airfoil", l, r(u), r(chord));
    s.set_parts(vec![Part::solid(wing, Role::Foil)]);
    s.default_mode = Mode::Art;
    s.dye = Some(streaks_left(nx, ny, (ny / 40).max(2)));
    s.probe = Some(((qx + 1.2 * chord) as usize, (qy + 0.1 * chord) as usize));
    s.wake = Some(clamp_rect([qx + 0.8 * chord, qy - 0.5 * chord, qx + 2.0 * chord, qy + 0.5 * chord], nx, ny));
    s.default_steps = 48_000;
    s.default_every = 120;
    s.notes.push(format!("geometry   NACA {code}, angle of attack {aoa} deg, chord {chord:.0} cells"));
    Ok(s)
}

pub fn city(p: &Params) -> Sim {
    let ny = p.ny.unwrap_or(sz(p, 400));
    let nx = p.nx.unwrap_or(ny * 2);
    let size = ny as f64 * p.size.unwrap_or(0.1).clamp(0.03, 0.25);
    let u = p.u.unwrap_or(0.05);
    let re = p.re.unwrap_or(2000.0);
    let mut l = Lbm::new(nx, ny, r(u * size / re), Edges::channel_x(r(u)));
    l.smagorinsky = r(p.les.unwrap_or(0.16));
    let blocks = city_blocks(nx, ny, 0.22 * nx as f64, 0.8 * nx as f64, size, p.seed.unwrap_or(7), p.density.unwrap_or(0.88));
    init_uniform(&mut l, u, [1.0, 0.0]);
    let nblocks = blocks.len();
    let mut s = Sim::new("city", l, r(u), r(size));
    s.set_parts(blocks.into_iter().map(|b| Part::solid(b, Role::Building)).collect());
    s.default_mode = Mode::Art;
    s.dye = Some(streaks_left(nx, ny, (ny / 40).max(2)));
    s.probe = Some(((0.5 * nx as f64) as usize, ny / 2));
    s.wake = Some(clamp_rect([0.8 * nx as f64, 0.0, nx as f64, ny as f64], nx, ny));
    s.default_steps = 40_000;
    s.default_every = 100;
    s.notes.push(format!("geometry   {} buildings, typical size {size:.0} cells", nblocks));
    s
}

pub fn cavity(p: &Params) -> Sim {
    let n = p.nx.or(p.ny).unwrap_or(sz(p, 256));
    let u = p.u.unwrap_or(0.1);
    let re = p.re.unwrap_or(1000.0);
    let mut e = Edges::closed_box();
    e.top = Boundary::MovingWall { ux: r(u), uy: 0.0 };
    let mut l = Lbm::new(n, n, r(u * n as f64 / re), e);
    l.smagorinsky = r(p.les.unwrap_or(0.0));
    let mut s = Sim::new("cavity", l, r(u), n as Real);
    let mut d = Scalar::new(n, n);
    d.fill(|_, y| if (y * 12 / n).is_multiple_of(2) { 1.0 } else { 0.0 });
    s.dye = Some(d);
    s.default_steps = 200_000;
    s.default_every = 500;
    s.default_mode = Mode::Dye;
    s.report = Some(|s| match validation::ghia_error(s) {
        Some(e) => vec![format!("validation max |u/U - Ghia 1982| = {e:.4} on the centre line")],
        None => vec!["validation Ghia data exists for Re = 100 and 1000 only".into()],
    });
    s
}

pub fn poiseuille(p: &Params) -> Sim {
    let ny = p.ny.unwrap_or(sz(p, 64));
    let nx = p.nx.unwrap_or(ny * 2);
    let umax = p.u.unwrap_or(0.05);
    let nu = p.re.map_or(1.0 / 6.0, |re| umax * ny as f64 / re);
    let e = Edges {
        left: Boundary::Periodic,
        right: Boundary::Periodic,
        top: Boundary::Wall,
        bottom: Boundary::Wall,
    };
    let mut l = Lbm::new(nx, ny, r(nu), e);
    l.smagorinsky = r(p.les.unwrap_or(0.0));
    l.force = [r(8.0 * nu * umax / (ny as f64).powi(2)), 0.0];
    let mut s = Sim::new("poiseuille", l, r(umax), ny as Real);
    s.default_mode = Mode::Speed;
    // Viscosity has to carry the walls' drag across the channel: about 7 H²/ν steps.
    s.default_steps = ((ny * ny) as f64 * 40.0 / (6.0 * nu)).round() as u64;
    s.default_every = s.default_steps / 200;
    s.report = Some(|s| vec![format!("validation rel. L2 error vs exact parabola = {:.2e}", validation::poiseuille_error(s))]);
    s
}

pub fn taylor_green(p: &Params) -> Sim {
    let n = p.nx.or(p.ny).unwrap_or(sz(p, 256));
    let u = p.u.unwrap_or(0.05);
    let re = p.re.unwrap_or(1000.0);
    let mut l = Lbm::new(n, n, r(u * n as f64 / re), Edges::periodic());
    l.smagorinsky = r(p.les.unwrap_or(0.0));
    let k = 2.0 * PI / n as f64;
    l.init(|x, y| {
        let (x, y) = (x as f64 * k, y as f64 * k);
        let pr = -u * u / 4.0 * ((2.0 * x).cos() + (2.0 * y).cos());
        (r(1.0 + 3.0 * pr), r(-u * x.cos() * y.sin()), r(u * x.sin() * y.cos()))
    });
    let mut s = Sim::new("taylor-green", l, r(u), n as Real);
    s.default_mode = Mode::Vorticity;
    s.default_steps = 20_000;
    s.default_every = 100;
    s.report = Some(|s| vec![format!("validation E/E_exact - 1 = {:+.2e}", validation::taylor_green_error(s))]);
    s
}

pub fn kelvin_helmholtz(p: &Params) -> Sim {
    let n = p.nx.or(p.ny).unwrap_or(sz(p, 512));
    let u = p.u.unwrap_or(0.06);
    let re = p.re.unwrap_or(20_000.0);
    let mut l = Lbm::new(n, n, r(u * n as f64 / re), Edges::periodic());
    l.smagorinsky = r(p.les.unwrap_or(0.1));
    let nf = n as f64;
    let delta = nf * p.size.unwrap_or(1.0 / 80.0).clamp(0.004, 0.1);
    let amp = p.amp.unwrap_or(0.05).clamp(0.0, 0.5);
    l.init(|x, y| {
        let (x, y) = (x as f64, y as f64);
        let ux = if y <= nf / 2.0 { u * ((y - nf / 4.0) / delta).tanh() } else { u * ((3.0 * nf / 4.0 - y) / delta).tanh() };
        let uy = amp * u * (2.0 * PI * x / nf).sin();
        (1.0, r(ux), r(uy))
    });
    let mut s = Sim::new("kelvin-helmholtz", l, r(u), n as Real);
    s.default_mode = Mode::Art;
    let mut d = Scalar::new(n, n);
    d.periodic_x = true;
    d.periodic_y = true;
    d.fill(|_, y| if y > n / 4 && y < 3 * n / 4 { 1.0 } else { 0.0 });
    s.dye = Some(d);
    s.default_steps = 20_000;
    s.default_every = 50;
    s
}

pub fn rayleigh_benard(p: &Params) -> Sim {
    let ny = p.ny.unwrap_or(sz(p, 128));
    let nx = p.nx.unwrap_or((ny as f64 * p.aspect.unwrap_or(4.0)).round() as usize);
    let ra = p.ra.unwrap_or(1e5);
    let pr = p.pr.unwrap_or(0.71);
    // The plates are the halfway no-slip walls at y = −½ and ny − ½, and the temperature is held
    // there too, so the layer is ny cells deep for both the flow and the heat.
    let h = ny as f64;
    let uff = p.u.unwrap_or(0.05); // free-fall velocity sqrt(g beta dT H)
    let nu = uff * h * (pr / ra).sqrt();
    let kappa = nu / pr;
    let e = Edges {
        left: Boundary::Periodic,
        right: Boundary::Periodic,
        top: Boundary::Wall,
        bottom: Boundary::Wall,
    };
    let mut l = Lbm::new(nx, ny, r(nu), e);
    l.smagorinsky = r(p.les.unwrap_or(0.0));
    let mut t = Scalar::new(nx, ny);
    t.periodic_x = true;
    t.diffusivity = r(kappa);
    let mut rng = Lcg(42);
    let noise: Vec<f64> = (0..nx * ny).map(|_| rng.uniform() - 0.5).collect();
    t.fill(|x, y| r((y as f64 + 0.5) / h + 0.02 * noise[y * nx + x]));
    t.wall_y = Some([0.0, 1.0]);
    let mut s = Sim::new("rayleigh-benard", l, r(uff), r(h));
    s.thermal = Some(Thermal {
        field: t,
        g_beta: r(uff * uff / h),
        t_ref: 0.5,
        gravity: [0.0, 1.0],
        delta_t: 1.0,
        height: r(h),
    });
    s.default_mode = Mode::Temperature;
    s.default_steps = 160_000;
    s.default_every = 400;
    s.notes.push(format!("physics    Ra = {ra:.2e}, Pr = {pr}, kappa = {kappa:.5}"));
    if p.re.is_some() {
        s.notes.push("warning    --re is not used here: --ra and --pr set the flow".into());
    }
    if kappa >= 0.25 {
        s.notes.push("warning    kappa >= 0.25: explicit heat diffusion is unstable; raise --ny or lower --u".into());
    }
    s
}

pub fn custom(p: &Params) -> Result<Sim, String> {
    let path = p.mask.as_ref().ok_or("custom needs --mask <image.png> (dark pixels = solid)")?;
    let (mask, nx, ny) = mask_from_image(path, p.nx)?;
    // Reference length: vertical extent of the solid region.
    let rows: Vec<usize> = (0..ny).filter(|&y| (0..nx).any(|x| mask[y * nx + x])).collect();
    let lref = match (rows.first(), rows.last()) {
        (Some(a), Some(b)) => (b - a + 1) as f64,
        _ => ny as f64 / 4.0,
    };
    let u = p.u.unwrap_or(0.05);
    let re = p.re.unwrap_or(5000.0);
    let mut l = Lbm::new(nx, ny, r(u * lref / re), Edges::channel_x(r(u)));
    l.smagorinsky = r(p.les.unwrap_or(0.15));
    l.set_solid_mask(mask);
    init_uniform(&mut l, u, [1.0, 0.0]);
    let mut s = Sim::new("custom", l, r(u), r(lref));
    s.default_mode = Mode::Art;
    s.dye = Some(streaks_left(nx, ny, (ny / 40).max(2)));
    s.default_steps = 32_000;
    s.default_every = 80;
    s.notes.push(format!("geometry   mask {} ({nx}x{ny}), obstacle height {lref:.0} cells", path.display()));
    Ok(s)
}
