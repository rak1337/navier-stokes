//! Obstacle artwork. Each part is drawn as a shaded object at the output's own resolution:
//! machined metal for the bluff bodies, painted composite for wing sections, gloss paint,
//! carbon fibre and rubber for the car, flat roofs with parapets and plant for buildings.
//! Everything is vector, so the bodies stay sharp at 4K or zoomed far in.
//!
//! Light comes from the upper left of the screen. Each part is drawn into its own small layer
//! (fill, edge shading, bevel, highlight, outline) and then laid over the picture, with a soft
//! contact shadow on whatever part lies underneath.

use crate::art::shape_path;
use crate::geometry::{Part, Role, Shape};
use tiny_skia::{
    Color, FillRule, FilterQuality, GradientStop, IntRect, LineCap, LinearGradient, Mask, MaskType, Paint, Path, PathBuilder, Pattern,
    Pixmap, PixmapPaint, Point, RadialGradient, Rect, Shader, SpreadMode, Stroke, Transform,
};

/// Direction the light comes from, in screen coordinates (y down).
const LIGHT: (f32, f32) = (-0.55, -0.83);
const GOLD: u32 = 0xd9a441;

fn rgba(c: u32, a: f32) -> Color {
    Color::from_rgba8((c >> 16) as u8, (c >> 8) as u8, c as u8, (a.clamp(0.0, 1.0) * 255.0).round() as u8)
}

fn stops(s: &[(f32, u32, f32)]) -> Vec<GradientStop> {
    s.iter().map(|&(p, c, a)| GradientStop::new(p, rgba(c, a))).collect()
}

fn paint(shader: Shader<'_>) -> Paint<'_> {
    Paint { shader, anti_alias: true, ..Default::default() }
}

fn solid(c: u32, a: f32) -> Paint<'static> {
    let mut p = Paint { anti_alias: true, ..Default::default() };
    p.set_color(rgba(c, a));
    p
}

/// One part being drawn: its layer, its outline and coverage there, and its pixel bounds.
struct Ctx<'a> {
    pm: Pixmap,
    mask: Mask,
    path: Path,
    r: Rect,
    /// Pixels per cell.
    scale: f32,
    tf: &'a dyn Fn(f64, f64) -> (f32, f32),
    carbon: &'a Pixmap,
}

impl Ctx<'_> {
    /// The smaller side of the part, in pixels.
    fn size(&self) -> f32 {
        self.r.width().min(self.r.height())
    }

    fn centre(&self) -> (f32, f32) {
        (self.r.x() + 0.5 * self.r.width(), self.r.y() + 0.5 * self.r.height())
    }

    /// A gradient across the part along the light: `s` stops from the lit side to the far side.
    fn along_light(&self, s: &[(f32, u32, f32)]) -> Shader<'static> {
        let (cx, cy) = self.centre();
        let rad = 0.5 * self.r.width().max(self.r.height());
        let p0 = Point::from_xy(cx + LIGHT.0 * rad, cy + LIGHT.1 * rad);
        let p1 = Point::from_xy(cx - LIGHT.0 * rad, cy - LIGHT.1 * rad);
        LinearGradient::new(p0, p1, stops(s), SpreadMode::Pad, Transform::identity()).unwrap_or(Shader::SolidColor(rgba(s[0].1, s[0].2)))
    }

    fn fill(&mut self, shader: Shader<'_>) {
        self.pm.fill_path(&self.path, &paint(shader), FillRule::Winding, Transform::identity(), None);
    }

    fn fill_path(&mut self, path: &Path, p: &Paint) {
        self.pm.fill_path(path, p, FillRule::Winding, Transform::identity(), Some(&self.mask));
    }

    /// A band of width `w` just inside the edge.
    fn inner(&mut self, w: f32, shader: Shader<'_>) {
        if w <= 0.05 {
            return;
        }
        let st = Stroke { width: 2.0 * w, ..Default::default() };
        self.pm.stroke_path(&self.path, &paint(shader), &st, Transform::identity(), Some(&self.mask));
    }

    /// Darkening that fades in towards the edge over `w` pixels: makes a flat fill look rounded.
    fn edge_falloff(&mut self, w: f32, c: u32, a: f32) {
        // Enough steps that each is under a pixel or two wide, so no bands show.
        let n = (w / 1.5).clamp(6.0, 64.0) as usize;
        for k in 1..=n {
            self.inner(w * k as f32 / n as f32, Shader::SolidColor(rgba(c, a / n as f32)));
        }
    }

    /// A bevel `w` wide: bright where the edge faces the light, dark where it faces away.
    /// Negative `lit` and `dark` swap them, for a recess.
    fn bevel(&mut self, w: f32, lit: f32, dark: f32) {
        let (a, b) = if lit >= 0.0 { ((0xffffff, lit), (0x000000, dark)) } else { ((0x000000, -lit), (0xffffff, -dark)) };
        let sh = self.along_light(&[(0.0, a.0, a.1), (0.45, a.0, 0.0), (0.55, b.0, 0.0), (1.0, b.0, b.1)]);
        self.inner(w, sh);
    }

    /// A soft elliptical highlight centred at (fx, fy) of the bounds, radii (rx, ry) of the
    /// bounds' size.
    fn highlight(&mut self, fx: f32, fy: f32, rx: f32, ry: f32, a: f32) {
        let (w, h) = (self.r.width(), self.r.height());
        let ts = Transform::from_row(rx * w, 0.0, 0.0, ry * h, self.r.x() + fx * w, self.r.y() + fy * h);
        if let Some(sh) = RadialGradient::new(Point::zero(), Point::zero(), 1.0, stops(&[(0.0, 0xffffff, a), (0.4, 0xffffff, a * 0.45), (1.0, 0xffffff, 0.0)]), SpreadMode::Pad, ts) {
            self.fill(sh);
        }
    }

    fn carbon(&mut self, opacity: f32) {
        if self.scale < 0.8 {
            return;
        }
        let sh = Pattern::new(self.carbon.as_ref(), SpreadMode::Repeat, FilterQuality::Nearest, opacity, Transform::identity());
        self.fill(sh);
    }

    fn outline(&mut self, c: u32, a: f32, w: f32) {
        let st = Stroke { width: w, ..Default::default() };
        self.pm.stroke_path(&self.path.clone(), &solid(c, a), &st, Transform::identity(), None);
    }

    /// The path of another shape in this layer.
    fn shape(&self, s: &Shape) -> Option<Path> {
        shape_path(s, self.tf, self.scale)
    }
}

/// A 2/2 twill weave tile, the look of carbon fibre.
fn carbon_tile() -> Pixmap {
    let n = 8;
    let mut pm = Pixmap::new(n, n).expect("tile");
    for y in 0..n {
        for x in 0..n {
            let k = ((x / 2) + (y / 2)) % 4;
            let v: u8 = if k < 2 { 74 } else { 26 };
            let i = 4 * (y * n + x) as usize;
            pm.data_mut()[i..i + 4].copy_from_slice(&[v, v, v + 4, 255]);
        }
    }
    pm
}

/// Draw obstacle parts with their materials. `tf` maps grid to pixel coordinates (a scale and
/// a shift), `scale` is pixels per cell and `line` the outline width in pixels.
pub fn draw_parts(pm: &mut Pixmap, parts: &[Part], tf: &dyn Fn(f64, f64) -> (f32, f32), scale: f32, line: f32) {
    let carbon = carbon_tile();
    let line = line.max(1.0);
    for part in parts {
        let b = part.shape.bounds();
        let (ax, ay) = tf(b[0], b[1]);
        let (bx, by) = tf(b[2], b[3]);
        let pad = 6.0 + 2.5 * scale;
        let x0 = (ax.min(bx) - pad).floor().max(0.0);
        let y0 = (ay.min(by) - pad).floor().max(0.0);
        let x1 = (ax.max(bx) + pad).ceil().min(pm.width() as f32);
        let y1 = (ay.max(by) + pad).ceil().min(pm.height() as f32);
        if x1 - x0 < 1.0 || y1 - y0 < 1.0 {
            continue;
        }
        let (w, h) = ((x1 - x0) as u32, (y1 - y0) as u32);
        let tfl = move |x: f64, y: f64| {
            let (a, b) = tf(x, y);
            (a - x0, b - y0)
        };
        let Some(path) = shape_path(&part.shape, &tfl, scale) else { continue };
        let (Some(mut layer), Some(mut mask)) = (Pixmap::new(w, h), Mask::new(w, h)) else { continue };
        mask.fill_path(&path, FillRule::Winding, true, Transform::identity());
        // Contact shadow on the parts already drawn underneath.
        if matches!(part.role, Role::Paint | Role::Halo | Role::Helmet | Role::Wing) {
            if let Some(bg) = pm.clone_rect(IntRect::from_xywh(x0 as i32, y0 as i32, w, h).unwrap()) {
                let under = Mask::from_pixmap(bg.as_ref(), MaskType::Alpha);
                let d = (1.4 * scale).clamp(1.0, 24.0);
                for k in 1..=3 {
                    let o = d * k as f32 / 3.0;
                    let ts = Transform::from_translate(-LIGHT.0 * o, -LIGHT.1 * o);
                    layer.fill_path(&path, &solid(0x000000, 0.16), FillRule::Winding, ts, Some(&under));
                }
            }
        }
        let r = path.bounds();
        let mut c = Ctx { pm: layer, mask, path, r, scale, tf: &tfl, carbon: &carbon };
        draw(&mut c, part, line);
        pm.draw_pixmap(x0 as i32, y0 as i32, c.pm.as_ref(), &PixmapPaint::default(), Transform::identity(), None);
    }
}

fn draw(c: &mut Ctx, part: &Part, line: f32) {
    let s = c.size();
    match part.role {
        Role::Body => metal(c, &part.shape, line),
        Role::Foil => {
            c.fill(c.along_light(&[(0.0, 0xeef0f3, 1.0), (0.5, 0xaab1ba, 1.0), (1.0, 0x515761, 1.0)]));
            c.edge_falloff(0.35 * s, 0x000000, 0.35);
            c.highlight(0.32, 0.3, 0.32, 0.22, 0.45);
            c.bevel((0.09 * s).clamp(1.0, 6.0), 0.7, 0.5);
            c.outline(0x0b0c0e, 0.9, line);
        }
        Role::Building => building(c, &part.shape, line),
        Role::Paint => {
            // Pearl-white gloss with a long reflection down the body.
            c.fill(c.along_light(&[(0.0, 0xe8eaee, 1.0), (0.55, 0xb4b9c1, 1.0), (1.0, 0x666c76, 1.0)]));
            c.edge_falloff(0.28 * s, 0x1a1c22, 0.55);
            c.highlight(0.36, 0.42, 0.16, 0.42, 0.5);
            c.bevel((0.06 * s).clamp(1.0, 7.0), 0.8, 0.45);
            c.outline(0x0a0b0d, 0.9, line);
        }
        Role::Floor => {
            c.fill(Shader::SolidColor(rgba(0x16171a, 1.0)));
            c.carbon(0.35);
            c.edge_falloff((0.05 * s).max(1.0), 0x000000, 0.5);
            c.bevel((0.012 * s).clamp(0.8, 3.0), 0.3, 0.2);
            c.outline(0x050506, 1.0, line);
        }
        Role::Wing => {
            c.fill(c.along_light(&[(0.0, 0x34373d, 1.0), (1.0, 0x111215, 1.0)]));
            c.carbon(0.55);
            c.highlight(0.3, 0.35, 0.35, 0.6, 0.18);
            c.bevel((0.18 * s).clamp(0.8, 4.0), 0.55, 0.6);
            c.outline(0x050506, 1.0, line);
        }
        Role::Arm => {
            c.fill(c.along_light(&[(0.0, 0x4a4d54, 1.0), (1.0, 0x16171a, 1.0)]));
            c.outline(0x050506, 0.8, 0.6 * line);
        }
        Role::Tyre => tyre(c, line),
        Role::Cockpit => {
            c.fill(Shader::SolidColor(rgba(0x060607, 1.0)));
            c.bevel((0.12 * s).clamp(0.8, 5.0), -0.7, -0.35);
            c.outline(0x2a2c31, 0.9, 0.7 * line);
        }
        Role::Halo => {
            if let Shape::RoundRect { .. } = part.shape {
                let w = (0.1 * s).max(1.2);
                let p = c.path.clone();
                c.pm.stroke_path(&p, &solid(0x08090b, 0.9), &Stroke { width: w + 1.5 * line, ..Default::default() }, Transform::identity(), None);
                let sh = c.along_light(&[(0.0, 0xe7eaee, 1.0), (1.0, 0x6d737c, 1.0)]);
                c.pm.stroke_path(&p, &paint(sh), &Stroke { width: w, ..Default::default() }, Transform::identity(), None);
            } else {
                c.fill(c.along_light(&[(0.0, 0xe7eaee, 1.0), (1.0, 0x6d737c, 1.0)]));
                c.outline(0x08090b, 0.9, 0.7 * line);
            }
        }
        Role::Helmet => helmet(c, &part.shape, line),
        Role::Accent => {
            c.fill(c.along_light(&[(0.0, 0xf6d48a, 1.0), (0.5, GOLD, 1.0), (1.0, 0x8a5f1c, 1.0)]));
            c.highlight(0.35, 0.35, 0.3, 0.4, 0.25);
            c.outline(0x4a3210, 0.6, 0.5 * line);
        }
        Role::Detail => c.fill(Shader::SolidColor(rgba(0x23262c, 0.85))),
    }
}

/// Machined steel: a lathe-turned end face for a cylinder, brushed plate for other shapes.
fn metal(c: &mut Ctx, shape: &Shape, line: f32) {
    let s = c.size();
    c.fill(c.along_light(&[(0.0, 0xd5d9df, 1.0), (0.5, 0x858c96, 1.0), (1.0, 0x30343a, 1.0)]));
    if let Shape::Circle { cx, cy, r } = *shape {
        let (px, py) = (c.tf)(cx, cy);
        let rp = r as f32 * c.scale;
        // Turning marks: fine concentric rings.
        if rp > 24.0 {
            let step = (rp / 46.0).max(1.6);
            let mut rr = 0.22 * rp;
            let mut k = 0;
            while rr < 0.95 * rp {
                let mut pb = PathBuilder::new();
                pb.push_circle(px, py, rr);
                if let Some(p) = pb.finish() {
                    let col = if k % 2 == 0 { solid(0xffffff, 0.05) } else { solid(0x000000, 0.06) };
                    let mask = &c.mask;
                    c.pm.stroke_path(&p, &col, &Stroke { width: 0.6 * step, ..Default::default() }, Transform::identity(), Some(mask));
                }
                rr += step;
                k += 1;
            }
        }
        c.edge_falloff(0.3 * s, 0x000000, 0.35);
        // A chamfered centre bore.
        if rp > 14.0 {
            let mut pb = PathBuilder::new();
            pb.push_circle(px, py, 0.17 * rp);
            if let Some(p) = pb.finish() {
                let rad = 0.17 * rp;
                let sh = LinearGradient::new(
                    Point::from_xy(px + LIGHT.0 * rad, py + LIGHT.1 * rad),
                    Point::from_xy(px - LIGHT.0 * rad, py - LIGHT.1 * rad),
                    stops(&[(0.0, 0x24272c, 1.0), (1.0, 0xb9bec6, 1.0)]),
                    SpreadMode::Pad,
                    Transform::identity(),
                );
                if let Some(sh) = sh {
                    c.fill_path(&p, &paint(sh));
                }
                let mut pb = PathBuilder::new();
                pb.push_circle(px, py, 0.09 * rp);
                if let Some(q) = pb.finish() {
                    c.fill_path(&q, &solid(0x0b0c0e, 1.0));
                }
                c.pm.stroke_path(&p, &solid(0x15171a, 0.7), &Stroke { width: 0.6 * line, ..Default::default() }, Transform::identity(), None);
            }
        }
        c.highlight(0.32, 0.28, 0.34, 0.3, 0.42);
    } else {
        c.edge_falloff(0.2 * s, 0x000000, 0.3);
        c.highlight(0.3, 0.28, 0.4, 0.34, 0.32);
    }
    c.bevel((0.055 * s).clamp(1.0, 12.0), 0.75, 0.6);
    c.outline(0x0b0c0e, 0.95, line);
}

/// A slick tyre from above: dark shoulders, a soft sheen down the tread, a coloured compound line.
fn tyre(c: &mut Ctx, line: f32) {
    let r = c.r;
    let sh = LinearGradient::new(
        Point::from_xy(r.left(), 0.0),
        Point::from_xy(r.right(), 0.0),
        stops(&[(0.0, 0x0c0d0f, 1.0), (0.16, 0x25272b, 1.0), (0.5, 0x313338, 1.0), (0.84, 0x25272b, 1.0), (1.0, 0x0c0d0f, 1.0)]),
        SpreadMode::Pad,
        Transform::identity(),
    );
    if let Some(sh) = sh {
        c.fill(sh);
    }
    c.highlight(0.42, 0.3, 0.22, 0.45, 0.1);
    let w = r.width();
    for f in [0.13, 0.87] {
        let x = r.left() + f * w;
        let mut pb = PathBuilder::new();
        pb.move_to(x, r.top() + 0.1 * r.height());
        pb.line_to(x, r.bottom() - 0.1 * r.height());
        if let Some(p) = pb.finish() {
            let st = Stroke { width: (0.035 * w).max(0.6), line_cap: LineCap::Round, ..Default::default() };
            let mask = &c.mask;
            c.pm.stroke_path(&p, &solid(GOLD, 0.75), &st, Transform::identity(), Some(mask));
        }
    }
    c.bevel((0.06 * w).clamp(0.8, 4.0), 0.22, 0.4);
    c.outline(0x000000, 1.0, line);
}

/// The driver's helmet from above: gold shell, dark visor facing forward (up the screen).
fn helmet(c: &mut Ctx, shape: &Shape, line: f32) {
    let r = c.r;
    let (cx, cy) = c.centre();
    let rad = 0.5 * r.width();
    let ts = Transform::from_row(rad * 1.3, 0.0, 0.0, rad * 1.3, cx + LIGHT.0 * 0.45 * rad, cy + LIGHT.1 * 0.45 * rad);
    if let Some(sh) = RadialGradient::new(Point::zero(), Point::zero(), 1.0, stops(&[(0.0, 0xfbe2a6, 1.0), (0.45, GOLD, 1.0), (1.0, 0x6e4a14, 1.0)]), SpreadMode::Pad, ts) {
        c.fill(sh);
    }
    if let Shape::Circle { cx: gx, cy: gy, r: gr } = *shape {
        let visor = Shape::Ellipse { cx: gx, cy: gy - 0.55 * gr, rx: 0.78 * gr, ry: 0.36 * gr, angle: 0.0 };
        if let Some(p) = c.shape(&visor) {
            c.fill_path(&p, &solid(0x0d0f13, 0.95));
        }
        let stripe = Shape::Rect { cx: gx, cy: gy + 0.25 * gr, w: 0.16 * gr, h: 1.2 * gr, angle: 0.0 };
        if let Some(p) = c.shape(&stripe) {
            c.fill_path(&p, &solid(0xf4f4f6, 0.9));
        }
    }
    c.highlight(0.33, 0.3, 0.22, 0.2, 0.5);
    c.outline(0x2a0d08, 0.9, 0.7 * line);
}

/// A flat roof: concrete deck, parapet, and rooftop plant placed from the building's position.
fn building(c: &mut Ctx, shape: &Shape, line: f32) {
    let s = c.size();
    c.fill(c.along_light(&[(0.0, 0x8f949c, 1.0), (0.55, 0x666b73, 1.0), (1.0, 0x41454c, 1.0)]));
    let par = (0.075 * s).clamp(1.0, 14.0);
    c.inner(2.2 * par, Shader::SolidColor(rgba(0x000000, 0.2)));
    c.inner(par, c.along_light(&[(0.0, 0xc3c7cd, 1.0), (1.0, 0x6e737b, 1.0)]));
    c.bevel((0.35 * par).max(0.6), 0.6, 0.5);
    if let Shape::Rect { cx, cy, w, h, angle } = *shape {
        if s > 10.0 {
            let mut rng = crate::geometry::Lcg((cx * 7919.0 + cy * 104_729.0).abs() as u64 ^ 0x9e37_79b9);
            let (sn, cs) = angle.sin_cos();
            let at = |lx: f64, ly: f64| (cx + cs * lx - sn * ly, cy + sn * lx + cs * ly);
            let inset = 0.16;
            let (iw, ih) = (w * (1.0 - 2.0 * inset), h * (1.0 - 2.0 * inset));
            let n = 1 + (rng.uniform() * 2.6) as usize;
            for _ in 0..n {
                let (bw, bh) = (iw * (0.18 + 0.22 * rng.uniform()), ih * (0.18 + 0.22 * rng.uniform()));
                let lx = (rng.uniform() - 0.5) * (iw - bw);
                let ly = (rng.uniform() - 0.5) * (ih - bh);
                let (gx, gy) = at(lx, ly);
                let glass = rng.uniform() < 0.3;
                let unit = Shape::Rect { cx: gx, cy: gy, w: bw, h: bh, angle };
                let o = (0.18 * bw.min(bh)) as f32 * c.scale;
                let Some(p) = c.shape(&unit) else { continue };
                if !glass {
                    if let Some(sp) = p.clone().transform(Transform::from_translate(-LIGHT.0 * o, -LIGHT.1 * o)) {
                        c.fill_path(&sp, &solid(0x000000, 0.35));
                    }
                }
                let b = p.bounds();
                let (lit, dark) = if glass { (0x6f9cc0, 0x1f3b52) } else { (0xd3d7dc, 0x7a8089) };
                let sh = LinearGradient::new(
                    Point::from_xy(b.left(), b.top()),
                    Point::from_xy(b.right(), b.bottom()),
                    stops(&[(0.0, lit, 1.0), (1.0, dark, 1.0)]),
                    SpreadMode::Pad,
                    Transform::identity(),
                );
                if let Some(sh) = sh {
                    c.fill_path(&p, &paint(sh));
                }
                if glass {
                    // Mullions.
                    for k in 1..3 {
                        let f = k as f64 / 3.0 - 0.5;
                        let (mx, my) = at(lx + f * bw, ly);
                        if let Some(m) = c.shape(&Shape::Rect { cx: mx, cy: my, w: 0.04 * bw, h: bh, angle }) {
                            c.fill_path(&m, &solid(0x9aa3ad, 0.8));
                        }
                    }
                } else if o > 2.0 {
                    // A fan on the larger units.
                    let (fx, fy) = at(lx, ly);
                    let fr = 0.28 * bw.min(bh);
                    if let Some(f) = c.shape(&Shape::Circle { cx: fx, cy: fy, r: fr }) {
                        c.fill_path(&f, &solid(0x2b2e33, 1.0));
                        c.pm.stroke_path(&f, &solid(0xe6e8eb, 0.6), &Stroke { width: 0.5 * line, ..Default::default() }, Transform::identity(), None);
                    }
                }
                c.pm.stroke_path(&p, &solid(0x15171a, 0.8), &Stroke { width: 0.5 * line, ..Default::default() }, Transform::identity(), None);
            }
        }
    }
    c.outline(0x0b0c0e, 0.95, line);
}
