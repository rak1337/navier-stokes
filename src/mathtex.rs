//! A tiny math typesetter: just enough layout (rows, fractions, vector arrows) to draw the
//! Navier–Stokes equations in a serif math font, with each term tagged so a UI can highlight
//! it and hit-test clicks.
//!
//! Fonts are loaded at run time from the system (STIX Two on macOS, falling back to other
//! serif fonts), or from `$NSIM_FONT_DIR`. Without fonts the header is simply left out.

use ab_glyph::{Font, FontVec, GlyphId, OutlineCurve};
use std::path::{Path, PathBuf};
use tiny_skia::{Color, FillRule, Paint, PathBuilder, Pixmap, Rect, Stroke, Transform};

pub struct Fonts {
    regular: FontVec,
    italic: FontVec,
    math: Option<FontVec>,
}

const REGULAR: &[&str] = &[
    "STIXTwoText.ttf",
    "STIXTwoText-Regular.ttf",
    "STIXTwoText-Regular.otf",
    "STIXGeneral.otf",
    "Times New Roman.ttf",
    "times.ttf",
    "LiberationSerif-Regular.ttf",
    "DejaVuSerif.ttf",
    "Georgia.ttf",
];
const ITALIC: &[&str] = &[
    "STIXTwoText-Italic.ttf",
    "STIXTwoText-Italic.otf",
    "STIXGeneralItalic.otf",
    "Times New Roman Italic.ttf",
    "timesi.ttf",
    "LiberationSerif-Italic.ttf",
    "DejaVuSerif-Italic.ttf",
    "Georgia Italic.ttf",
];
const MATH: &[&str] = &["STIXTwoMath.otf", "STIXTwoMath-Regular.otf", "cambria.ttc", "latinmodern-math.otf", "DejaVuSans.ttf"];

fn font_dirs() -> Vec<PathBuf> {
    let mut v = Vec::new();
    if let Ok(d) = std::env::var("NSIM_FONT_DIR") {
        v.push(PathBuf::from(d));
    }
    for d in [
        "/System/Library/Fonts/Supplemental",
        "/System/Library/Fonts",
        "/Library/Fonts",
        "C:\\Windows\\Fonts",
        "/usr/share/fonts/opentype/stix",
        "/usr/share/fonts/truetype/liberation",
        "/usr/share/fonts/truetype/dejavu",
        "/usr/share/fonts/TTF",
        "/usr/share/fonts/OTF",
    ] {
        v.push(PathBuf::from(d));
    }
    if let Ok(h) = std::env::var("HOME") {
        v.push(Path::new(&h).join("Library/Fonts"));
        v.push(Path::new(&h).join(".local/share/fonts"));
    }
    v
}

fn find(names: &[&str]) -> Option<FontVec> {
    let dirs = font_dirs();
    for n in names {
        for d in &dirs {
            if let Ok(bytes) = std::fs::read(d.join(n)) {
                if let Ok(f) = FontVec::try_from_vec(bytes) {
                    return Some(f);
                }
            }
        }
    }
    None
}

/// Raw bytes of the first serif text font and math font found, for other UIs to use.
pub fn font_bytes() -> (Option<Vec<u8>>, Option<Vec<u8>>) {
    let dirs = font_dirs();
    let get = |names: &[&str]| {
        names.iter().find_map(|n| dirs.iter().find_map(|d| std::fs::read(d.join(n)).ok()))
    };
    (get(REGULAR), get(MATH))
}

impl Fonts {
    pub fn load() -> Option<Fonts> {
        Some(Fonts { regular: find(REGULAR)?, italic: find(ITALIC)?, math: find(MATH) })
    }

    /// Font and glyph for `c`, falling back to the math font for symbols the text font lacks.
    fn glyph(&self, c: char, italic: bool) -> (&FontVec, GlyphId) {
        let f = if italic { &self.italic } else { &self.regular };
        let id = f.glyph_id(c);
        if id.0 != 0 {
            return (f, id);
        }
        if let Some(m) = &self.math {
            let id = m.glyph_id(c);
            if id.0 != 0 {
                return (m, id);
            }
        }
        (f, id)
    }
}

/// Layout tree. Sizes are in ems; `Tag` marks a term for highlighting and hit-testing.
#[derive(Clone, Debug)]
pub enum Node {
    Text(String, bool),
    Row(Vec<Node>),
    Frac(Box<Node>, Box<Node>),
    /// Arrow over the node (vector).
    Vec(Box<Node>),
    Space(f32),
    Tag(u8, Box<Node>),
    /// Base with an optional subscript and superscript, set at 70%.
    Scripts(Box<Node>, Option<Box<Node>>, Option<Box<Node>>),
}

pub fn t(s: &str) -> Node {
    Node::Text(s.into(), false)
}
pub fn i(s: &str) -> Node {
    Node::Text(s.into(), true)
}
pub fn row(v: Vec<Node>) -> Node {
    Node::Row(v)
}
pub fn frac(a: Node, b: Node) -> Node {
    Node::Frac(Box::new(a), Box::new(b))
}
pub fn vecn(a: Node) -> Node {
    Node::Vec(Box::new(a))
}
pub fn tag(id: u8, a: Node) -> Node {
    Node::Tag(id, Box::new(a))
}
/// `a` with subscript `s`.
pub fn sub(a: Node, s: Node) -> Node {
    Node::Scripts(Box::new(a), Some(Box::new(s)), None)
}
/// `a` with superscript `s`.
pub fn sup(a: Node, s: Node) -> Node {
    Node::Scripts(Box::new(a), None, Some(Box::new(s)))
}
/// `a` with subscript `b` and superscript `c`.
pub fn subsup(a: Node, b: Node, c: Node) -> Node {
    Node::Scripts(Box::new(a), Some(Box::new(b)), Some(Box::new(c)))
}
/// Horizontal space in ems.
pub fn sp(w: f32) -> Node {
    Node::Space(w)
}
/// A binary operator with medium spaces either side.
pub fn op(s: &str) -> Node {
    row(vec![Node::Space(0.22), t(s), Node::Space(0.22)])
}

/// Term ids used by the Navier–Stokes layout.
pub mod term {
    pub const DUDT: u8 = 1;
    pub const ADVECTION: u8 = 2;
    pub const PRESSURE: u8 = 3;
    pub const FORCE: u8 = 4;
    pub const VISCOUS: u8 = 5;
    pub const DIVERGENCE: u8 = 6;
}

/// ∂u/∂t + u·∇u + (1/ρ)∇p = g + ν∇·∇u
pub fn navier_stokes() -> Node {
    let u = || vecn(i("u"));
    row(vec![
        tag(term::DUDT, frac(row(vec![t("∂"), u()]), row(vec![t("∂"), i("t")]))),
        op("+"),
        tag(term::ADVECTION, row(vec![u(), op("·"), t("∇"), u()])),
        op("+"),
        tag(term::PRESSURE, row(vec![frac(t("1"), i("ρ")), t("∇"), i("p")])),
        op("="),
        tag(term::FORCE, vecn(i("g"))),
        op("+"),
        tag(term::VISCOUS, row(vec![i("ν"), Node::Space(0.08), t("∇"), op("·"), t("∇"), u()])),
    ])
}

/// ∇·u = 0
pub fn continuity() -> Node {
    tag(term::DIVERGENCE, row(vec![t("∇"), op("·"), vecn(i("u")), op("="), t("0")]))
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Metrics {
    pub width: f32,
    pub ascent: f32,
    pub descent: f32,
}

const AXIS: f32 = 0.25;
const RULE: f32 = 0.045;

pub struct Typesetter<'a> {
    pub fonts: &'a Fonts,
    /// Font size in pixels.
    pub em: f32,
}

impl Typesetter<'_> {
    fn scale(&self, f: &FontVec) -> f32 {
        self.em / f.units_per_em().unwrap_or(1000.0)
    }

    pub fn measure(&self, n: &Node) -> Metrics {
        let em = self.em;
        match n {
            Node::Text(s, it) => {
                let mut m = Metrics::default();
                for c in s.chars() {
                    let (f, id) = self.fonts.glyph(c, *it);
                    let k = self.scale(f);
                    m.width += f.h_advance_unscaled(id) * k;
                    if let Some(o) = f.outline(id) {
                        // ab_glyph may store the box with y flipped; take both ends.
                        let (lo, hi) = (o.bounds.min.y.min(o.bounds.max.y), o.bounds.min.y.max(o.bounds.max.y));
                        m.ascent = m.ascent.max(hi * k);
                        m.descent = m.descent.max(-lo * k);
                    }
                }
                m
            }
            Node::Row(v) => v.iter().map(|c| self.measure(c)).fold(Metrics::default(), |a, b| Metrics {
                width: a.width + b.width,
                ascent: a.ascent.max(b.ascent),
                descent: a.descent.max(b.descent),
            }),
            Node::Frac(a, b) => {
                let (ma, mb) = (self.measure(a), self.measure(b));
                let gap = 0.16 * em;
                Metrics {
                    width: ma.width.max(mb.width) + 0.24 * em,
                    ascent: AXIS * em + RULE * em / 2.0 + gap + ma.descent + ma.ascent,
                    descent: -AXIS * em + RULE * em / 2.0 + gap + mb.ascent + mb.descent,
                }
            }
            Node::Vec(a) => {
                let m = self.measure(a);
                Metrics { ascent: m.ascent + 0.3 * em, ..m }
            }
            Node::Space(w) => Metrics { width: w * em, ..Default::default() },
            Node::Tag(_, a) => self.measure(a),
            Node::Scripts(a, b, c) => {
                let m = self.measure(a);
                let small = self.small();
                let (mb, mc) = (b.as_ref().map(|b| small.measure(b)), c.as_ref().map(|c| small.measure(c)));
                let (up, down) = self.shifts(&m);
                let w = mb.map_or(0.0, |v| v.width).max(mc.map_or(0.0, |v| v.width));
                Metrics {
                    width: m.width + w + 0.05 * em,
                    ascent: m.ascent.max(mc.map_or(0.0, |v| up + v.ascent)),
                    descent: m.descent.max(mb.map_or(0.0, |v| down + v.descent)),
                }
            }
        }
    }

    fn small(&self) -> Typesetter<'_> {
        Typesetter { fonts: self.fonts, em: self.em * 0.7 }
    }

    /// Baseline shifts (up, down) of the scripts on a base with metrics `m`.
    fn shifts(&self, m: &Metrics) -> (f32, f32) {
        ((m.ascent - 0.32 * self.em).max(0.36 * self.em), (m.descent + 0.05 * self.em).max(0.2 * self.em))
    }

    /// Draw `n` with its baseline-left at (x, y). Tagged terms are recorded in `boxes`, and
    /// drawn in `hi.1` when their id equals `hi.0`.
    #[allow(clippy::too_many_arguments)]
    pub fn draw(
        &self,
        pm: &mut Pixmap,
        n: &Node,
        x: f32,
        y: f32,
        color: Color,
        hi: Option<(u8, Color)>,
        boxes: &mut Vec<(u8, Rect)>,
    ) -> f32 {
        let em = self.em;
        match n {
            Node::Text(s, it) => {
                let mut pen = x;
                let mut pb = PathBuilder::new();
                for c in s.chars() {
                    let (f, id) = self.fonts.glyph(c, *it);
                    let k = self.scale(f);
                    if let Some(o) = f.outline(id) {
                        let mut last: Option<(f32, f32)> = None;
                        let tr = |p: ab_glyph::Point| (pen + p.x * k, y - p.y * k);
                        for cv in &o.curves {
                            let (start, end) = match cv {
                                OutlineCurve::Line(a, b) => (*a, *b),
                                OutlineCurve::Quad(a, _, b) => (*a, *b),
                                OutlineCurve::Cubic(a, _, _, b) => (*a, *b),
                            };
                            let s = tr(start);
                            if last.is_none_or(|l| (l.0 - s.0).abs() > 1e-3 || (l.1 - s.1).abs() > 1e-3) {
                                if last.is_some() {
                                    pb.close();
                                }
                                pb.move_to(s.0, s.1);
                            }
                            match cv {
                                OutlineCurve::Line(_, b) => {
                                    let b = tr(*b);
                                    pb.line_to(b.0, b.1);
                                }
                                OutlineCurve::Quad(_, c1, b) => {
                                    let (c1, b) = (tr(*c1), tr(*b));
                                    pb.quad_to(c1.0, c1.1, b.0, b.1);
                                }
                                OutlineCurve::Cubic(_, c1, c2, b) => {
                                    let (c1, c2, b) = (tr(*c1), tr(*c2), tr(*b));
                                    pb.cubic_to(c1.0, c1.1, c2.0, c2.1, b.0, b.1);
                                }
                            }
                            last = Some(tr(end));
                        }
                        if last.is_some() {
                            pb.close();
                        }
                    }
                    pen += f.h_advance_unscaled(id) * k;
                }
                if let Some(path) = pb.finish() {
                    pm.fill_path(&path, &paint(color), FillRule::Winding, Transform::identity(), None);
                }
                pen - x
            }
            Node::Row(v) => {
                let mut pen = x;
                for c in v {
                    pen += self.draw(pm, c, pen, y, color, hi, boxes);
                }
                pen - x
            }
            Node::Frac(a, b) => {
                let m = self.measure(n);
                let (ma, mb) = (self.measure(a), self.measure(b));
                let gap = 0.16 * em;
                let axis = y - AXIS * em;
                self.draw(pm, a, x + (m.width - ma.width) / 2.0, axis - RULE * em / 2.0 - gap - ma.descent, color, hi, boxes);
                self.draw(pm, b, x + (m.width - mb.width) / 2.0, axis + RULE * em / 2.0 + gap + mb.ascent, color, hi, boxes);
                if let Some(r) = Rect::from_xywh(x + 0.06 * em, axis - RULE * em / 2.0, m.width - 0.12 * em, RULE * em) {
                    pm.fill_rect(r, &paint(color), Transform::identity(), None);
                }
                m.width
            }
            Node::Vec(a) => {
                let m = self.measure(a);
                let w = self.draw(pm, a, x, y, color, hi, boxes);
                let ay = y - m.ascent - 0.17 * em;
                let (x0, x1) = (x + 0.08 * em, x + w.max(0.4 * em) + 0.02 * em);
                let mut pb = PathBuilder::new();
                pb.move_to(x0, ay);
                pb.line_to(x1, ay);
                pb.move_to(x1 - 0.13 * em, ay - 0.08 * em);
                pb.line_to(x1, ay);
                pb.line_to(x1 - 0.13 * em, ay + 0.08 * em);
                if let Some(p) = pb.finish() {
                    let st = Stroke { width: 0.045 * em, line_cap: tiny_skia::LineCap::Round, ..Default::default() };
                    pm.stroke_path(&p, &paint(color), &st, Transform::identity(), None);
                }
                w
            }
            Node::Space(w) => w * em,
            Node::Scripts(a, b, c) => {
                let m = self.measure(a);
                let wa = self.draw(pm, a, x, y, color, hi, boxes);
                let small = self.small();
                let (up, down) = self.shifts(&m);
                let x1 = x + wa + 0.03 * em;
                let mut w: f32 = 0.0;
                if let Some(c) = c {
                    w = w.max(small.draw(pm, c, x1, y - up, color, hi, boxes));
                }
                if let Some(b) = b {
                    w = w.max(small.draw(pm, b, x1, y + down, color, hi, boxes));
                }
                wa + w + 0.05 * em
            }
            Node::Tag(id, a) => {
                let m = self.measure(a);
                let c = match hi {
                    Some((h, hc)) if h == *id => hc,
                    _ => color,
                };
                if let Some(r) = Rect::from_xywh(x - 0.08 * em, y - m.ascent - 0.08 * em, m.width + 0.16 * em, m.ascent + m.descent + 0.16 * em) {
                    boxes.push((*id, r));
                }
                self.draw(pm, a, x, y, c, hi, boxes)
            }
        }
    }

    /// Draw `n` centred horizontally on `cx` with its baseline at `y`.
    #[allow(clippy::too_many_arguments)]
    pub fn draw_centered(
        &self,
        pm: &mut Pixmap,
        n: &Node,
        cx: f32,
        y: f32,
        color: Color,
        hi: Option<(u8, Color)>,
        boxes: &mut Vec<(u8, Rect)>,
    ) -> Metrics {
        let m = self.measure(n);
        self.draw(pm, n, cx - m.width / 2.0, y, color, hi, boxes);
        m
    }
}

pub fn paint(c: Color) -> Paint<'static> {
    let mut p = Paint::default();
    p.set_color(c);
    p.anti_alias = true;
    p
}

/// "3800" → "3,800".
pub fn thousands(v: f64) -> String {
    let s = format!("{:.0}", v.abs());
    let mut out = String::new();
    for (k, ch) in s.chars().enumerate() {
        if k > 0 && (s.len() - k) % 3 == 0 {
            out.push(',');
        }
        out.push(ch);
    }
    if v < 0.0 {
        format!("-{out}")
    } else {
        out
    }
}
