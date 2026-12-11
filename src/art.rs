//! The "art" view: thin streaklines coloured by speed over smooth vorticity, vector-drawn
//! obstacles, and the governing equations typeset above the flow.
//!
//! Everything is drawn with anti-aliased vectors (tiny-skia) at any pixel scale, so the
//! picture stays sharp even when the grid is coarse. Colours follow the Obsidian & Gold palette:
//! pewter for flow slower than the free stream (and slate for clockwise vorticity), ivory at
//! free-stream speed, gold for faster flow (and bronze for anticlockwise vorticity).

use crate::diagnostics::vorticity;
use crate::geometry::Shape;
use crate::mathtex::{self, i, row, t, Fonts, Node, Typesetter};
use crate::sim::Sim;
use crate::tracers::{velocity_at, Kind};
use crate::Real;
use tiny_skia::{
    Color, FilterQuality, LineCap, Paint, Path, PathBuilder, Pixmap, PixmapPaint, Rect, Stroke,
    Transform,
};

// Obsidian & Gold.

const BG: [u8; 3] = [11, 10, 9];
const SLATE_BLOB: [f32; 3] = [30.0, 42.0, 56.0];
const BRONZE_BLOB: [f32; 3] = [61.0, 44.0, 18.0];
const SOLID: [u8; 3] = [42, 39, 36];
const LINE_SLOW: [f32; 3] = [125.0, 135.0, 153.0];
const LINE_MID: [f32; 3] = [239.0, 230.0, 210.0];
const LINE_FAST: [f32; 3] = [217.0, 164.0, 65.0];
const TEXT: u32 = 0xefe6d2;
const TEXT_HI: u32 = 0xd9a441;
const TEXT_DIM: u32 = 0x857c6c;

/// Speed relative to the free stream that maps to the full pewter or gold line colour.
const SPEED_SPAN: f32 = 0.35;
const COLOUR_BUCKETS: usize = 24;
const FADE_BUCKETS: usize = 4;

fn rgb(c: [f32; 3], a: f32) -> Color {
    Color::from_rgba8(c[0] as u8, c[1] as u8, c[2] as u8, (a.clamp(0.0, 1.0) * 255.0) as u8)
}

fn hex(c: u32) -> Color {
    Color::from_rgba8((c >> 16) as u8, (c >> 8) as u8, c as u8, 255)
}

fn lerp3(a: [f32; 3], b: [f32; 3], t: f32) -> [f32; 3] {
    let t = t.clamp(0.0, 1.0);
    [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t]
}

/// Line colour for t ∈ [−1, 1]: pewter (slow) ← ivory → gold (fast).
pub fn speed_colour(t: f32) -> [f32; 3] {
    if t < 0.0 {
        lerp3(LINE_MID, LINE_SLOW, -t)
    } else {
        lerp3(LINE_MID, LINE_FAST, t)
    }
}

fn smoothstep(a: f32, b: f32, x: f32) -> f32 {
    let t = ((x - a) / (b - a)).clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

/// Which equation term is highlighted in the header, if any.
pub type Highlight = Option<u8>;

/// The rendered equation header: its text, its pixels, and the boxes of its tagged terms.
type HeaderCache = (String, Pixmap, Vec<(u8, Rect)>);

pub struct Art {
    fonts: Option<Fonts>,
    /// Draw the equations above the flow.
    pub header: bool,
    /// Draw streaklines / trails.
    pub lines: bool,
    /// Draw the vorticity background.
    pub vortices: bool,
    pub highlight: Highlight,
    /// A signed field (one value per cell) drawn in place of vorticity, with its own scale:
    /// bronze where positive, slate where negative.
    pub field: Option<Vec<Real>>,
    /// Hit boxes of the equation terms in the last header, in output pixels.
    pub term_boxes: Vec<(u8, Rect)>,
    w_scale: Option<f32>,
    f_scale: Option<f32>,
    header_cache: Option<HeaderCache>,
}

impl Default for Art {
    fn default() -> Self {
        Self::new()
    }
}

impl Art {
    pub fn new() -> Art {
        Art {
            fonts: Fonts::load(),
            header: true,
            lines: true,
            vortices: true,
            highlight: None,
            field: None,
            term_boxes: Vec::new(),
            w_scale: None,
            f_scale: None,
            header_cache: None,
        }
    }

    pub fn has_fonts(&self) -> bool {
        self.fonts.is_some()
    }

    /// Equation font size for an output `w` pixels wide over a field `h` pixels tall.
    fn em(w: f32, h: f32) -> f32 {
        (0.042 * w).min(0.075 * h).max(9.0)
    }

    /// Height of the equation header in pixels (0 when it is off or no fonts were found).
    pub fn header_height(&self, w: usize, field_h: usize) -> usize {
        if !self.header || self.fonts.is_none() {
            return 0;
        }
        (6.7 * Self::em(w as f32, field_h as f32)).round() as usize
    }

    /// Output size in pixels at `scale` pixels per cell.
    pub fn size(&self, sim: &Sim, scale: f32) -> (usize, usize) {
        let (y0, y1) = sim.view_rows();
        let w = (sim.lbm.nx as f32 * scale).round() as usize;
        let fh = ((y1 - y0) as f32 * scale).round() as usize;
        (w, fh + self.header_height(w, fh))
    }

    fn vort_scale(&mut self, w: &[Real], solid: &[bool]) -> f32 {
        robust_scale(w, solid, &mut self.w_scale)
    }
}

/// 98.5th percentile of |v| over fluid cells, smoothed over frames in `state`.
fn robust_scale(w: &[Real], solid: &[bool], state: &mut Option<f32>) -> f32 {
    {
        let mut s: Vec<f32> = w.iter().zip(solid).step_by(5).filter(|(_, &sd)| !sd).map(|(v, _)| v.abs() as f32).collect();
        let new = if s.is_empty() {
            1e-3
        } else {
            let k = ((s.len() as f32 * 0.985) as usize).min(s.len() - 1);
            *s.select_nth_unstable_by(k, |a, b| a.total_cmp(b)).1
        }
        .max(1e-6);
        let v = match *state {
            Some(old) => 0.92 * old + 0.08 * new,
            None => new,
        };
        *state = Some(v);
        v
    }
}

impl Art {
    pub fn render(&mut self, sim: &Sim, scale: f32) -> Pixmap {
        let l = &sim.lbm;
        let nx = l.nx;
        let (y0, y1) = sim.view_rows();
        let vh = y1 - y0;
        let (w, h) = self.size(sim, scale);
        let hh = h - (vh as f32 * scale).round() as usize;
        let mut pm = Pixmap::new(w as u32, h as u32).expect("image size");
        pm.fill(Color::from_rgba8(BG[0], BG[1], BG[2], 255));
        let tf = |x: Real, y: Real| (x as f32 * scale, (y as f32 - y0 as f32) * scale + hh as f32);

        // 1. Vorticity blobs and stray solid cells on a one-pixel-per-cell image, upsampled
        //    with bilinear filtering so the blobs are smooth.
        let solid = l.solid();
        let (wv, ws) = if let Some(f) = &self.field {
            let s = robust_scale(f, solid, &mut self.f_scale);
            (Some(smooth3(f, nx, l.ny)), s)
        } else {
            self.f_scale = None;
            let wv = if self.vortices { Some(smooth3(&vorticity(l), nx, l.ny)) } else { None };
            let ws = wv.as_ref().map_or(1.0, |v| self.vort_scale(v, solid));
            (wv, ws)
        };
        let mut small = Pixmap::new(nx as u32, vh as u32).expect("grid size");
        {
            let data = small.data_mut();
            for y in y0..y1 {
                for x in 0..nx {
                    let k = y * nx + x;
                    let o = ((y - y0) * nx + x) * 4;
                    let c = if solid[k] {
                        if sim.parts_mask.get(k).copied().unwrap_or(false) {
                            BG
                        } else {
                            SOLID
                        }
                    } else if let Some(v) = &wv {
                        let s = v[k] as f32 / ws;
                        let a = smoothstep(0.1, 0.9, s.abs()) * 0.95;
                        let c = lerp3([BG[0] as f32, BG[1] as f32, BG[2] as f32], if s < 0.0 { SLATE_BLOB } else { BRONZE_BLOB }, a);
                        [c[0] as u8, c[1] as u8, c[2] as u8]
                    } else {
                        BG
                    };
                    data[o..o + 4].copy_from_slice(&[c[0], c[1], c[2], 255]);
                }
            }
        }
        let pp = PixmapPaint { quality: FilterQuality::Bilinear, ..Default::default() };
        pm.draw_pixmap(0, 0, small.as_ref(), &pp, Transform::from_scale(scale, scale).post_translate(0.0, hh as f32), None);

        // 2. Streaklines / trails, batched into one path per colour bucket.
        if let (true, Some(tr)) = (self.lines, &sim.tracers) {
            let trails = matches!(tr.kind, Kind::Trails { .. });
            let fades = if trails { FADE_BUCKETS } else { 1 };
            let mut paths: Vec<PathBuilder> = (0..COLOUR_BUCKETS * fades).map(|_| PathBuilder::new()).collect();
            let u = sim.u_ref.max(1e-6);
            tr.segments(|a, b, fade| {
                if a.y < y0 as Real && b.y < y0 as Real || a.y >= y1 as Real && b.y >= y1 as Real {
                    return;
                }
                let (mx, my) = (0.5 * (a.x + b.x), 0.5 * (a.y + b.y));
                let (ux, uy) = velocity_at(l, mx, my);
                let tcol = ((((ux * ux + uy * uy).sqrt() / u) as f32 - 1.0) / SPEED_SPAN).clamp(-1.0, 1.0);
                let ci = (((tcol + 1.0) * 0.5) * (COLOUR_BUCKETS - 1) as f32).round() as usize;
                let fi = if trails { ((fade as f32 * fades as f32) as usize).min(fades - 1) } else { 0 };
                let pb = &mut paths[ci * fades + fi];
                let (ax, ay) = tf(a.x, a.y);
                let (bx, by) = tf(b.x, b.y);
                pb.move_to(ax, ay);
                pb.line_to(bx, by);
            });
            let width = (w as f32 / 720.0).max(1.0) * if trails { 0.9 } else { 1.0 };
            let stroke = Stroke { width, line_cap: LineCap::Round, ..Default::default() };
            for (k, pb) in paths.into_iter().enumerate() {
                let Some(path) = pb.finish() else { continue };
                let (ci, fi) = (k / fades, k % fades);
                let col = speed_colour(ci as f32 / (COLOUR_BUCKETS - 1) as f32 * 2.0 - 1.0);
                let alpha = if trails { 0.15 + 0.85 * (fi as f32 + 1.0) / fades as f32 } else { 0.92 };
                pm.stroke_path(&path, &paint(rgb(col, alpha)), &stroke, Transform::identity(), None);
            }
        }

        // 3. Obstacles as vectors.
        draw_parts(&mut pm, &sim.parts, &|x, y| tf(x as Real, y as Real), scale, (w as f32 / 620.0).max(1.0));

        // 4. The equations.
        if hh > 0 {
            if let Some(r) = Rect::from_xywh(0.0, 0.0, w as f32, hh as f32) {
                pm.fill_rect(r, &paint(Color::from_rgba8(BG[0], BG[1], BG[2], 255)), Transform::identity(), None);
            }
            let fade_h = (0.6 * Self::em(w as f32, (h - hh) as f32)).max(2.0);
            if let Some(r) = Rect::from_xywh(0.0, hh as f32, w as f32, fade_h) {
                let grad = tiny_skia::LinearGradient::new(
                    tiny_skia::Point::from_xy(0.0, hh as f32),
                    tiny_skia::Point::from_xy(0.0, hh as f32 + fade_h),
                    vec![
                        tiny_skia::GradientStop::new(0.0, Color::from_rgba8(BG[0], BG[1], BG[2], 255)),
                        tiny_skia::GradientStop::new(1.0, Color::from_rgba8(BG[0], BG[1], BG[2], 0)),
                    ],
                    tiny_skia::SpreadMode::Pad,
                    Transform::identity(),
                );
                if let Some(shader) = grad {
                    let p = Paint { shader, anti_alias: true, ..Default::default() };
                    pm.fill_rect(r, &p, Transform::identity(), None);
                }
            }
            self.draw_header(&mut pm, sim, w, h - hh);
        } else {
            self.term_boxes.clear();
        }
        pm
    }

    fn draw_header(&mut self, pm: &mut Pixmap, sim: &Sim, w: usize, field_h: usize) {
        let Some(fonts) = &self.fonts else { return };
        let key = format!("{w}x{field_h}:{:.0}:{:?}:{}", sim.reynolds(), self.highlight, sim.name);
        if self.header_cache.as_ref().is_none_or(|c| c.0 != key) {
            let em = Self::em(w as f32, field_h as f32);
            let hh = self.header_height(w, field_h);
            let mut hp = Pixmap::new(w as u32, hh as u32).expect("header size");
            let ts = Typesetter { fonts, em };
            let mut boxes = Vec::new();
            let fg = hex(TEXT);
            let hi = self.highlight.map(|id| (id, hex(TEXT_HI)));
            let cx = w as f32 / 2.0;
            ts.draw_centered(&mut hp, &mathtex::navier_stokes(), cx, 3.77 * em, fg, hi, &mut boxes);
            ts.draw_centered(&mut hp, &mathtex::continuity(), cx, 5.38 * em, fg, hi, &mut boxes);
            let small = Typesetter { fonts, em: 0.78 * em };
            let re_line = reynolds_line(sim.reynolds());
            small.draw_centered(&mut hp, &re_line, cx, 6.3 * em, hex(TEXT_DIM), None, &mut Vec::new());
            self.header_cache = Some((key, hp, boxes));
        }
        let (_, hp, boxes) = self.header_cache.as_ref().unwrap();
        pm.draw_pixmap(0, 0, hp.as_ref(), &PixmapPaint::default(), Transform::identity(), None);
        self.term_boxes = boxes.clone();
    }
}

pub use crate::bodyart::draw_parts;

/// 3×3 binomial blur: removes the grid-scale checkerboard that finite differences pick up
/// in under-resolved vortex cores.
pub fn smooth3(f: &[Real], nx: usize, ny: usize) -> Vec<Real> {
    use rayon::prelude::*;
    let mut tmp = vec![0.0; f.len()];
    tmp.par_chunks_mut(nx).enumerate().for_each(|(y, row)| {
        let r = &f[y * nx..(y + 1) * nx];
        for x in 0..nx {
            let a = r[x.saturating_sub(1)];
            let b = r[(x + 1).min(nx - 1)];
            row[x] = 0.25 * a + 0.5 * r[x] + 0.25 * b;
        }
    });
    let mut out = vec![0.0; f.len()];
    out.par_chunks_mut(nx).enumerate().for_each(|(y, row)| {
        let (ya, yb) = (y.saturating_sub(1), (y + 1).min(ny - 1));
        for x in 0..nx {
            row[x] = 0.25 * tmp[ya * nx + x] + 0.5 * tmp[y * nx + x] + 0.25 * tmp[yb * nx + x];
        }
    });
    out
}

/// "Re = UL/ν = 3,800"
fn reynolds_line(re: f64) -> Node {
    let rounded = if re >= 1000.0 { (re / 10.0).round() * 10.0 } else { re.round() };
    row(vec![
        t("Re"),
        mathtex::op("="),
        i("UL"),
        t("/"),
        i("ν"),
        mathtex::op("="),
        t(&mathtex::thousands(rounded)),
    ])
}

fn paint(c: Color) -> Paint<'static> {
    mathtex::paint(c)
}

/// Path of a shape in output pixels; `tf` maps cell coordinates to pixels.
pub fn shape_path(s: &Shape, tf: &dyn Fn(f64, f64) -> (f32, f32), scale: f32) -> Option<Path> {
    let mut pb = PathBuilder::new();
    let poly = |pb: &mut PathBuilder, pts: &[(f64, f64)]| {
        for (k, &(x, y)) in pts.iter().enumerate() {
            let (px, py) = tf(x, y);
            if k == 0 {
                pb.move_to(px, py);
            } else {
                pb.line_to(px, py);
            }
        }
        pb.close();
    };
    match *s {
        Shape::Circle { cx, cy, r } => {
            let (px, py) = tf(cx, cy);
            pb.push_circle(px, py, r as f32 * scale);
        }
        Shape::Ellipse { cx, cy, rx, ry, angle } => {
            let (sn, cs) = angle.sin_cos();
            let pts: Vec<(f64, f64)> = (0..256)
                .map(|k| {
                    let a = k as f64 / 256.0 * std::f64::consts::TAU;
                    let (x, y) = (rx * a.cos(), ry * a.sin());
                    (cx + cs * x - sn * y, cy + sn * x + cs * y)
                })
                .collect();
            poly(&mut pb, &pts);
        }
        Shape::Rect { cx, cy, w, h, angle } => {
            let (sn, cs) = angle.sin_cos();
            let pts: Vec<(f64, f64)> = [(-0.5, -0.5), (0.5, -0.5), (0.5, 0.5), (-0.5, 0.5)]
                .iter()
                .map(|&(a, b)| {
                    let (x, y) = (a * w, b * h);
                    (cx + cs * x - sn * y, cy + sn * x + cs * y)
                })
                .collect();
            poly(&mut pb, &pts);
        }
        Shape::RoundRect { cx, cy, w, h, r } => {
            let (x0, y0) = tf(cx - w / 2.0, cy - h / 2.0);
            let (x1, y1) = tf(cx + w / 2.0, cy + h / 2.0);
            let r = (r as f32 * scale).min((x1 - x0) / 2.0).min((y1 - y0) / 2.0);
            let k = 0.5523 * r;
            pb.move_to(x0 + r, y0);
            pb.line_to(x1 - r, y0);
            pb.cubic_to(x1 - r + k, y0, x1, y0 + r - k, x1, y0 + r);
            pb.line_to(x1, y1 - r);
            pb.cubic_to(x1, y1 - r + k, x1 - r + k, y1, x1 - r, y1);
            pb.line_to(x0 + r, y1);
            pb.cubic_to(x0 + r - k, y1, x0, y1 - r + k, x0, y1 - r);
            pb.line_to(x0, y0 + r);
            pb.cubic_to(x0, y0 + r - k, x0 + r - k, y0, x0 + r, y0);
            pb.close();
        }
        Shape::Polygon(ref p) => {
            let pts: Vec<(f64, f64)> = p.iter().map(|q| (q[0], q[1])).collect();
            poly(&mut pb, &pts);
        }
    }
    pb.finish()
}

/// Premultiplied, opaque RGBA → packed RGB.
pub fn to_rgb(pm: &Pixmap) -> Vec<u8> {
    pm.data().chunks_exact(4).flat_map(|p| [p[0], p[1], p[2]]).collect()
}
