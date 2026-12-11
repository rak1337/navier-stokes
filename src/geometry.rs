//! Obstacle geometry: analytic shapes, NACA airfoils, a top-down race car, city blocks and
//! masks loaded from images. Shapes are rasterised by testing cell centres.

use std::path::Path;

#[derive(Clone, Debug)]
pub enum Shape {
    Circle { cx: f64, cy: f64, r: f64 },
    /// `angle` in radians, rotating the shape about its centre.
    Ellipse { cx: f64, cy: f64, rx: f64, ry: f64, angle: f64 },
    Rect { cx: f64, cy: f64, w: f64, h: f64, angle: f64 },
    /// Axis-aligned rectangle with corners rounded to radius `r`.
    RoundRect { cx: f64, cy: f64, w: f64, h: f64, r: f64 },
    Polygon(Vec<[f64; 2]>),
}

/// What a shape is, so a renderer can draw it in the right style.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Role {
    /// Machined metal: the bluff bodies.
    Body,
    /// A wing section in painted composite.
    Foil,
    /// A flat roof seen from above, with parapet and rooftop plant.
    Building,
    /// Gloss-painted bodywork of the car.
    Paint,
    /// The car's matte carbon floor.
    Floor,
    /// Carbon-fibre wing elements and endplates.
    Wing,
    Tyre,
    /// Carbon suspension arms.
    Arm,
    Cockpit,
    /// Titanium halo, drawn as a stroke.
    Halo,
    Helmet,
    /// Livery colour.
    Accent,
    /// Pinstripes and small marks.
    Detail,
}

/// A drawable piece of an obstacle. `solid` parts are rasterised into the flow; the others
/// are decoration drawn on top.
#[derive(Clone, Debug)]
pub struct Part {
    pub shape: Shape,
    pub role: Role,
    pub solid: bool,
}

impl Part {
    pub fn body(shape: Shape) -> Part {
        Part { shape, role: Role::Body, solid: true }
    }

    pub fn solid(shape: Shape, role: Role) -> Part {
        Part { shape, role, solid: true }
    }
}

/// Solid cells of the solid parts.
pub fn rasterize_parts(parts: &[Part], nx: usize, ny: usize) -> Vec<bool> {
    let shapes: Vec<Shape> = parts.iter().filter(|p| p.solid).map(|p| p.shape.clone()).collect();
    rasterize(&shapes, nx, ny)
}

fn rot(x: f64, y: f64, a: f64) -> (f64, f64) {
    let (s, c) = a.sin_cos();
    (c * x - s * y, s * x + c * y)
}

fn point_in_polygon(p: &[[f64; 2]], x: f64, y: f64) -> bool {
    let mut inside = false;
    let mut j = p.len() - 1;
    for i in 0..p.len() {
        let (xi, yi) = (p[i][0], p[i][1]);
        let (xj, yj) = (p[j][0], p[j][1]);
        if (yi > y) != (yj > y) && x < (xj - xi) * (y - yi) / (yj - yi) + xi {
            inside = !inside;
        }
        j = i;
    }
    inside
}

impl Shape {
    pub fn rect(cx: f64, cy: f64, w: f64, h: f64) -> Shape {
        Shape::Rect { cx, cy, w, h, angle: 0.0 }
    }

    pub fn contains(&self, x: f64, y: f64) -> bool {
        match *self {
            Shape::Circle { cx, cy, r } => (x - cx).powi(2) + (y - cy).powi(2) <= r * r,
            Shape::Ellipse { cx, cy, rx, ry, angle } => {
                let (dx, dy) = rot(x - cx, y - cy, -angle);
                (dx / rx).powi(2) + (dy / ry).powi(2) <= 1.0
            }
            Shape::Rect { cx, cy, w, h, angle } => {
                let (dx, dy) = rot(x - cx, y - cy, -angle);
                dx.abs() <= w / 2.0 && dy.abs() <= h / 2.0
            }
            Shape::RoundRect { cx, cy, w, h, r } => {
                let dx = (x - cx).abs() - (w / 2.0 - r);
                let dy = (y - cy).abs() - (h / 2.0 - r);
                if dx > r || dy > r {
                    false
                } else if dx <= 0.0 || dy <= 0.0 {
                    true
                } else {
                    dx * dx + dy * dy <= r * r
                }
            }
            Shape::Polygon(ref p) => point_in_polygon(p, x, y),
        }
    }

    /// Axis-aligned bounding box `[xmin, ymin, xmax, ymax]`.
    pub fn bounds(&self) -> [f64; 4] {
        match *self {
            Shape::Circle { cx, cy, r } => [cx - r, cy - r, cx + r, cy + r],
            Shape::Ellipse { cx, cy, rx, ry, .. } => {
                let r = rx.max(ry);
                [cx - r, cy - r, cx + r, cy + r]
            }
            Shape::Rect { cx, cy, w, h, .. } => {
                let r = 0.5 * (w * w + h * h).sqrt();
                [cx - r, cy - r, cx + r, cy + r]
            }
            Shape::RoundRect { cx, cy, w, h, .. } => [cx - w / 2.0, cy - h / 2.0, cx + w / 2.0, cy + h / 2.0],
            Shape::Polygon(ref p) => p.iter().fold(
                [f64::MAX, f64::MAX, f64::MIN, f64::MIN],
                |b, q| [b[0].min(q[0]), b[1].min(q[1]), b[2].max(q[0]), b[3].max(q[1])],
            ),
        }
    }

    /// NACA 4-digit airfoil (e.g. "2412") with chord `chord` cells, its quarter-chord point at
    /// (qx, qy), pitched nose-up by `aoa_deg` for a flow travelling in +x.
    pub fn naca4(code: &str, chord: f64, qx: f64, qy: f64, aoa_deg: f64) -> Result<Shape, String> {
        let d: Vec<u32> = code.chars().filter_map(|c| c.to_digit(10)).collect();
        if d.len() != 4 || code.len() != 4 {
            return Err(format!("NACA code must be 4 digits, got {code:?}"));
        }
        let m = d[0] as f64 / 100.0;
        let p = d[1] as f64 / 10.0;
        let t = (d[2] * 10 + d[3]) as f64 / 100.0;
        let n = 120;
        let mut upper = Vec::with_capacity(n + 1);
        let mut lower = Vec::with_capacity(n + 1);
        for k in 0..=n {
            let beta = std::f64::consts::PI * k as f64 / n as f64;
            let x = 0.5 * (1.0 - beta.cos());
            let yt = 5.0
                * t
                * (0.2969 * x.sqrt() - 0.1260 * x - 0.3516 * x * x + 0.2843 * x.powi(3)
                    - 0.1036 * x.powi(4));
            let (yc, dyc) = if m == 0.0 || p == 0.0 {
                (0.0, 0.0)
            } else if x < p {
                (m / (p * p) * (2.0 * p * x - x * x), 2.0 * m / (p * p) * (p - x))
            } else {
                (
                    m / ((1.0 - p).powi(2)) * ((1.0 - 2.0 * p) + 2.0 * p * x - x * x),
                    2.0 * m / ((1.0 - p).powi(2)) * (p - x),
                )
            };
            let th = dyc.atan();
            upper.push([x - yt * th.sin(), yc + yt * th.cos()]);
            lower.push([x + yt * th.sin(), yc - yt * th.cos()]);
        }
        lower.reverse();
        let a = -aoa_deg.to_radians(); // clockwise in a y-up frame lifts the nose
        let pts = upper
            .into_iter()
            .chain(lower)
            .map(|[x, y]| {
                let (rx, ry) = rot((x - 0.25) * chord, y * chord, a);
                [qx + rx, qy - ry] // flip to the y-down grid
            })
            .collect();
        Ok(Shape::Polygon(pts))
    }
}

/// Cells whose centres fall inside any shape.
pub fn rasterize(shapes: &[Shape], nx: usize, ny: usize) -> Vec<bool> {
    let mut m = vec![false; nx * ny];
    for s in shapes {
        let b = s.bounds();
        let x0 = (b[0].floor().max(0.0)) as usize;
        let y0 = (b[1].floor().max(0.0)) as usize;
        let x1 = (b[2].ceil().max(0.0) as usize).min(nx);
        let y1 = (b[3].ceil().max(0.0) as usize).min(ny);
        for y in y0..y1 {
            for x in x0..x1 {
                if s.contains(x as f64 + 0.5, y as f64 + 0.5) {
                    m[y * nx + x] = true;
                }
            }
        }
    }
    m
}

/// Load an obstacle mask from an image: dark or opaque pixels are solid. When `nx` is given
/// the image is resampled to that width keeping its aspect ratio.
pub fn mask_from_image(path: &Path, nx: Option<usize>) -> Result<(Vec<bool>, usize, usize), String> {
    let img = image::open(path)
        .map_err(|e| format!("cannot read mask {}: {e}", path.display()))?
        .to_rgba8();
    let (w, h) = (img.width() as usize, img.height() as usize);
    let nx = nx.unwrap_or(w);
    let ny = ((h as f64) * nx as f64 / w as f64).round().max(3.0) as usize;
    let mut m = vec![false; nx * ny];
    for y in 0..ny {
        for x in 0..nx {
            let sx = ((x as f64 + 0.5) * w as f64 / nx as f64) as u32;
            let sy = ((y as f64 + 0.5) * h as f64 / ny as f64) as u32;
            let p = img.get_pixel(sx.min(w as u32 - 1), sy.min(h as u32 - 1)).0;
            let lum = 0.299 * p[0] as f64 + 0.587 * p[1] as f64 + 0.114 * p[2] as f64;
            m[y * nx + x] = p[3] > 127 && lum < 128.0;
        }
    }
    Ok((m, nx, ny))
}

/// Chaikin corner cutting: rounds a closed polygon, `n` times.
pub fn smooth_polygon(mut p: Vec<[f64; 2]>, n: usize) -> Vec<[f64; 2]> {
    for _ in 0..n {
        let m = p.len();
        let mut q = Vec::with_capacity(2 * m);
        for i in 0..m {
            let (a, b) = (p[i], p[(i + 1) % m]);
            q.push([0.75 * a[0] + 0.25 * b[0], 0.75 * a[1] + 0.25 * b[1]]);
            q.push([0.25 * a[0] + 0.75 * b[0], 0.25 * a[1] + 0.75 * b[1]]);
        }
        p = q;
    }
    p
}

/// A thin bar from `a` to `b`.
pub fn bar(a: [f64; 2], b: [f64; 2], thick: f64) -> Shape {
    let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
    Shape::Rect {
        cx: 0.5 * (a[0] + b[0]),
        cy: 0.5 * (a[1] + b[1]),
        w: (dx * dx + dy * dy).sqrt(),
        h: thick,
        angle: dy.atan2(dx),
    }
}

/// Closed Catmull–Rom spline through `pts`, `n` samples per segment: smooth outlines from a
/// handful of design points.
pub fn spline(pts: &[[f64; 2]], n: usize) -> Vec<[f64; 2]> {
    let m = pts.len();
    let mut out = Vec::with_capacity(m * n);
    for i in 0..m {
        let (p0, p1, p2, p3) = (pts[(i + m - 1) % m], pts[i], pts[(i + 1) % m], pts[(i + 2) % m]);
        for k in 0..n {
            let t = k as f64 / n as f64;
            let (t2, t3) = (t * t, t * t * t);
            let f = |a: f64, b: f64, c: f64, d: f64| 0.5 * (2.0 * b + (c - a) * t + (2.0 * a - 5.0 * b + 4.0 * c - d) * t2 + (3.0 * b - a - 3.0 * c + d) * t3);
            out.push([f(p0[0], p1[0], p2[0], p3[0]), f(p0[1], p1[1], p2[1], p3[1])]);
        }
    }
    out
}

/// Top-down open-wheel race car, nose pointing up the screen (−y). `nose` is the (x, y) of the
/// nose tip and `length` the distance in cells from the nose to the back of the rear wing. The
/// car is about 0.48 `length` wide. Parts come in drawing order: floor, arms, wings, tyres,
/// bodywork, then the non-solid livery, cockpit, halo, helmet and pinstripes.
pub fn race_car(nose: [f64; 2], length: f64) -> Vec<Part> {
    let at = |u: f64, v: f64| [nose[0] + u * length, nose[1] + v * length];
    let rr = |u: f64, v: f64, w: f64, h: f64, r: f64| Shape::RoundRect {
        cx: nose[0] + u * length,
        cy: nose[1] + v * length,
        w: w * length,
        h: h * length,
        r: r * length,
    };
    // A left-right symmetric outline from its right half, nose to tail.
    let mirror = |half: &[(f64, f64)], n: usize| {
        let mut p: Vec<[f64; 2]> = half.iter().map(|&(u, v)| at(u, v)).collect();
        p.extend(half.iter().rev().map(|&(u, v)| at(-u, v)));
        Shape::Polygon(spline(&p, n))
    };
    // A wing element across the car: leading edge at v0 + sweep·(u/half)², chord `c`.
    let element = |half: f64, v0: f64, sweep: f64, c: f64| {
        let n = 32;
        let le = |u: f64| v0 + sweep * (u / half).powi(2);
        let mut p: Vec<[f64; 2]> = (0..=n).map(|k| -half + 2.0 * half * k as f64 / n as f64).map(|u| at(u, le(u))).collect();
        p.extend((0..=n).rev().map(|k| -half + 2.0 * half * k as f64 / n as f64).map(|u| {
            let taper = 1.0 - 0.25 * (u / half).powi(4);
            at(u, le(u) + c * taper)
        }));
        Shape::Polygon(p)
    };
    let solid = |shape, role| Part { shape, role, solid: true };
    let deco = |shape, role| Part { shape, role, solid: false };
    let mut v = Vec::new();

    // Floor: the wide carbon plank under the sidepods, with the diffuser at the back.
    v.push(solid(
        mirror(&[(0.03, 0.30), (0.075, 0.37), (0.142, 0.43), (0.148, 0.55), (0.14, 0.70), (0.12, 0.79), (0.098, 0.86), (0.085, 0.925)], 10),
        Role::Floor,
    ));
    // Wishbones, two per wheel, and a pushrod.
    for s in [-1.0, 1.0] {
        for (a, b) in [
            ((0.16, 0.225), (0.032, 0.20)),
            ((0.16, 0.295), (0.036, 0.29)),
            ((0.155, 0.83), (0.085, 0.80)),
            ((0.155, 0.905), (0.06, 0.885)),
        ] {
            v.push(solid(bar(at(s * a.0, a.1), at(s * b.0, b.1), 0.008 * length), Role::Arm));
        }
        v.push(deco(bar(at(s * 0.15, 0.255), at(s * 0.04, 0.32), 0.006 * length), Role::Arm));
    }
    // Front wing: two swept elements and endplates; rear wing: main plane, flap, endplates.
    v.push(solid(element(0.228, 0.064, -0.006, 0.02), Role::Wing));
    v.push(solid(element(0.222, 0.092, 0.012, 0.016), Role::Wing));
    v.push(solid(rr(0.0, 0.966, 0.385, 0.022, 0.006), Role::Wing));
    v.push(solid(rr(0.0, 0.988, 0.37, 0.014, 0.005), Role::Wing));
    for s in [-1.0, 1.0] {
        v.push(solid(rr(s * 0.233, 0.09, 0.012, 0.1, 0.006), Role::Wing));
        v.push(solid(rr(s * 0.19, 0.975, 0.014, 0.075, 0.006), Role::Wing));
    }
    for s in [-1.0, 1.0] {
        v.push(solid(rr(s * 0.2, 0.262, 0.085, 0.145, 0.022), Role::Tyre));
        v.push(solid(rr(s * 0.2, 0.868, 0.093, 0.158, 0.024), Role::Tyre));
    }
    // Bodywork: nose, monocoque, sidepods with their undercut, the coke-bottle taper and
    // engine cover, as one spline. Then the gearbox and the mirrors on their stalks.
    v.push(solid(
        mirror(
            &[
                (0.007, 0.0),
                (0.016, 0.018),
                (0.023, 0.07),
                (0.029, 0.16),
                (0.035, 0.25),
                (0.044, 0.32),
                (0.056, 0.37),
                (0.08, 0.405),
                (0.118, 0.43),
                (0.131, 0.47),
                (0.131, 0.54),
                (0.121, 0.62),
                (0.099, 0.70),
                (0.072, 0.78),
                (0.052, 0.85),
                (0.043, 0.905),
                (0.032, 0.945),
            ],
            12,
        ),
        Role::Paint,
    ));
    v.push(solid(rr(0.0, 0.94, 0.07, 0.05, 0.014), Role::Paint));
    for s in [-1.0, 1.0] {
        v.push(solid(bar(at(s * 0.045, 0.372), at(s * 0.08, 0.36), 0.006 * length), Role::Paint));
        let m = at(s * 0.088, 0.358);
        v.push(solid(Shape::Ellipse { cx: m[0], cy: m[1], rx: 0.018 * length, ry: 0.0085 * length, angle: s * 0.12 }, Role::Paint));
    }
    // Livery: a gold sweep over each sidepod, the nose tip, wing flap edges and the rain light.
    for s in [-1.0, 1.0] {
        let band: Vec<(f64, f64)> = vec![(0.066, 0.425), (0.112, 0.45), (0.122, 0.52), (0.104, 0.64), (0.072, 0.74), (0.064, 0.735), (0.094, 0.635), (0.108, 0.525), (0.1, 0.462), (0.06, 0.437)];
        let pts: Vec<[f64; 2]> = band.iter().map(|&(u, w)| at(s * u, w)).collect();
        v.push(deco(Shape::Polygon(spline(&pts, 8)), Role::Accent));
        v.push(deco(rr(s * 0.105, 0.448, 0.034, 0.011, 0.005), Role::Cockpit));
    }
    v.push(deco(mirror(&[(0.006, 0.002), (0.013, 0.016), (0.017, 0.045), (0.0, 0.05)], 6), Role::Accent));
    v.push(deco(rr(0.0, 0.1015, 0.36, 0.0035, 0.0017), Role::Accent));
    v.push(deco(rr(0.0, 0.9935, 0.33, 0.003, 0.0015), Role::Accent));
    v.push(deco(rr(0.0, 0.962, 0.016, 0.007, 0.003), Role::Accent));
    // Cockpit, airbox, halo and helmet.
    v.push(deco(rr(0.0, 0.405, 0.052, 0.12, 0.026), Role::Cockpit));
    v.push(deco(rr(0.0, 0.482, 0.026, 0.03, 0.011), Role::Cockpit));
    v.push(deco(rr(0.0, 0.402, 0.066, 0.104, 0.03), Role::Halo));
    v.push(deco(bar(at(0.0, 0.34), at(0.0, 0.352), 0.007 * length), Role::Halo));
    let hc = at(0.0, 0.432);
    v.push(deco(Shape::Circle { cx: hc[0], cy: hc[1], r: 0.02 * length }, Role::Helmet));
    // Pinstripes along the nose and the engine cover.
    v.push(deco(rr(0.0, 0.2, 0.0022, 0.24, 0.0011), Role::Detail));
    v.push(deco(rr(0.0, 0.70, 0.0026, 0.4, 0.0013), Role::Detail));
    v
}

/// Side section of a ground-effect race car, nose pointing left (−x), on a road whose surface
/// is the line y = `ground` (y down). `x0` is the x of the nose, `length` the distance from
/// there to the back of the rear wing, and `ride` the smallest gap between the underbody and
/// the road, as a fraction of `length`.
///
/// The section is cut through a sidepod, which on the venturi cars of the late 1970s was an
/// inverted wing: here a NACA 4412 turned upside down, 0.88 L long and raked 9° nose-down, so
/// that its throat runs closest to the road and the rising underside behind it is the
/// diffuser. A two-element inverted rear wing sits on a pylon above the tail.
///
/// The wheels are outboard of the section, so they are drawn but are not solid: the flow in
/// this plane passes under the body between them. They stand on the road whatever `ride` is,
/// and raising the ride height lifts everything else.
pub fn race_car_side(x0: f64, ground: f64, length: f64, ride: f64) -> Vec<Part> {
    // (u, v): distance behind the nose and height above the road, in car lengths.
    let at = |u: f64, v: f64| [x0 + u * length, ground - v * length];
    let solid = |shape, role| Part { shape, role, solid: true };
    let deco = |shape, role| Part { shape, role, solid: false };
    // An inverted NACA polygon: leading edge at (u, v), chord c, trailing edge raised by `deg`.
    let element = |code: &str, u: f64, v: f64, c: f64, deg: f64| -> Vec<[f64; 2]> {
        let q = at(u + 0.25 * c * deg.to_radians().cos(), v + 0.25 * c * deg.to_radians().sin());
        match Shape::naca4(code, c * length, q[0], q[1], deg).expect("valid NACA code") {
            Shape::Polygon(p) => p.into_iter().map(|[x, y]| [x, 2.0 * q[1] - y]).collect(),
            _ => unreachable!("naca4 returns a polygon"),
        }
    };
    let mut v = Vec::new();
    // Wheels first, so the section is drawn over them.
    for u in [0.16, 0.78] {
        let c = at(u, 0.062);
        v.push(deco(Shape::Circle { cx: c[0], cy: c[1], r: 0.062 * length }, Role::Tyre));
    }
    // The sidepod, lowered until its lowest point is `ride` above the road.
    let (chord, rake) = (0.88, 9.0f64);
    let body = element("4412", 0.0, 0.5, chord, rake);
    let low = body.iter().map(|p| p[1]).fold(f64::MIN, f64::max);
    let drop = (ground - ride * length - low) / length;
    v.push(solid(Shape::Polygon(body.into_iter().map(|[x, y]| [x, y + drop * length]).collect()), Role::Paint));
    // Height of the trailing edge above the road.
    let tail = 0.5 + chord * rake.to_radians().sin() - drop;
    // The skid block under the throat, drawn over the underbody.
    let a = at(0.2, ride);
    let b = at(0.4, ride);
    v.push(deco(Shape::Rect { cx: 0.5 * (a[0] + b[0]), cy: a[1] - 0.003 * length, w: b[0] - a[0], h: 0.006 * length, angle: 0.0 }, Role::Floor));
    // Rear wing: main plane and flap, on a pylon from the tail.
    v.push(solid(Shape::Polygon(element("6409", 0.83, tail + 0.06, 0.11, 6.0)), Role::Wing));
    v.push(solid(Shape::Polygon(element("6409", 0.935, tail + 0.085, 0.06, 22.0)), Role::Wing));
    v.push(solid(bar(at(0.85, tail - 0.02), at(0.85, tail + 0.065), 0.01 * length), Role::Wing));
    v
}

/// A deterministic, jittered grid of buildings between x0 and x1 (plan view).
pub fn city_blocks(nx: usize, ny: usize, x0: f64, x1: f64, size: f64, seed: u64, density: f64) -> Vec<Shape> {
    let mut rng = Lcg(seed);
    let mut v = Vec::new();
    let pitch = size * 2.1;
    let mut x = x0;
    while x < x1 {
        let mut y = pitch * 0.6;
        while y < ny as f64 - pitch * 0.5 {
            if rng.uniform() > 1.0 - density {
                let w = size * (0.55 + 0.6 * rng.uniform());
                let h = size * (0.55 + 0.6 * rng.uniform());
                let jx = (rng.uniform() - 0.5) * size * 0.4;
                let jy = (rng.uniform() - 0.5) * size * 0.4;
                let angle = if rng.uniform() < 0.25 { (rng.uniform() - 0.5) * 0.8 } else { 0.0 };
                v.push(Shape::Rect { cx: x + jx, cy: y + jy, w, h, angle });
            }
            y += pitch;
        }
        x += pitch;
    }
    let _ = nx;
    v
}

/// Tiny deterministic generator so scenarios are reproducible without a rand dependency.
pub struct Lcg(pub u64);

impl Lcg {
    /// Uniform in [0, 1).
    pub fn uniform(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn circle_area_matches() {
        let m = rasterize(&[Shape::Circle { cx: 50.0, cy: 50.0, r: 20.0 }], 100, 100);
        let n = m.iter().filter(|&&s| s).count() as f64;
        let exact = std::f64::consts::PI * 400.0;
        assert!((n - exact).abs() / exact < 0.02);
    }

    #[test]
    fn naca_thickness() {
        let s = Shape::naca4("0012", 100.0, 50.0, 50.0, 0.0).unwrap();
        let b = s.bounds();
        assert!((b[2] - b[0] - 100.0).abs() < 0.5, "chord");
        assert!((b[3] - b[1] - 12.0).abs() < 0.5, "12% thickness");
        assert!(Shape::naca4("12", 1.0, 0.0, 0.0, 0.0).is_err());
    }

    #[test]
    fn race_car_fits_its_length() {
        let m = rasterize_parts(&race_car([100.0, 50.0], 200.0), 200, 300);
        let rows: Vec<usize> = (0..300).filter(|y| (0..200).any(|x| m[y * 200 + x])).collect();
        let span = rows.last().unwrap() - rows.first().unwrap() + 1;
        assert!((195..=202).contains(&span), "span {span}");
    }
}
