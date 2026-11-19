// Tracer particles. Up to 400k massless points ride the flow (RK2 on the bilinear velocity),
// live a few seconds, fade in and out, and are drawn as comets whose length is the distance
// they cover in `trail` solver steps: motion blur, so fast flow reads as fast at any playback
// speed.

struct Particle {
    pos: vec2<f32>,
    vel: vec2<f32>,
    age: f32,
    life: f32,
    seed: u32,
    p0: u32,
};

struct PartP {
    nx: u32, ny: u32, count: u32, frame: u32,
    dt: f32, row0: f32, row1: f32, u_ref: f32,
    flags: u32, live: u32, p1: u32, p2: u32,
};

@group(0) @binding(0) var<uniform> q: PartP;
@group(0) @binding(1) var<storage, read> mac: array<vec4<f32>>;
@group(0) @binding(2) var<storage, read> flags: array<u32>;
@group(0) @binding(3) var<storage, read_write> parts: array<Particle>;

fn pcg(v: u32) -> u32 {
    let s = v * 747796405u + 2891336453u;
    let w = ((s >> ((s >> 28u) + 4u)) ^ s) * 277803737u;
    return (w >> 22u) ^ w;
}

fn rnd(s: ptr<function, u32>) -> f32 {
    *s = pcg(*s);
    return f32(*s >> 8u) / 16777216.0;
}

fn cell(x: i32, y: i32) -> u32 {
    let nx = i32(q.nx);
    let ny = i32(q.ny);
    var xx = clamp(x, 0, nx - 1);
    var yy = clamp(y, 0, ny - 1);
    if ((q.flags & 1u) != 0u) { xx = ((x % nx) + nx) % nx; }
    if ((q.flags & 2u) != 0u) { yy = ((y % ny) + ny) % ny; }
    return u32(yy * nx + xx);
}

fn vel(p: vec2<f32>) -> vec2<f32> {
    let f = floor(p);
    let t = p - f;
    let x = i32(f.x);
    let y = i32(f.y);
    let a = mac[cell(x, y)].yz;
    let b = mac[cell(x + 1, y)].yz;
    let c = mac[cell(x, y + 1)].yz;
    let d = mac[cell(x + 1, y + 1)].yz;
    return mix(mix(a, b, t.x), mix(c, d, t.x), t.y);
}

fn spawn(i: u32, pt: ptr<function, Particle>) {
    var s = pcg(i * 9781u + q.frame * 6271u + (*pt).seed);
    var pos = vec2<f32>(0.0);
    for (var k = 0; k < 4; k++) {
        pos = vec2<f32>(rnd(&s) * f32(q.nx), q.row0 + rnd(&s) * (q.row1 - q.row0));
        if ((flags[cell(i32(pos.x), i32(pos.y))] & 1u) == 0u) { break; }
    }
    (*pt).pos = pos;
    (*pt).vel = vec2<f32>(0.0);
    (*pt).age = 0.0;
    (*pt).life = 90.0 + 270.0 * rnd(&s);
    (*pt).seed = s;
}

@compute @workgroup_size(256)
fn advect(@builtin(global_invocation_id) g: vec3<u32>) {
    let i = g.x;
    if (i >= q.count) { return; }
    var pt = parts[i];
    if (i >= q.live) {
        pt.age = pt.life + 1.0;
        parts[i] = pt;
        return;
    }
    pt.age += 1.0;
    let nx = f32(q.nx);
    let ny = f32(q.ny);
    let out = pt.pos.x < 0.0 || pt.pos.x >= nx || pt.pos.y < 0.0 || pt.pos.y >= ny
        || pt.pos.y < q.row0 - 2.0 || pt.pos.y > q.row1 + 2.0;
    if (pt.age > pt.life || out || pt.life <= 0.0) {
        spawn(i, &pt);
        parts[i] = pt;
        return;
    }
    let v1 = vel(pt.pos);
    let mid = pt.pos + 0.5 * q.dt * v1;
    let v2 = vel(mid);
    var np = pt.pos + q.dt * v2;
    if ((q.flags & 1u) != 0u) { np.x = np.x - nx * floor(np.x / nx); }
    if ((q.flags & 2u) != 0u) { np.y = np.y - ny * floor(np.y / ny); }
    let inside = np.x >= 0.0 && np.x < nx && np.y >= 0.0 && np.y < ny;
    if (inside && (flags[cell(i32(np.x), i32(np.y))] & 1u) != 0u) {
        // Hit an obstacle (bilinear velocity is not exactly zero at the wall): retire it.
        pt.age = pt.life + 1.0;
    }
    // Velocity per solver step, so the comets look the same at any playback speed.
    pt.vel = v2;
    pt.pos = np;
    parts[i] = pt;
}

// ---- Drawing -------------------------------------------------------------------------------

struct DrawP {
    // Grid rectangle in view: x0, y0, width, height (cells).
    view: vec4<f32>,
    // Target size in pixels, comet width in pixels, brightness.
    target_w: f32, target_h: f32, width: f32, gain: f32,
    // Reference speed, comet length in solver steps, colour mode, time in seconds.
    u_ref: f32, trail: f32, colour: u32, time: f32,
};

@group(0) @binding(0) var<uniform> d: DrawP;
@group(0) @binding(1) var<storage, read> draw_parts: array<Particle>;

struct VOut {
    @builtin(position) pos: vec4<f32>,
    @location(0) uv: vec2<f32>,
    @location(1) col: vec4<f32>,
    @location(2) len: f32,
};

fn palette(s: f32) -> vec3<f32> {
    // Obsidian & Gold: steel -> ivory -> gold with speed.
    let a = vec3<f32>(0.40, 0.45, 0.54);
    let b = vec3<f32>(0.94, 0.90, 0.82);
    let c = vec3<f32>(0.95, 0.68, 0.22);
    if (s < 0.5) { return mix(a, b, s * 2.0); }
    return mix(b, c, s * 2.0 - 1.0);
}

@vertex
fn vs(@builtin(vertex_index) vi: u32, @builtin(instance_index) ii: u32) -> VOut {
    let pt = draw_parts[ii];
    var o: VOut;
    let fade = clamp(pt.age / 20.0, 0.0, 1.0) * clamp((pt.life - pt.age) / 30.0, 0.0, 1.0);
    if (fade <= 0.0) {
        o.pos = vec4<f32>(2.0, 2.0, 0.0, 1.0);
        return o;
    }
    // Pixels per cell.
    let sx = d.target_w / d.view.z;
    let sy = d.target_h / d.view.w;
    // Cell centres sit at integer positions in the solver, at +0.5 in the textures.
    let head = (pt.pos + 0.5 - d.view.xy) * vec2<f32>(sx, sy);
    let travel = pt.vel * d.trail * vec2<f32>(sx, sy);
    let len = length(travel);
    var dir = vec2<f32>(1.0, 0.0);
    if (len > 1e-4) { dir = travel / len; }
    let nrm = vec2<f32>(-dir.y, dir.x);
    let hw = 0.5 * d.width + 0.75;
    // Quad from tail to head, padded by the half width at both ends.
    let corners = array<vec2<f32>, 6>(
        vec2<f32>(0.0, -1.0), vec2<f32>(1.0, -1.0), vec2<f32>(1.0, 1.0),
        vec2<f32>(0.0, -1.0), vec2<f32>(1.0, 1.0), vec2<f32>(0.0, 1.0),
    );
    let c = corners[vi];
    let along = -hw + c.x * (len + 2.0 * hw);
    let px = head - dir * len + dir * along + nrm * (c.y * hw);
    o.pos = vec4<f32>(px.x / d.target_w * 2.0 - 1.0, 1.0 - px.y / d.target_h * 2.0, 0.0, 1.0);
    // uv.x: distance along the comet in pixels from its tail; uv.y: across, in pixels.
    o.uv = vec2<f32>(along, c.y * hw);
    let speed = length(pt.vel) / max(d.u_ref, 1e-6);
    let s = clamp(speed * 0.55, 0.0, 1.0);
    var col = palette(s);
    if (d.colour == 1u) { col = vec3<f32>(0.85, 0.90, 1.0); }
    // Slow water is dark, fast water glows.
    o.col = vec4<f32>(col * d.gain * fade * (0.03 + 1.5 * s * s * s), 1.0);
    o.len = len;
    return o;
}

@fragment
fn fs(i: VOut) -> @location(0) vec4<f32> {
    let hw = 0.5 * d.width;
    // Capsule distance from the segment [0, len] on the axis.
    let ax = clamp(i.uv.x, 0.0, i.len);
    let dist = length(vec2<f32>(i.uv.x - ax, i.uv.y));
    let edge = 1.0 - smoothstep(hw - 0.6, hw + 0.6, dist);
    // Brighter at the head, a tail that fades out.
    let t = select(1.0, clamp(i.uv.x / max(i.len, 1e-3), 0.0, 1.0), i.len > 0.5);
    let along = t * t * t;
    // Spread the same energy over a longer comet, so fast particles do not flare.
    let spread = 1.0 / (1.0 + 0.03 * i.len);
    let a = edge * along * spread;
    return vec4<f32>(i.col.rgb * a, a);
}
