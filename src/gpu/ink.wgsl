// Advection-diffusion of the ink field on the GPU: a port of `scalar.rs` with an RK2 backtrace.
// Four channels ride on the flow together:
//   x  dye amount
//   y  dye amount times hue, so the hue survives mixing and the palette can change live
//   z  temperature (the active scalar of thermal scenarios)
//   w  wall smoke, emitted where fluid touches an obstacle
// MacCormack: forward c -> a, backward a -> b, correct (c, a, b) -> b, finish b -> c.

struct InkP {
    nx: u32, ny: u32, flags: u32, p0: u32,
    dt: f32, kappa_d: f32, kappa_t: f32, decay: f32,
    wall_decay: f32, t_solid: f32, t_lo: f32, t_hi: f32,
};
@group(0) @binding(0) var<uniform> q: InkP;
@group(0) @binding(1) var<storage, read> mac: array<vec4<f32>>;
@group(0) @binding(2) var<storage, read> src: array<vec4<f32>>;
@group(0) @binding(3) var<storage, read> aux: array<vec4<f32>>;
@group(0) @binding(4) var<storage, read_write> dst: array<vec4<f32>>;
@group(0) @binding(5) var<storage, read> flags: array<u32>;
@group(0) @binding(6) var<storage, read> fixed: array<vec4<f32>>;

fn wrapi(i: i32, n: i32, per: bool) -> i32 {
    if (per) { return ((i % n) + n) % n; }
    return clamp(i, 0, n - 1);
}

fn at(x: i32, y: i32) -> u32 {
    let nx = i32(q.nx);
    let ny = i32(q.ny);
    return u32(wrapi(y, ny, (q.flags & 2u) != 0u) * nx + wrapi(x, nx, (q.flags & 1u) != 0u));
}

// Ink at (x, y), where y may lie past the first or last row. With held plate temperatures
// (flag 16) the temperature there is the ghost across a wall half a cell outside the edge row,
// t_lo at y = -1/2 and t_hi at y = ny - 1/2, as in `scalar.rs`.
fn inkat(x: i32, y: i32) -> vec4<f32> {
    var v = src[at(x, y)];
    if ((q.flags & 16u) != 0u) {
        if (y < 0) {
            v.z = 2.0 * q.t_lo - v.z;
        } else if (y >= i32(q.ny)) {
            v.z = 2.0 * q.t_hi - v.z;
        }
    }
    return v;
}

fn vel(p: vec2<f32>) -> vec2<f32> {
    let f = floor(p);
    let t = p - f;
    let x = i32(f.x);
    let y = i32(f.y);
    let a = mac[at(x, y)].yz;
    let b = mac[at(x + 1, y)].yz;
    let c = mac[at(x, y + 1)].yz;
    let d = mac[at(x + 1, y + 1)].yz;
    return mix(mix(a, b, t.x), mix(c, d, t.x), t.y);
}

struct S { v: vec4<f32>, lo: vec4<f32>, hi: vec4<f32> };

fn samp(p: vec2<f32>) -> S {
    let f = floor(p);
    let t = p - f;
    let x = i32(f.x);
    let y = i32(f.y);
    let a = inkat(x, y);
    let b = inkat(x + 1, y);
    let c = inkat(x, y + 1);
    let d = inkat(x + 1, y + 1);
    var s: S;
    s.v = mix(mix(a, b, t.x), mix(c, d, t.x), t.y);
    s.lo = min(min(a, b), min(c, d));
    s.hi = max(max(a, b), max(c, d));
    return s;
}

// Departure point of the fluid that arrives at the centre of cell (x, y) after `dt` steps.
fn depart(x: u32, y: u32, dt: f32) -> vec2<f32> {
    let p = vec2<f32>(f32(x), f32(y));
    let mid = p - 0.5 * dt * mac[y * q.nx + x].yz;
    return p - dt * vel(mid);
}

@compute @workgroup_size(16, 16)
fn forward(@builtin(global_invocation_id) g: vec3<u32>) {
    if (g.x >= q.nx || g.y >= q.ny) { return; }
    dst[g.y * q.nx + g.x] = samp(depart(g.x, g.y, q.dt)).v;
}

@compute @workgroup_size(16, 16)
fn backward(@builtin(global_invocation_id) g: vec3<u32>) {
    if (g.x >= q.nx || g.y >= q.ny) { return; }
    dst[g.y * q.nx + g.x] = samp(depart(g.x, g.y, -q.dt)).v;
}

// src = c, aux = a, dst = b. Where the corrected value leaves the range of the forward
// stencil, fall back to the plain semi-Lagrangian value (Selle et al. 2008).
@compute @workgroup_size(16, 16)
fn correct(@builtin(global_invocation_id) g: vec3<u32>) {
    if (g.x >= q.nx || g.y >= q.ny) { return; }
    let k = g.y * q.nx + g.x;
    let s = samp(depart(g.x, g.y, q.dt));
    let a = aux[k];
    let v = a + 0.5 * (src[k] - dst[k]);
    let bad = (v < s.lo) | (v > s.hi);
    dst[k] = select(v, a, bad);
}

fn solid(k: u32) -> bool { return (flags[k] & 1u) != 0u; }

// src = b, dst = c: diffusion, decay, obstacles and sources.
@compute @workgroup_size(16, 16)
fn finish(@builtin(global_invocation_id) g: vec3<u32>) {
    if (g.x >= q.nx || g.y >= q.ny) { return; }
    let x = i32(g.x);
    let y = i32(g.y);
    let k = g.y * q.nx + g.x;
    var c = src[k];
    let kl = at(x - 1, y);
    let kr = at(x + 1, y);
    let ku = at(x, y - 1);
    let kd = at(x, y + 1);
    let lap = src[kl] + src[kr] + inkat(x, y - 1) + inkat(x, y + 1) - 4.0 * c;
    let kd_eff = min(q.kappa_d * q.dt, 0.24);
    let kt_eff = q.kappa_t * q.dt;
    c = c + lap * vec4<f32>(kd_eff, kd_eff, kt_eff, kd_eff);
    let dd = pow(q.decay, q.dt);
    c = vec4<f32>(c.x * dd, c.y * dd, c.z, c.w * pow(q.wall_decay, q.dt));
    let fl = flags[k];
    if ((fl & 1u) != 0u) {
        c = vec4<f32>(0.0, 0.0, q.t_solid, 0.0);
    } else {
        if ((q.flags & 8u) != 0u && (solid(kl) || solid(kr) || solid(ku) || solid(kd))) {
            c.w = 1.0;
        }
    }
    let fx = fixed[k];
    if ((fl & 2u) != 0u) {
        c.x = fx.x;
        c.y = fx.y;
    }
    if ((fl & 4u) != 0u) {
        c.z = fx.z;
    }
    dst[k] = max(c, vec4<f32>(0.0, 0.0, -1e9, 0.0));
}
