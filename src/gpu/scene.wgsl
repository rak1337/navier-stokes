// The picture. One full-screen pass paints the flow into a linear HDR target, the particles
// add their light on top, then a second pass lays the obstacles over everything with a rim
// light and a soft drop shadow. Bloom and tone mapping follow in post.wgsl.

struct SceneP {
    // Visible grid rectangle: x0, y0, width, height in cells.
    view: vec4<f32>,
    // nx, ny, parts texture supersampling, unused.
    grid: vec4<f32>,
    // Target width, height in pixels, time in seconds, look.
    target_px: vec4<f32>,
    // Vorticity scale (in U/L), term scale, temperature low, high.
    scales: vec4<f32>,
    // Ink gain, glow underlay, contour strength, hue rotation.
    opts: vec4<f32>,
    // Grid rectangle covered by the view-matched parts texture; z = 0 when there is none.
    prect: vec4<f32>,
};

@group(0) @binding(0) var<uniform> s: SceneP;
@group(0) @binding(1) var tvel: texture_2d<f32>;
@group(0) @binding(2) var tink: texture_2d<f32>;
@group(0) @binding(3) var lin: sampler;

struct VOut {
    @builtin(position) pos: vec4<f32>,
    @location(0) uv: vec2<f32>,
};

@vertex
fn vs_full(@builtin(vertex_index) i: u32) -> VOut {
    let p = vec2<f32>(f32((i << 1u) & 2u), f32(i & 2u));
    var o: VOut;
    o.pos = vec4<f32>(p * 2.0 - 1.0, 0.0, 1.0);
    o.uv = vec2<f32>(p.x, 1.0 - p.y);
    return o;
}

// Cubic B-spline filtering from four bilinear taps (Sigg & Hadwiger 2005): smooth, no
// diamond artefacts from the coarse grid when the view is magnified.
fn cubic(t: texture_2d<f32>, uv: vec2<f32>) -> vec4<f32> {
    let size = s.grid.xy;
    let p = uv * size - 0.5;
    let f = fract(p);
    let i = p - f;
    let f2 = f * f;
    let f3 = f2 * f;
    let w0 = (1.0 - 3.0 * f + 3.0 * f2 - f3) / 6.0;
    let w1 = (4.0 - 6.0 * f2 + 3.0 * f3) / 6.0;
    let w2 = (1.0 + 3.0 * f + 3.0 * f2 - 3.0 * f3) / 6.0;
    let w3 = f3 / 6.0;
    let g0 = w0 + w1;
    let g1 = w2 + w3;
    let h0 = (i - 0.5 + w1 / g0) / size;
    let h1 = (i + 1.5 + w3 / g1) / size;
    let a = textureSampleLevel(t, lin, vec2<f32>(h0.x, h0.y), 0.0);
    let b = textureSampleLevel(t, lin, vec2<f32>(h1.x, h0.y), 0.0);
    let c = textureSampleLevel(t, lin, vec2<f32>(h0.x, h1.y), 0.0);
    let d = textureSampleLevel(t, lin, vec2<f32>(h1.x, h1.y), 0.0);
    return mix(mix(a, b, g1.x), mix(c, d, g1.x), g1.y);
}

// tanh with a clamped argument: Metal's fast-math tanh is (e^2x - 1)/(e^2x + 1), a NaN once
// e^2x overflows, which happens in strong vortex cores.
fn th(x: f32) -> f32 {
    return tanh(clamp(x, -9.0, 9.0));
}

fn grid_uv(uv: vec2<f32>) -> vec2<f32> {
    return (s.view.xy + uv * s.view.zw) / s.grid.xy;
}

// Six-stop cyclic palette for the dye (Obsidian & Gold): gold, ivory, steel, bronze,
// champagne, slate.
fn aurora(h: f32) -> vec3<f32> {
    var c = array<vec3<f32>, 6>(
        vec3<f32>(0.95, 0.68, 0.22),
        vec3<f32>(0.96, 0.92, 0.84),
        vec3<f32>(0.58, 0.65, 0.78),
        vec3<f32>(0.72, 0.42, 0.16),
        vec3<f32>(1.00, 0.84, 0.55),
        vec3<f32>(0.36, 0.45, 0.60),
    );
    let t = fract(h) * 6.0;
    let i = u32(floor(t)) % 6u;
    let j = (i + 1u) % 6u;
    let f = smoothstep(0.0, 1.0, fract(t));
    return mix(c[i], c[j], f);
}

fn inferno(t: f32) -> vec3<f32> {
    let x = clamp(t, 0.0, 1.0);
    let c0 = vec3<f32>(0.0002, 0.0016, -0.0194);
    let c1 = vec3<f32>(0.1065, 0.5639, 3.9327);
    let c2 = vec3<f32>(11.6024, -3.9728, -15.9423);
    let c3 = vec3<f32>(-41.7039, 17.4363, 44.3541);
    let c4 = vec3<f32>(77.1629, -33.4023, -81.8073);
    let c5 = vec3<f32>(-71.3194, 32.6260, 73.2095);
    let c6 = vec3<f32>(25.1311, -12.2426, -23.0703);
    return max(c0 + x * (c1 + x * (c2 + x * (c3 + x * (c4 + x * (c5 + x * c6))))), vec3<f32>(0.0));
}

fn ice(t: f32) -> vec3<f32> {
    let x = clamp(t, 0.0, 1.0);
    // Obsidian -> slate -> ivory -> gold.
    let a = vec3<f32>(0.03, 0.03, 0.03);
    let b = vec3<f32>(0.20, 0.25, 0.33);
    let c = vec3<f32>(0.94, 0.90, 0.82);
    let d = vec3<f32>(1.05, 0.76, 0.30);
    if (x < 0.4) { return mix(a, b, x / 0.4); }
    if (x < 0.75) { return mix(b, c, (x - 0.4) / 0.35); }
    return mix(c, d, (x - 0.75) / 0.25);
}

// Diverging map through the background: negative -> `n`, positive -> `p`.
fn diverge(v: f32, n: vec3<f32>, p: vec3<f32>, bg: vec3<f32>) -> vec3<f32> {
    let a = clamp(abs(v), 0.0, 1.0);
    let k = pow(a, 0.8);
    return mix(bg, select(p, n, v < 0.0), k) * (0.6 + 0.9 * a * a);
}

fn background(uv: vec2<f32>) -> vec3<f32> {
    let d = length((uv - vec2<f32>(0.5, 0.45)) * vec2<f32>(1.2, 1.0));
    let inner = vec3<f32>(0.046, 0.041, 0.036);
    let outer = vec3<f32>(0.012, 0.011, 0.010);
    return mix(inner, outer, smoothstep(0.0, 0.9, d));
}

@fragment
fn fs_scene(i: VOut) -> @location(0) vec4<f32> {
    let uv = i.uv;
    let g = grid_uv(uv);
    let look = u32(s.target_px.w + 0.5);
    let bg = background(uv);
    let v = cubic(tvel, g);
    let c = cubic(tink, g);
    // One texel in grid uv, for gradients of the ink.
    let tx = vec2<f32>(1.0 / s.grid.x, 0.0);
    let ty = vec2<f32>(0.0, 1.0 / s.grid.y);
    let dl = textureSampleLevel(tink, lin, g - tx, 0.0).x;
    let dr = textureSampleLevel(tink, lin, g + tx, 0.0).x;
    let du = textureSampleLevel(tink, lin, g - ty, 0.0).x;
    let dd = textureSampleLevel(tink, lin, g + ty, 0.0).x;
    let wv = v.z / max(s.scales.x, 1e-6);
    // Contour coordinate, with derivatives taken in uniform control flow.
    let cw = wv * 3.0;
    let cfw = max(fwidth(cw), 1e-4);
    let sc = v.w / max(s.scales.y, 1e-9);
    let sfw = max(fwidth(sc * 3.0), 1e-4);

    var col = bg;
    if (look == 0u || look == 1u) {
        // Emissive smoke: the dye sets the hue, the flow sets the brightness. Calm stream stays
        // dim, shear layers and vortex cores glow, and the edges of dye filaments catch light.
        let act = th(abs(wv) * 0.75);
        let dens = clamp(c.x, 0.0, 1.0);
        let hue = c.y / max(c.x, 1e-4) + s.opts.w;
        var ink = aurora(hue);
        if (look == 1u) { ink = mix(vec3<f32>(0.96, 0.92, 0.84), ink, 0.25); }
        let grad = (dr - dl) * (dr - dl) + (dd - du) * (dd - du);
        let rim = th(sqrt(grad) * 6.0);
        let body = dens * (0.11 + 0.95 * act * act);
        // Vorticity sign as a faint warm/cool underglow where there is no dye.
        let gcol = select(vec3<f32>(0.95, 0.62, 0.20), vec3<f32>(0.40, 0.50, 0.66), wv < 0.0);
        col += gcol * act * act * s.opts.y * 0.35 * (1.0 - dens);
        col += ink * (body * 1.25 + rim * 0.6 * (0.08 + act)) * s.opts.x;
        // Smoke shed from the obstacle walls: hot near the surface, cooling as it goes.
        let wall = clamp(c.w, 0.0, 1.0);
        let smoke = mix(vec3<f32>(0.58, 0.64, 0.74), vec3<f32>(1.0, 0.90, 0.72), wall);
        col += smoke * wall * wall * (0.18 + 0.7 * act) * s.opts.x;
    } else if (look == 2u) {
        col = diverge(th(wv * 0.8), vec3<f32>(0.40, 0.50, 0.66), vec3<f32>(0.95, 0.66, 0.22), bg);
        let line = 1.0 - smoothstep(0.0, 1.3, abs(fract(cw + 0.5) - 0.5) / cfw);
        col += vec3<f32>(0.96, 0.92, 0.84) * line * s.opts.z * smoothstep(0.08, 0.5, abs(wv));
    } else if (look == 3u) {
        let sp = length(v.xy);
        col = ice(sp / 1.6) * 0.9;
    } else if (look == 4u) {
        col = diverge(th(v.w * 1.4), vec3<f32>(0.40, 0.50, 0.66), vec3<f32>(0.95, 0.66, 0.22), bg);
    } else if (look == 5u) {
        let t = (c.z - s.scales.z) / max(s.scales.w - s.scales.z, 1e-6);
        col = inferno(t) * 1.1;
        let n = normalize(vec3<f32>((textureSampleLevel(tink, lin, g - tx, 0.0).z - textureSampleLevel(tink, lin, g + tx, 0.0).z) * 6.0,
                                    (textureSampleLevel(tink, lin, g - ty, 0.0).z - textureSampleLevel(tink, lin, g + ty, 0.0).z) * 6.0, 1.0));
        col *= 0.8 + 0.35 * max(dot(n, normalize(vec3<f32>(-0.4, -0.6, 0.7))), 0.0);
    } else {
        col = diverge(th(sc), vec3<f32>(0.40, 0.50, 0.66), vec3<f32>(0.95, 0.66, 0.22), bg);
        let line = 1.0 - smoothstep(0.0, 1.3, abs(fract(sc * 3.0 + 0.5) - 0.5) / sfw);
        col += vec3<f32>(1.0) * line * 0.12 * smoothstep(0.1, 0.6, abs(sc));
    }
    return vec4<f32>(col, 1.0);
}

// ---- Obstacles -----------------------------------------------------------------------------

@group(0) @binding(4) var parts: texture_2d<f32>;
@group(0) @binding(5) var cells: texture_2d<f32>;
@group(0) @binding(6) var pview: texture_2d<f32>;

fn solid_at(g: vec2<f32>) -> vec4<f32> {
    // Designed parts: premultiplied colour, supersampled. Hand-drawn cells: a flat graphite.
    // Where the parts were drawn for this very view, use that: it is sharp at any zoom.
    var p = textureSampleLevel(parts, lin, g, 0.0);
    if (s.prect.z > 0.0) {
        let q = (g * s.grid.xy - s.prect.xy) / s.prect.zw;
        if (all(q >= vec2<f32>(0.0)) && all(q <= vec2<f32>(1.0))) {
            p = textureSampleLevel(pview, lin, q, 0.0);
        }
    }
    let k = smoothstep(0.3, 0.7, textureSampleLevel(cells, lin, g, 0.0).x);
    let c = vec4<f32>(vec3<f32>(0.32, 0.30, 0.28) * k, k);
    return p + c * (1.0 - p.a);
}

@fragment
fn fs_solids(i: VOut) -> @location(0) vec4<f32> {
    let g = grid_uv(i.uv);
    // One output pixel in grid uv.
    let px = s.view.zw / (s.target_px.xy * s.grid.xy);
    let o = solid_at(g);
    let a = o.a;
    // Edge normal from the coverage gradient.
    let ax = solid_at(g + vec2<f32>(px.x * 1.5, 0.0)).a - solid_at(g - vec2<f32>(px.x * 1.5, 0.0)).a;
    let ay = solid_at(g + vec2<f32>(0.0, px.y * 1.5)).a - solid_at(g - vec2<f32>(0.0, px.y * 1.5)).a;
    let grad = vec2<f32>(ax, ay);
    let glen = length(grad);
    let edge = clamp(glen, 0.0, 1.0);
    // Light from the upper left catches the edges that face it. (No normalize: inside a part
    // the gradient is zero, and fast-math rsqrt of zero is a NaN on some GPUs.)
    let facing = clamp(dot(grad, vec2<f32>(0.6, 0.8)) / max(glen, 1e-3), 0.0, 1.0);
    var rgb = o.rgb;
    if (a > 0.001) {
        let base = o.rgb / a;
        let lit = base * (1.0 + 0.06 * (1.0 - g.y)) + vec3<f32>(1.0, 0.90, 0.70) * edge * facing * 0.3;
        rgb = lit * a;
    }
    // Soft drop shadow, offset down and to the right.
    var sh = 0.0;
    let off = vec2<f32>(5.0, 8.0) * px;
    for (var k = 0; k < 8; k++) {
        let ang = f32(k) * 0.785398;
        let r = vec2<f32>(cos(ang), sin(ang)) * px * 7.0;
        sh += solid_at(g - off + r).a;
    }
    sh = sh / 8.0 * 0.55;
    let alpha = a + sh * (1.0 - a);
    return vec4<f32>(rgb, alpha);
}
