// Bloom (soft-knee bright pass, then a dual-filter down/up chain) and the final composite:
// ACES tone mapping, vignette, film grain and sRGB encoding.

struct PostP {
    // One texel of the source texture.
    texel: vec2<f32>,
    threshold: f32,
    knee: f32,
    strength: f32,
    exposure: f32,
    time: f32,
    // 1: the target is not sRGB, so encode here.
    encode: f32,
};

@group(0) @binding(0) var<uniform> pp: PostP;
@group(0) @binding(1) var src: texture_2d<f32>;
@group(0) @binding(2) var lin: sampler;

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

fn tap(uv: vec2<f32>) -> vec3<f32> {
    return textureSampleLevel(src, lin, uv, 0.0).rgb;
}

fn luma(c: vec3<f32>) -> f32 {
    return dot(c, vec3<f32>(0.2126, 0.7152, 0.0722));
}

// Dual-filter downsample (Kawase / Bjørge 2015).
// True where a component is NaN or infinite. A bit test, because fast-math compilers fold
// `x != x` to false.
fn bad(c: vec3<f32>) -> vec3<bool> {
    return (bitcast<vec3<u32>>(c) & vec3<u32>(0x7f800000u)) == vec3<u32>(0x7f800000u);
}

fn down4(uv: vec2<f32>) -> vec3<f32> {
    let h = pp.texel;
    var c = tap(uv) * 4.0;
    c += tap(uv + vec2<f32>(-h.x, -h.y));
    c += tap(uv + vec2<f32>(h.x, -h.y));
    c += tap(uv + vec2<f32>(-h.x, h.y));
    c += tap(uv + vec2<f32>(h.x, h.y));
    return c / 8.0;
}

@fragment
fn fs_bright(i: VOut) -> @location(0) vec4<f32> {
    var c = down4(i.uv);
    c = clamp(select(c, vec3<f32>(0.0), bad(c)), vec3<f32>(0.0), vec3<f32>(64.0));
    let br = max(c.r, max(c.g, c.b));
    var soft = clamp(br - pp.threshold + pp.knee, 0.0, 2.0 * pp.knee);
    soft = soft * soft / (4.0 * pp.knee + 1e-5);
    let w = max(soft, br - pp.threshold) / max(br, 1e-5);
    return vec4<f32>(c * w, 1.0);
}

@fragment
fn fs_down(i: VOut) -> @location(0) vec4<f32> {
    return vec4<f32>(down4(i.uv), 1.0);
}

@fragment
fn fs_up(i: VOut) -> @location(0) vec4<f32> {
    let h = pp.texel;
    var c = tap(i.uv + vec2<f32>(-2.0 * h.x, 0.0));
    c += tap(i.uv + vec2<f32>(-h.x, h.y)) * 2.0;
    c += tap(i.uv + vec2<f32>(0.0, 2.0 * h.y));
    c += tap(i.uv + vec2<f32>(h.x, h.y)) * 2.0;
    c += tap(i.uv + vec2<f32>(2.0 * h.x, 0.0));
    c += tap(i.uv + vec2<f32>(h.x, -h.y)) * 2.0;
    c += tap(i.uv + vec2<f32>(0.0, -2.0 * h.y));
    c += tap(i.uv + vec2<f32>(-h.x, -h.y)) * 2.0;
    return vec4<f32>(c / 12.0 * pp.strength, 1.0);
}

@group(0) @binding(3) var bloom: texture_2d<f32>;

fn aces(x: vec3<f32>) -> vec3<f32> {
    // Narkowicz 2015 fit.
    let a = 2.51;
    let b = 0.03;
    let c = 2.43;
    let d = 0.59;
    let e = 0.14;
    return clamp((x * (a * x + b)) / (x * (c * x + d) + e), vec3<f32>(0.0), vec3<f32>(1.0));
}

fn to_srgb(c: vec3<f32>) -> vec3<f32> {
    let lo = c * 12.92;
    let hi = 1.055 * pow(c, vec3<f32>(1.0 / 2.4)) - 0.055;
    return select(hi, lo, c <= vec3<f32>(0.0031308));
}

fn hash(p: vec2<f32>) -> f32 {
    let q = fract(p * vec2<f32>(0.1031, 0.1030));
    let r = q + dot(q, q.yx + 33.33);
    return fract((r.x + r.y) * r.x);
}

@fragment
fn fs_final(i: VOut) -> @location(0) vec4<f32> {
    let hdr = textureSampleLevel(src, lin, i.uv, 0.0).rgb;
    let bl = textureSampleLevel(bloom, lin, i.uv, 0.0).rgb;
    var c = (hdr + bl * pp.strength) * pp.exposure;
    // A stray NaN would spread through the bloom chain into a black octagon: drop it.
    c = max(select(c, vec3<f32>(0.0), bad(c)), vec3<f32>(0.0));
    c = aces(c);
    let d = length((i.uv - 0.5) * vec2<f32>(1.0, 0.9));
    c *= 1.0 - 0.28 * smoothstep(0.35, 0.85, d);
    var out = c;
    if (pp.encode > 0.5) { out = to_srgb(c); }
    // Grain doubles as dither: no banding in the dark gradients.
    let n = hash(i.pos.xy + vec2<f32>(fract(pp.time * 13.7) * 517.0, fract(pp.time * 7.3) * 211.0)) - 0.5;
    out += vec3<f32>(n * (1.5 / 255.0));
    if (pp.encode <= 0.5) { out = max(out, vec3<f32>(0.0)); }
    return vec4<f32>(out, 1.0);
}
