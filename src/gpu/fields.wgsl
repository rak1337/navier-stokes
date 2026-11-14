// Turns the solver's macroscopic buffer into two textures the scene shader samples:
//   tvel  (ux/U, uy/U, vorticity L/U, scalar)   scalar = pressure (rho-1)/(U^2) * 3, or a term
//   tink  (dye, dye*hue, temperature, wall smoke)
// The term field is u·T for one term T of the momentum equation, measured with central
// differences exactly as `studio::terms` does on the CPU, in units of U^3/L.

struct FieldP {
    nx: u32, ny: u32, flags: u32, term: u32,
    u_ref: f32, l_ref: f32, nu: f32, cs2: f32,
    gx: f32, gy: f32, g_beta: f32, t_ref: f32,
    grav_x: f32, grav_y: f32, p0: f32, p1: f32,
};

@group(0) @binding(0) var<uniform> q: FieldP;
@group(0) @binding(1) var<storage, read> mac: array<vec4<f32>>;
@group(0) @binding(2) var<storage, read> macp: array<vec4<f32>>;
@group(0) @binding(3) var<storage, read> ink: array<vec4<f32>>;
@group(0) @binding(4) var<storage, read> flags: array<u32>;
@group(0) @binding(5) var tvel: texture_storage_2d<rgba16float, write>;
@group(0) @binding(6) var tink: texture_storage_2d<rgba16float, write>;

fn at(x: i32, y: i32) -> u32 {
    let nx = i32(q.nx);
    let ny = i32(q.ny);
    var xx = clamp(x, 0, nx - 1);
    var yy = clamp(y, 0, ny - 1);
    if ((q.flags & 1u) != 0u) { xx = ((x % nx) + nx) % nx; }
    if ((q.flags & 2u) != 0u) { yy = ((y % ny) + ny) % ny; }
    return u32(yy * nx + xx);
}

fn solid(k: u32) -> bool { return (flags[k] & 1u) != 0u; }

@compute @workgroup_size(16, 16)
fn fields(@builtin(global_invocation_id) g: vec3<u32>) {
    if (g.x >= q.nx || g.y >= q.ny) { return; }
    let x = i32(g.x);
    let y = i32(g.y);
    let k = g.y * q.nx + g.x;
    let kl = at(x - 1, y);
    let kr = at(x + 1, y);
    let ku = at(x, y - 1);
    let kd = at(x, y + 1);
    let m = mac[k];
    let ml = mac[kl];
    let mr = mac[kr];
    let mu = mac[ku];
    let md = mac[kd];
    let u = q.u_ref;
    let l = q.l_ref;
    let is_s = solid(k);
    // Vorticity with obstacle neighbours treated as zero velocity (they hold rest anyway).
    let dux_dy = 0.5 * (md.y - mu.y);
    let duy_dx = 0.5 * (mr.z - ml.z);
    var w = (duy_dx - dux_dy) * l / u;
    if (is_s) { w = 0.0; }
    var scal = (m.x - 1.0) / (3.0 * u * u) * 2.0;
    if (is_s) { scal = 0.0; }

    if (q.term != 255u) {
        var val = 0.0;
        let near = is_s || solid(kl) || solid(kr) || solid(ku) || solid(kd);
        if (!near) {
            let ux = m.y;
            let uy = m.z;
            let dux_dx = 0.5 * (mr.y - ml.y);
            let duy_dy = 0.5 * (md.z - mu.z);
            let lap_x = ml.y + mr.y + mu.y + md.y - 4.0 * ux;
            let lap_y = ml.z + mr.z + mu.z + md.z - 4.0 * uy;
            let sxy = 0.5 * (dux_dy + duy_dx);
            let s_mag = sqrt(2.0 * (dux_dx * dux_dx + duy_dy * duy_dy + 2.0 * sxy * sxy));
            let nu_eff = q.nu + q.cs2 * s_mag;
            let rho = m.x;
            var f = vec2<f32>(q.gx, q.gy);
            if ((q.flags & 16u) != 0u) {
                f += -q.g_beta * (ink[k].z - q.t_ref) * vec2<f32>(q.grav_x, q.grav_y);
            }
            let pv = macp[k];
            let dudt = vec2<f32>(ux - pv.y, uy - pv.z);
            let adv = vec2<f32>(ux * dux_dx + uy * dux_dy, ux * duy_dx + uy * duy_dy);
            let gp = vec2<f32>((mr.x - ml.x) / (6.0 * rho), (md.x - mu.x) / (6.0 * rho));
            let force = f / rho;
            let visc = nu_eff * vec2<f32>(lap_x, lap_y);
            var t = dudt + adv + gp - force - visc;
            switch q.term {
                case 1u: { t = dudt; }
                case 2u: { t = adv; }
                case 3u: { t = gp; }
                case 4u: { t = force; }
                case 5u: { t = visc; }
                default: {}
            }
            val = (ux * t.x + uy * t.y) * l / (u * u * u);
            if (q.term == 6u) { val = (dux_dx + duy_dy) * l / u; }
        }
        scal = val;
    }
    textureStore(tvel, vec2<i32>(x, y), vec4<f32>(m.y / u, m.z / u, w, scal));
    var c = ink[k];
    if (is_s) { c = vec4<f32>(0.0, 0.0, c.z, 0.0); }
    textureStore(tink, vec2<i32>(x, y), c);
}
