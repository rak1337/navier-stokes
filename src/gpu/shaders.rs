//! WGSL sources. The lattice Boltzmann kernel is generated here with the nine directions
//! unrolled and the lattice constants written in as literals, so the GPU compiler keeps every
//! population in a register. It is a line-by-line port of [`crate::lbm::Lbm::step`].

use crate::lattice::{CX, CY, FLIP_X, FLIP_Y, OPP, Q, W};
use std::fmt::Write;

/// Workgroup shape of the per-cell kernels.
pub const WG_X: u32 = 64;
pub const WG_Y: u32 = 4;

/// Fixed-point scale of the obstacle force accumulator (2^20). Integer atomics make the sum
/// exact and independent of the order the GPU adds it in.
pub const FORCE_SCALE: f64 = 1_048_576.0;

/// Flag bits of the per-step uniform block.
pub mod flag {
    pub const PERIODIC_X: u32 = 1;
    pub const PERIODIC_Y: u32 = 2;
    pub const REGULARIZED: u32 = 4;
    pub const SPONGE: u32 = 8;
    pub const THERMAL: u32 = 16;
    pub const MACRO: u32 = 32;
    pub const FORCE: u32 = 64;
    /// Inlets take the density of the boundary cell instead of 1 (`Lbm::inlet_local_density`).
    pub const LOCAL_RHO: u32 = 128;
}

/// Bits of the per-cell flag word.
pub mod cell {
    pub const SOLID: u32 = 1;
    /// Dye held at the value in the source buffer (inlet streaks).
    pub const INK_SOURCE: u32 = 2;
    /// Temperature held at the value in the source buffer (hot and cold plates).
    pub const TEMP_SOURCE: u32 = 4;
    /// Populations are reset to rest this frame (the cell was just drawn or erased).
    pub const RESET: u32 = 8;
}

const COMMON: &str = r#"
struct Step {
    nx: u32, ny: u32, n: u32, flags: u32,
    tau: f32, cs2: f32, gx: f32, gy: f32,
    btype: vec4<u32>,
    bu_lr: vec4<f32>,
    bu_tb: vec4<f32>,
    g_beta: f32, t_ref: f32, grav_x: f32, grav_y: f32,
    slot: u32, p0: u32, p1: u32, p2: u32,
};
@group(0) @binding(0) var<uniform> p: Step;
@group(0) @binding(1) var<storage, read> fin: array<f32>;
@group(0) @binding(2) var<storage, read_write> fout: array<f32>;
@group(0) @binding(3) var<storage, read> flags: array<u32>;
@group(0) @binding(4) var<storage, read> sponge: array<f32>;
@group(0) @binding(5) var<storage, read_write> mac: array<vec4<f32>>;
@group(0) @binding(6) var<storage, read> ink: array<vec4<f32>>;
@group(0) @binding(7) var<storage, read_write> force: array<atomic<i32>>;

var<workgroup> wfx: atomic<i32>;
var<workgroup> wfy: atomic<i32>;

fn is_solid(s: u32) -> bool { return (flags[s] & 1u) != 0u; }
"#;

fn tables() -> String {
    let list = |v: Vec<String>| v.join(", ");
    let mut s = String::new();
    let _ = writeln!(s, "var<private> CX: array<f32, 9> = array<f32, 9>({});", list(CX.iter().map(|c| format!("{c}.0")).collect()));
    let _ = writeln!(s, "var<private> CY: array<f32, 9> = array<f32, 9>({});", list(CY.iter().map(|c| format!("{c}.0")).collect()));
    let _ = writeln!(s, "var<private> W: array<f32, 9> = array<f32, 9>({});", list(W.iter().map(|w| format!("{w:.9}")).collect()));
    let _ = writeln!(s, "var<private> FLIPX: array<u32, 9> = array<u32, 9>({});", list(FLIP_X.iter().map(|c| format!("{c}u")).collect()));
    let _ = writeln!(s, "var<private> FLIPY: array<u32, 9> = array<u32, 9>({});", list(FLIP_Y.iter().map(|c| format!("{c}u")).collect()));
    s
}

/// The edge function: population `i` arriving at (x, y) from (sx, sy) outside the grid.
const EDGE: &str = r#"
fn feq_d(i: u32, rho: f32, ux: f32, uy: f32) -> f32 {
    let cu = 3.0 * (CX[i] * ux + CY[i] * uy);
    return W[i] * rho * (1.0 + cu + 0.5 * cu * cu - 1.5 * (ux * ux + uy * uy));
}

fn edge(i: u32, opp: u32, x: i32, y: i32, sx: i32, sy: i32, idx: u32) -> f32 {
    let nx = i32(p.nx);
    let ny = i32(p.ny);
    let n = p.n;
    let oy = sy < 0 || sy >= ny;
    var e = 0u;
    if (oy) {
        e = select(3u, 2u, sy < 0);
    } else {
        e = select(1u, 0u, sx < 0);
    }
    let b = p.btype[e];
    var bu = p.bu_tb.zw;
    if (e == 0u) { bu = p.bu_lr.xy; } else if (e == 1u) { bu = p.bu_lr.zw; } else if (e == 2u) { bu = p.bu_tb.xy; }
    let own = fin[opp * n + idx];
    if (b <= 1u) { return own; }
    if (b == 2u) { return own + 6.0 * W[i] * (CX[i] * bu.x + CY[i] * bu.y); }
    if (b == 3u) {
        var rho = 1.0;
        if ((p.flags & 128u) != 0u) {
            rho = 0.0;
            for (var k = 0u; k < 9u; k++) { rho += fin[k * n + idx]; }
        }
        return feq_d(i, rho, bu.x, bu.y);
    }
    if (b == 4u) {
        var s = u32(clamp(sy, 0, ny - 1) * nx + clamp(sx, 0, nx - 1));
        if (is_solid(s)) { s = idx; }
        var rho = 0.0;
        var mx = 0.0;
        var my = 0.0;
        for (var k = 0u; k < 9u; k++) {
            let g = fin[k * n + s];
            rho += g;
            mx += CX[k] * g;
            my += CY[k] * g;
        }
        let ux = mx / rho;
        let uy = my / rho;
        return feq_d(i, 1.0, ux, uy) + fin[i * n + s] - feq_d(i, rho, ux, uy);
    }
    var j = FLIPX[i];
    var cx = x;
    var cy = clamp(sy, 0, ny - 1);
    if (oy) {
        j = FLIPY[i];
        cx = clamp(sx, 0, nx - 1);
        cy = y;
    }
    let s = u32(cy * nx + cx);
    if (is_solid(s)) { return own; }
    return fin[j * n + s];
}
"#;

fn lit(v: f32) -> String {
    format!("{v:.9}")
}

/// The fused pull-stream-collide kernel, plus a kernel that resets drawn cells to rest.
pub fn lbm() -> String {
    let mut s = String::new();
    s.push_str(COMMON);
    s.push_str(&tables());
    s.push_str(EDGE);

    let eq0: Vec<String> = (0..Q).map(|i| lit(W[i])).collect();

    // Per-cell body. Returns the force this cell's bounced populations put on obstacles.
    s.push_str("\nfn cell(x: u32, y: u32) -> vec2<f32> {\n");
    s.push_str("    let n = p.n;\n    let idx = y * p.nx + x;\n    let write_mac = (p.flags & 32u) != 0u;\n");
    s.push_str("    if (is_solid(idx)) {\n");
    for i in 0..Q {
        let _ = writeln!(s, "        fout[{i}u * n + idx] = {};", eq0[i]);
    }
    s.push_str("        if (write_mac) { mac[idx] = vec4<f32>(1.0, 0.0, 0.0, 0.0); }\n        return vec2<f32>(0.0);\n    }\n");
    s.push_str("    let xi = i32(x);\n    let yi = i32(y);\n    let nx = i32(p.nx);\n    let ny = i32(p.ny);\n");
    s.push_str("    let px = (p.flags & 1u) != 0u;\n    let py = (p.flags & 2u) != 0u;\n    var hit = 0u;\n");
    s.push_str("    let f0 = fin[idx];\n");
    for i in 1..Q {
        let (cx, cy, o) = (CX[i], CY[i], OPP[i]);
        let _ = writeln!(s, "    var f{i}: f32;");
        s.push_str("    {\n");
        let _ = writeln!(s, "        var sx = xi - ({cx});");
        let _ = writeln!(s, "        var sy = yi - ({cy});");
        if cx != 0 {
            s.push_str("        if (px) { sx = (sx + nx) % nx; }\n");
        }
        if cy != 0 {
            s.push_str("        if (py) { sy = (sy + ny) % ny; }\n");
        }
        s.push_str("        if (sx >= 0 && sx < nx && sy >= 0 && sy < ny) {\n");
        s.push_str("            let sc = u32(sy * nx + sx);\n");
        let _ = writeln!(s, "            if (is_solid(sc)) {{ f{i} = fin[{o}u * n + idx]; hit |= {}u; }} else {{ f{i} = fin[{i}u * n + sc]; }}", 1u32 << i);
        s.push_str("        } else {\n");
        let _ = writeln!(s, "            f{i} = edge({i}u, {o}u, xi, yi, sx, sy, idx);");
        s.push_str("        }\n    }\n");
    }

    // Moments.
    let sum: Vec<String> = (0..Q).map(|i| format!("f{i}")).collect();
    let _ = writeln!(s, "    let rho = {};", sum.join(" + "));
    let mom = |c: &[i32; Q]| {
        let mut t = String::new();
        for i in 0..Q {
            match c[i] {
                1 => t.push_str(&format!(" + f{i}")),
                -1 => t.push_str(&format!(" - f{i}")),
                _ => {}
            }
        }
        format!("0.0{t}")
    };
    let _ = writeln!(s, "    let mx = {};", mom(&CX));
    let _ = writeln!(s, "    let my = {};", mom(&CY));
    s.push_str("    var fx = p.gx;\n    var fy = p.gy;\n");
    s.push_str("    if ((p.flags & 16u) != 0u) {\n        let b = -p.g_beta * (ink[idx].z - p.t_ref);\n        fx += b * p.grav_x;\n        fy += b * p.grav_y;\n    }\n");
    s.push_str("    let inv = 1.0 / rho;\n    let ux = (mx + 0.5 * fx) * inv;\n    let uy = (my + 0.5 * fy) * inv;\n");
    s.push_str("    let usq = 1.5 * (ux * ux + uy * uy);\n");
    for i in 0..Q {
        let (cx, cy) = (CX[i], CY[i]);
        let _ = writeln!(s, "    let cu{i} = 3.0 * (({cx}.0) * ux + ({cy}.0) * uy);");
        let _ = writeln!(s, "    let e{i} = {} * rho * (1.0 + cu{i} + 0.5 * cu{i} * cu{i} - usq);", lit(W[i]));
    }

    // Raw non-equilibrium stress, as in the CPU kernel: the regularized collision rebuilds
    // f_neq from this Π and the first moment −F/2; only the eddy viscosity uses the Guo-corrected
    // strain.
    s.push_str("    let reg = (p.flags & 4u) != 0u;\n    var pxx = 0.0;\n    var pyy = 0.0;\n    var pxy = 0.0;\n");
    s.push_str("    if (p.cs2 > 0.0 || reg) {\n");
    for i in 0..Q {
        let _ = writeln!(s, "        let d{i} = f{i} - e{i};");
    }
    let stress = |a: &[i32; Q], b: &[i32; Q]| {
        let mut t = String::new();
        for i in 0..Q {
            match a[i] * b[i] {
                1 => t.push_str(&format!(" + d{i}")),
                -1 => t.push_str(&format!(" - d{i}")),
                _ => {}
            }
        }
        format!("0.0{t}")
    };
    let _ = writeln!(s, "        pxx = {};", stress(&CX, &CX));
    let _ = writeln!(s, "        pyy = {};", stress(&CY, &CY));
    let _ = writeln!(s, "        pxy = {};", stress(&CX, &CY));
    s.push_str("    }\n");
    s.push_str("    var t0 = p.tau;\n    if ((p.flags & 8u) != 0u) { t0 += sponge[idx]; }\n    var t = t0;\n");
    s.push_str("    if (p.cs2 > 0.0) {\n        let sxx = pxx + fx * ux;\n        let syy = pyy + fy * uy;\n        let sxy = pxy + 0.5 * (fx * uy + fy * ux);\n        let q = sqrt(sxx * sxx + syy * syy + 2.0 * sxy * sxy);\n");
    s.push_str("        t = 0.5 * (t0 + sqrt(t0 * t0 + 18.0 * 1.41421356 * p.cs2 * q * inv));\n    }\n");
    s.push_str("    let omega = 1.0 / t;\n    let forced = fx != 0.0 || fy != 0.0;\n    let pref = 1.0 - 0.5 * omega;\n    let keep = 1.0 - omega;\n");
    s.push_str("    let third = 1.0 / 3.0;\n    let fdu = fx * ux + fy * uy;\n");
    for i in 0..Q {
        let (cx, cy) = (CX[i] as f32, CY[i] as f32);
        let _ = writeln!(s, "    var o{i}: f32;");
        let _ = writeln!(
            s,
            "    if (reg) {{ o{i} = e{i} + keep * {} * (4.5 * (({:.1} - third) * pxx + ({:.1} - third) * pyy + {:.1} * pxy) - 1.5 * (({cx:.1}) * fx + ({cy:.1}) * fy)); }} else {{ o{i} = f{i} - omega * (f{i} - e{i}); }}",
            lit(W[i]),
            cx * cx,
            cy * cy,
            2.0 * cx * cy
        );
        let _ = writeln!(
            s,
            "    if (forced) {{ o{i} += pref * {} * (3.0 * (({cx:.1}) * fx + ({cy:.1}) * fy - fdu) + 3.0 * cu{i} * (({cx:.1}) * fx + ({cy:.1}) * fy)); }}",
            lit(W[i])
        );
        let _ = writeln!(s, "    fout[{i}u * n + idx] = o{i};");
    }
    // The fourth channel carries the temperature, so a readback of `mac` alone has the buoyancy.
    s.push_str("    if (write_mac) {\n        var tw = 0.0;\n        if ((p.flags & 16u) != 0u) { tw = ink[idx].z; }\n        mac[idx] = vec4<f32>(rho, ux, uy, tw);\n    }\n");

    // Momentum exchange on obstacle links.
    s.push_str("    var acc = vec2<f32>(0.0);\n    if (hit != 0u) {\n");
    for i in 1..Q {
        let _ = writeln!(
            s,
            "        if ((hit & {}u) != 0u) {{ acc -= 2.0 * f{i} * vec2<f32>({}.0, {}.0); }}",
            1u32 << i,
            CX[i],
            CY[i]
        );
    }
    s.push_str("    }\n    return acc;\n}\n");

    let _ = write!(
        s,
        r#"
@compute @workgroup_size({WG_X}, {WG_Y})
fn step(@builtin(global_invocation_id) gid: vec3<u32>, @builtin(local_invocation_index) li: u32) {{
    let want = (p.flags & 64u) != 0u;
    if (want && li == 0u) {{
        atomicStore(&wfx, 0);
        atomicStore(&wfy, 0);
    }}
    workgroupBarrier();
    var acc = vec2<f32>(0.0);
    if (gid.x < p.nx && gid.y < p.ny) {{
        acc = cell(gid.x, gid.y);
    }}
    if (want) {{
        if (acc.x != 0.0 || acc.y != 0.0) {{
            atomicAdd(&wfx, i32(round(acc.x * {FORCE_SCALE:.1})));
            atomicAdd(&wfy, i32(round(acc.y * {FORCE_SCALE:.1})));
        }}
        workgroupBarrier();
        if (li == 0u) {{
            atomicAdd(&force[p.slot * 2u], atomicLoad(&wfx));
            atomicAdd(&force[p.slot * 2u + 1u], atomicLoad(&wfy));
        }}
    }}
}}
"#
    );
    s
}

/// Resets the populations of cells flagged RESET (in both buffers) to rest. Bound like the step
/// kernel, but writes `fout` only; it runs once for each buffer.
pub fn reset() -> String {
    let mut s = String::new();
    s.push_str(
        r#"
@group(0) @binding(0) var<uniform> dims: vec4<u32>;
@group(0) @binding(1) var<storage, read_write> f: array<f32>;
@group(0) @binding(2) var<storage, read> flags: array<u32>;
@group(0) @binding(3) var<storage, read_write> mac: array<vec4<f32>>;
"#,
    );
    let _ = writeln!(s, "@compute @workgroup_size({WG_X}, {WG_Y})");
    s.push_str("fn reset(@builtin(global_invocation_id) gid: vec3<u32>) {\n");
    s.push_str("    if (gid.x >= dims.x || gid.y >= dims.y) { return; }\n    let n = dims.z;\n    let idx = gid.y * dims.x + gid.x;\n");
    s.push_str("    if ((flags[idx] & 8u) == 0u) { return; }\n");
    for i in 0..Q {
        let _ = writeln!(s, "    f[{i}u * n + idx] = {};", lit(W[i]));
    }
    s.push_str("    mac[idx] = vec4<f32>(1.0, 0.0, 0.0, 0.0);\n}\n");
    s
}

pub const INK: &str = include_str!("ink.wgsl");
pub const PARTICLES: &str = include_str!("particles.wgsl");
pub const FIELDS: &str = include_str!("fields.wgsl");
pub const SCENE: &str = include_str!("scene.wgsl");
pub const POST: &str = include_str!("post.wgsl");

#[cfg(test)]
mod tests {
    use super::*;

    fn check(src: &str) {
        let module = wgpu::naga::front::wgsl::parse_str(src).unwrap_or_else(|e| panic!("{}", e.emit_to_string(src)));
        wgpu::naga::valid::Validator::new(wgpu::naga::valid::ValidationFlags::all(), wgpu::naga::valid::Capabilities::all())
            .validate(&module)
            .unwrap_or_else(|e| panic!("{e:?}"));
    }

    #[test]
    fn shaders_validate() {
        check(&lbm());
        check(&reset());
        for s in [INK, PARTICLES, FIELDS, SCENE, POST] {
            check(s);
        }
    }
}
