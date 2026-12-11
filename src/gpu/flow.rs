//! The flow on the GPU: populations, macroscopic fields, ink (dye, temperature, wall smoke) and
//! tracer particles, all resident in device memory. [`Flow::advance`] records one frame's worth
//! of solver steps in a single submission; measurements come back asynchronously through
//! [`Flow::poll`] and never stall the frame.

use super::shaders::{self, cell, flag, FORCE_SCALE, WG_X, WG_Y};
use super::util::{self, Readback, Slot};
use crate::lattice::{Q, W};
use crate::lbm::{Boundary, Edges};
use crate::sim::{Sample, Sim};
use crate::Real;
use bytemuck::{Pod, Zeroable};
use std::sync::Arc;

/// Most solver steps recorded in one [`Flow::advance`].
pub const MAX_SLOTS: usize = 512;
/// Uniform slot stride (the largest `min_uniform_buffer_offset_alignment` any backend asks for).
const SLOT: u64 = 256;
/// Particle capacity.
pub const MAX_PARTICLES: u32 = 400_000;
/// Bytes per particle (pos, vel, age, life, seed, pad).
const PARTICLE_BYTES: u64 = 32;

pub mod term {
    pub const NONE: u32 = 255;
}

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable, Default)]
struct StepU {
    nx: u32,
    ny: u32,
    n: u32,
    flags: u32,
    tau: f32,
    cs2: f32,
    gx: f32,
    gy: f32,
    btype: [u32; 4],
    bu_lr: [f32; 4],
    bu_tb: [f32; 4],
    g_beta: f32,
    t_ref: f32,
    grav_x: f32,
    grav_y: f32,
    slot: u32,
    p0: u32,
    p1: u32,
    p2: u32,
}

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable, Default)]
struct InkU {
    nx: u32,
    ny: u32,
    flags: u32,
    p0: u32,
    dt: f32,
    kappa_d: f32,
    kappa_t: f32,
    decay: f32,
    wall_decay: f32,
    t_solid: f32,
    t_lo: f32,
    t_hi: f32,
}

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable, Default)]
struct PartU {
    nx: u32,
    ny: u32,
    count: u32,
    frame: u32,
    dt: f32,
    row0: f32,
    row1: f32,
    u_ref: f32,
    flags: u32,
    live: u32,
    p1: u32,
    p2: u32,
}

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable, Default)]
struct FieldU {
    nx: u32,
    ny: u32,
    flags: u32,
    term: u32,
    u_ref: f32,
    l_ref: f32,
    nu: f32,
    cs2: f32,
    gx: f32,
    gy: f32,
    g_beta: f32,
    t_ref: f32,
    grav_x: f32,
    grav_y: f32,
    p0: f32,
    p1: f32,
}

/// Compute pipelines, built once per device and shared by every flow.
pub struct Kernels {
    step_l: wgpu::BindGroupLayout,
    step: wgpu::ComputePipeline,
    inlet_filter: wgpu::ComputePipeline,
    reset_l: wgpu::BindGroupLayout,
    reset: wgpu::ComputePipeline,
    ink_l: wgpu::BindGroupLayout,
    forward: wgpu::ComputePipeline,
    backward: wgpu::ComputePipeline,
    correct: wgpu::ComputePipeline,
    finish: wgpu::ComputePipeline,
    part_l: wgpu::BindGroupLayout,
    advect: wgpu::ComputePipeline,
    field_l: wgpu::BindGroupLayout,
    fields: wgpu::ComputePipeline,
}

impl Kernels {
    pub fn new(device: &wgpu::Device) -> Arc<Self> {
        use Slot::*;
        let c = wgpu::ShaderStages::COMPUTE;
        let step_l = util::layout(
            device,
            "step",
            c,
            &[(0, UniformDyn(112)), (1, Ro), (2, Rw), (3, Ro), (4, Ro), (5, Rw), (6, Ro), (7, Rw), (8, Ro), (9, Ro), (10, Rw)],
        );
        let reset_l = util::layout(device, "reset", c, &[(0, Uniform), (1, Rw), (2, Ro), (3, Rw)]);
        let ink_l = util::layout(device, "ink", c, &[(0, UniformDyn(48)), (1, Ro), (2, Ro), (3, Ro), (4, Rw), (5, Ro), (6, Ro)]);
        let part_l = util::layout(device, "advect", c, &[(0, Uniform), (1, Ro), (2, Ro), (3, Rw)]);
        let f16 = wgpu::TextureFormat::Rgba16Float;
        let field_l =
            util::layout(device, "fields", c, &[(0, Uniform), (1, Ro), (2, Ro), (3, Ro), (4, Ro), (5, Store(f16)), (6, Store(f16))]);
        let lbm = util::module(device, "lbm", &shaders::lbm());
        let reset = util::module(device, "reset", &shaders::reset());
        let ink = util::module(device, "ink", shaders::INK);
        let parts = util::module(device, "particles", shaders::PARTICLES);
        let fields = util::module(device, "fields", shaders::FIELDS);
        Arc::new(Kernels {
            step: util::compute(device, &lbm, &step_l, "step"),
            inlet_filter: util::compute(device, &lbm, &step_l, "inlet_filter"),
            reset: util::compute(device, &reset, &reset_l, "reset"),
            forward: util::compute(device, &ink, &ink_l, "forward"),
            backward: util::compute(device, &ink, &ink_l, "backward"),
            correct: util::compute(device, &ink, &ink_l, "correct"),
            finish: util::compute(device, &ink, &ink_l, "finish"),
            advect: util::compute(device, &parts, &part_l, "advect"),
            fields: util::compute(device, &fields, &field_l, "fields"),
            step_l,
            reset_l,
            ink_l,
            part_l,
            field_l,
        })
    }
}

/// What a readback carries.
#[derive(Clone, Copy, Debug)]
enum What {
    /// Obstacle force per step for `count` steps after `first`, then the probe cell's `mac`.
    Forces { first: u64, count: u32 },
    Fields { step: u64 },
    Probe { step: u64, x: usize, y: usize },
}

/// A measurement back from the GPU.
pub enum Readout {
    /// One sample per solver step, oldest first.
    Samples(Vec<Sample>),
    /// The macroscopic field (ρ, ux, uy, T) after `step`, and one step before it.
    Fields { step: u64, mac: Vec<[f32; 4]>, macp: Vec<[f32; 4]> },
    /// The nine populations and the moments of one cell.
    Probe { step: u64, x: usize, y: usize, f: [f32; Q], mac: [f32; 4] },
}

pub struct Flow {
    k: Arc<Kernels>,
    device: wgpu::Device,
    queue: wgpu::Queue,
    pub nx: usize,
    pub ny: usize,
    n: usize,
    f: [wgpu::Buffer; 2],
    flags: wgpu::Buffer,
    mac: wgpu::Buffer,
    macp: wgpu::Buffer,
    inks: [wgpu::Buffer; 3],
    force: wgpu::Buffer,
    step_u: wgpu::Buffer,
    ink_u: wgpu::Buffer,
    part_u: wgpu::Buffer,
    field_u: wgpu::Buffer,
    _reset_u: wgpu::Buffer,
    pub parts: wgpu::Buffer,
    pub tvel: wgpu::Texture,
    pub tink: wgpu::Texture,
    step_bg: [wgpu::BindGroup; 2],
    reset_bg: [wgpu::BindGroup; 2],
    ink_bg: [wgpu::BindGroup; 4],
    part_bg: wgpu::BindGroup,
    field_bg: wgpu::BindGroup,
    /// Which population buffer holds the current state.
    cur: usize,
    readback: Readback<What>,

    // ---- Physics, editable between frames ----
    /// Solver time in steps.
    pub time: u64,
    pub tau: Real,
    /// Smagorinsky constant squared.
    pub cs2: Real,
    pub regularized: bool,
    /// Λ of the two-relaxation-time collision, when the solver runs TRT.
    pub trt: Option<f32>,
    /// Curved-wall rule for the kernel (0 staircase, 1 Bouzidi, 2 CLI, 3 damped CLI).
    /// Painting cells sets it to 0, as changing the mask clears the CPU solver's wall data.
    pub wall_rule: u32,
    /// Inlets use the local density (`Lbm::inlet_local_density`).
    pub local_rho: bool,
    /// Inlets use a low-passed density at this rate (`Lbm::inlet_density_filter`).
    pub density_filter: Option<f32>,
    /// Boundaries at full speed; the ramp scales inlets during the first `ramp` steps.
    pub edges: Edges,
    pub ramp: u64,
    pub body_force: [Real; 2],
    pub u_ref: Real,
    pub l_ref: Real,
    thermal: Option<(Real, Real, [Real; 2])>,
    sponge: bool,
    ink: InkU,
    /// Rows the particles fill.
    pub rows: (usize, usize),
    /// Particles alive (the rest wait at zero cost).
    pub live: u32,
    /// Momentum-equation term in the scalar channel of `tvel` (a `mathtex::term` id), or
    /// [`term::NONE`] for pressure.
    pub term: u32,
    probe: Option<usize>,
    lift: [Real; 2],
    frame: u32,
    flags_cpu: Vec<u32>,
    solid: Vec<bool>,
    parts_mask: Vec<bool>,
    any_solid: bool,
    /// Set when the solid cells changed (the renderer re-uploads its cell texture).
    pub solid_dirty: bool,
}

fn btype(b: Boundary) -> (u32, [Real; 2]) {
    match b {
        Boundary::Periodic => (0, [0.0; 2]),
        Boundary::Wall => (1, [0.0; 2]),
        Boundary::MovingWall { ux, uy } => (2, [ux, uy]),
        Boundary::Inlet { ux, uy } => (3, [ux, uy]),
        Boundary::Outflow => (4, [0.0; 2]),
        Boundary::FreeSlip => (5, [0.0; 2]),
    }
}

fn dispatch(n: usize, wg: u32) -> u32 {
    (n as u32).div_ceil(wg)
}

impl Flow {
    /// Upload a simulation's current state.
    pub fn new(k: Arc<Kernels>, device: &wgpu::Device, queue: &wgpu::Queue, sim: &Sim) -> Self {
        let l = &sim.lbm;
        let (nx, ny) = (l.nx, l.ny);
        let n = nx * ny;
        let solid = l.solid().to_vec();

        // Populations, struct-of-arrays.
        let aos = l.f_shifted();
        let mut soa = vec![0.0f32; n * Q];
        for c in 0..n {
            for i in 0..Q {
                soa[i * n + c] = aos[c * Q + i];
            }
        }
        let f0 = util::storage(device, "f0", bytemuck::cast_slice(&soa));
        let f1 = util::storage(device, "f1", bytemuck::cast_slice(&soa));

        // Ink: dye with a hue that survives mixing, temperature, wall smoke.
        let mut ink = vec![[0.0f32; 4]; n];
        let mut fixed = vec![[0.0f32; 4]; n];
        let mut flags = vec![0u32; n];
        let hue = |k: usize| {
            let (x, y) = ((k % nx) as f32, (k / nx) as f32);
            (0.85 * y / ny as f32 + 0.35 * x / nx as f32).fract()
        };
        let (kappa_d, decay) = match &sim.dye {
            Some(d) => {
                for (k, v) in d.c.iter().enumerate() {
                    ink[k][0] = *v;
                    ink[k][1] = *v * hue(k);
                }
                for &(k, v) in &d.fixed {
                    flags[k] |= cell::INK_SOURCE;
                    fixed[k][0] = v;
                    fixed[k][1] = v * hue(k);
                }
                (if d.diffusivity > 0.0 { d.diffusivity } else { 0.0005 }, d.decay)
            }
            None => {
                // Closed flows without dye still get something to watch being stirred.
                for (k, c) in ink.iter_mut().enumerate() {
                    let v = ((k % nx) * 12 / nx % 2) as f32;
                    c[0] = v;
                    c[1] = v * hue(k);
                }
                (0.0005, 1.0)
            }
        };
        let mut kappa_t = 0.0;
        let mut t_solid = 0.0;
        let mut t_wall = None;
        let thermal = sim.thermal.as_ref().map(|th| {
            for (k, t) in th.field.c.iter().enumerate() {
                ink[k][2] = *t;
            }
            for &(k, v) in &th.field.fixed {
                flags[k] |= cell::TEMP_SOURCE;
                fixed[k][2] = v;
            }
            kappa_t = th.field.diffusivity;
            t_solid = th.field.solid_value;
            t_wall = th.field.wall_y;
            (th.g_beta, th.t_ref, th.gravity)
        });
        for (k, &s) in solid.iter().enumerate() {
            if s {
                flags[k] |= cell::SOLID;
            }
        }
        let edges = sim.inlets();
        let has_inlet = [edges.left, edges.right, edges.top, edges.bottom].iter().any(|b| matches!(b, Boundary::Inlet { .. }));
        let mut ink_flags = 0;
        if edges.periodic_x() {
            ink_flags |= 1;
        }
        if edges.periodic_y() {
            ink_flags |= 2;
        }
        if has_inlet {
            ink_flags |= 8;
        }
        if t_wall.is_some() {
            ink_flags |= 16;
        }
        let [t_lo, t_hi] = t_wall.unwrap_or([0.0; 2]);
        let inku = InkU {
            nx: nx as u32,
            ny: ny as u32,
            flags: ink_flags,
            kappa_d,
            kappa_t,
            decay,
            wall_decay: (-sim.u_ref / (2.5 * sim.l_ref.max(1.0))).exp(),
            t_solid,
            t_lo,
            t_hi,
            ..Default::default()
        };

        let mac_init: Vec<[f32; 4]> = (0..n).map(|k| [l.rho[k], l.ux[k], l.uy[k], ink[k][2]]).collect();
        let mac = util::storage(device, "mac", bytemuck::cast_slice(&mac_init));
        let macp = util::storage(device, "macp", bytemuck::cast_slice(&mac_init));
        let inks = [
            util::storage(device, "ink c", bytemuck::cast_slice(&ink)),
            util::storage(device, "ink a", bytemuck::cast_slice(&ink)),
            util::storage(device, "ink b", bytemuck::cast_slice(&ink)),
        ];
        let fixed_b = util::storage(device, "fixed", bytemuck::cast_slice(&fixed));
        let flags_b = util::storage(device, "flags", bytemuck::cast_slice(&flags));
        let sponge_v = l.sponge.clone().unwrap_or_else(|| vec![0.0; n]);
        let sponge_b = util::storage(device, "sponge", bytemuck::cast_slice(&sponge_v));
        let force = util::storage(device, "force", &vec![0u8; MAX_SLOTS * 8]);

        // Curved walls: q per link, direction-major like the populations.
        let mut wq = vec![0.0f32; 8 * n];
        let wall_rule = match l.curved_walls() {
            Some(w) => match w.gpu_rule() {
                Some(r) => {
                    for (c, i, q) in w.links() {
                        wq[(i - 1) * n + c] = q;
                    }
                    r
                }
                None => {
                    eprintln!("gpu: this curved-wall rule has no GPU version; using staircase walls");
                    0
                }
            },
            None => 0,
        };
        let wq_b = util::storage(device, "wall q", bytemuck::cast_slice(&wq));
        let mut prof = vec![1.0f32; nx.max(ny)];
        if let Some(pr) = &l.inlet_profile {
            prof[..pr.len()].copy_from_slice(pr);
        }
        let prof_b = util::storage(device, "inlet profile", bytemuck::cast_slice(&prof));
        // Filtered inlet density as a count of 2⁻³⁰ above 1 and a remainder in [0, 1) (see the
        // shader), carried over from the CPU solver if it has run.
        let rin: Vec<[u32; 2]> = (0..nx.max(ny))
            .map(|k| {
                let x = (l.inlet_density_state().get(k).copied().unwrap_or(1.0) - 1.0) * (1u64 << 30) as f64;
                let q = x.floor();
                [(q as i32) as u32, ((x - q) as f32).to_bits()]
            })
            .collect();
        let rin_b = util::storage(device, "inlet density", bytemuck::cast_slice(&rin));
        let parts = util::storage(device, "particles", &vec![0u8; (MAX_PARTICLES as u64 * PARTICLE_BYTES) as usize]);

        let step_u = util::uniform(device, "step u", MAX_SLOTS as u64 * SLOT);
        let ink_u = util::uniform(device, "ink u", MAX_SLOTS as u64 * SLOT);
        let part_u = util::uniform(device, "part u", 48);
        let field_u = util::uniform(device, "field u", 64);
        let reset_u = util::uniform(device, "reset u", 16);
        queue.write_buffer(&reset_u, 0, bytemuck::cast_slice(&[nx as u32, ny as u32, n as u32, 0]));

        let tex = |label| {
            device.create_texture(&wgpu::TextureDescriptor {
                label: Some(label),
                size: wgpu::Extent3d { width: nx as u32, height: ny as u32, depth_or_array_layers: 1 },
                mip_level_count: 1,
                sample_count: 1,
                dimension: wgpu::TextureDimension::D2,
                format: wgpu::TextureFormat::Rgba16Float,
                usage: wgpu::TextureUsages::STORAGE_BINDING | wgpu::TextureUsages::TEXTURE_BINDING,
                view_formats: &[],
            })
        };
        let tvel = tex("tvel");
        let tink = tex("tink");
        let tvel_v = tvel.create_view(&Default::default());
        let tink_v = tink.create_view(&Default::default());

        fn b(buf: &wgpu::Buffer) -> wgpu::BindingResource<'_> {
            buf.as_entire_binding()
        }
        fn dyn_u(buf: &wgpu::Buffer, size: u64) -> wgpu::BindingResource<'_> {
            wgpu::BindingResource::Buffer(wgpu::BufferBinding { buffer: buf, offset: 0, size: wgpu::BufferSize::new(size) })
        }
        let fs = [&f0, &f1];
        let step_bg = [0, 1].map(|c| {
            util::group(
                device,
                &k.step_l,
                &[
                    (0, dyn_u(&step_u, 112)),
                    (1, b(fs[c])),
                    (2, b(fs[1 - c])),
                    (3, b(&flags_b)),
                    (4, b(&sponge_b)),
                    (5, b(&mac)),
                    (6, b(&inks[0])),
                    (7, b(&force)),
                    (8, b(&wq_b)),
                    (9, b(&prof_b)),
                    (10, b(&rin_b)),
                ],
            )
        });
        let reset_bg = [0, 1].map(|c| util::group(device, &k.reset_l, &[(0, b(&reset_u)), (1, b(fs[c])), (2, b(&flags_b)), (3, b(&mac))]));
        // forward c,b -> a; backward a,c -> b; correct c,a -> b; finish b,a -> c.
        let ink_bg = [(0, 2, 1), (1, 0, 2), (0, 1, 2), (2, 1, 0)].map(|(s, a, d)| {
            util::group(
                device,
                &k.ink_l,
                &[
                    (0, dyn_u(&ink_u, 48)),
                    (1, b(&mac)),
                    (2, b(&inks[s])),
                    (3, b(&inks[a])),
                    (4, b(&inks[d])),
                    (5, b(&flags_b)),
                    (6, b(&fixed_b)),
                ],
            )
        });
        let part_bg = util::group(device, &k.part_l, &[(0, b(&part_u)), (1, b(&mac)), (2, b(&flags_b)), (3, b(&parts))]);
        let field_bg = util::group(
            device,
            &k.field_l,
            &[
                (0, b(&field_u)),
                (1, b(&mac)),
                (2, b(&macp)),
                (3, b(&inks[0])),
                (4, b(&flags_b)),
                (5, wgpu::BindingResource::TextureView(&tvel_v)),
                (6, wgpu::BindingResource::TextureView(&tink_v)),
            ],
        );

        let mut parts_mask = sim.parts_mask.clone();
        parts_mask.resize(n, false);
        let any_solid = solid.iter().any(|&s| s);
        let mut fl = Flow {
            k,
            device: device.clone(),
            queue: queue.clone(),
            nx,
            ny,
            n,
            f: [f0, f1],
            flags: flags_b,
            mac,
            macp,
            inks,
            force,
            step_u,
            ink_u,
            part_u,
            field_u,
            _reset_u: reset_u,
            parts,
            tvel,
            tink,
            step_bg,
            reset_bg,
            ink_bg,
            part_bg,
            field_bg,
            cur: 0,
            readback: Readback::default(),
            time: l.time,
            tau: l.tau,
            cs2: l.smagorinsky * l.smagorinsky,
            regularized: l.collision == crate::lbm::Collision::Regularized,
            trt: match l.collision {
                crate::lbm::Collision::Trt { magic } => Some(magic as f32),
                _ => None,
            },
            wall_rule,
            local_rho: l.inlet_local_density,
            density_filter: l.inlet_density_filter.map(|a| a as f32),
            edges,
            ramp: sim.ramp,
            body_force: l.force,
            u_ref: sim.u_ref,
            l_ref: sim.l_ref,
            thermal,
            sponge: l.sponge.is_some(),
            ink: inku,
            rows: sim.view_rows(),
            live: ((nx * ny) as u32 / 36).clamp(8_000, MAX_PARTICLES),
            term: term::NONE,
            probe: sim.probe.map(|(x, y)| y * nx + x),
            lift: sim.lift_dir(),
            frame: 0,
            flags_cpu: flags,
            solid,
            parts_mask,
            any_solid,
            solid_dirty: true,
        };
        fl.render_fields();
        fl
    }

    /// Cells that belong to designed parts (drawn as vectors, never erased by hand).
    pub fn parts_mask(&self) -> &[bool] {
        &self.parts_mask
    }

    pub fn solid(&self) -> &[bool] {
        &self.solid
    }

    pub fn thermal(&self) -> bool {
        self.thermal.is_some()
    }

    pub fn viscosity(&self) -> Real {
        (self.tau - 0.5) / 3.0
    }

    pub fn set_viscosity(&mut self, nu: Real) {
        self.tau = 3.0 * nu + 0.5;
    }

    fn step_uniform(&self, time: u64, flags: u32, slot: u32) -> StepU {
        let k = Sim::ramp_factor(self.ramp, time);
        let e = self.edges;
        let ramp = |b: Boundary| match b {
            Boundary::Inlet { ux, uy } => Boundary::Inlet { ux: ux * k, uy: uy * k },
            Boundary::MovingWall { ux, uy } => Boundary::MovingWall { ux: ux * k, uy: uy * k },
            o => o,
        };
        let (bl, ul) = btype(ramp(e.left));
        let (br, ur) = btype(ramp(e.right));
        let (bt, ut) = btype(ramp(e.top));
        let (bb, ub) = btype(ramp(e.bottom));
        let (g_beta, t_ref, grav) = self.thermal.unwrap_or((0.0, 0.0, [0.0; 2]));
        StepU {
            nx: self.nx as u32,
            ny: self.ny as u32,
            n: self.n as u32,
            flags,
            tau: self.tau,
            cs2: self.cs2,
            gx: self.body_force[0],
            gy: self.body_force[1],
            btype: [bl, br, bt, bb],
            bu_lr: [ul[0], ul[1], ur[0], ur[1]],
            bu_tb: [ut[0], ut[1], ub[0], ub[1]],
            g_beta,
            t_ref,
            grav_x: grav[0],
            grav_y: grav[1],
            slot,
            p0: self.wall_rule,
            p1: self.trt.map_or(0, f32::to_bits),
            p2: self.density_filter.map_or(0, f32::to_bits),
        }
    }

    fn base_flags(&self) -> u32 {
        let mut f = 0;
        if self.edges.periodic_x() {
            f |= flag::PERIODIC_X;
        }
        if self.edges.periodic_y() {
            f |= flag::PERIODIC_Y;
        }
        if self.regularized {
            f |= flag::REGULARIZED;
        }
        if self.trt.is_some() {
            f |= flag::TRT;
        }
        if self.local_rho {
            f |= flag::LOCAL_RHO;
        }
        if self.density_filter.is_some() {
            f |= flag::FILTER_RHO;
        }
        if self.sponge {
            f |= flag::SPONGE;
        }
        if self.thermal.is_some() {
            f |= flag::THERMAL;
        }
        if self.any_solid {
            f |= flag::FORCE;
        }
        f
    }

    /// Steps between dye updates: the dye moves about a cell per update, which MacCormack
    /// handles without loss, and the ink passes cost as much as a solver step.
    fn chunk(&self) -> usize {
        if self.thermal.is_some() {
            1
        } else {
            (1.0 / self.u_ref.max(1e-3)).round().clamp(1.0, 16.0) as usize
        }
    }

    /// Run `steps` solver steps (at most [`MAX_SLOTS`] − 1) with the dye, particles and the
    /// display fields, in one submission.
    pub fn advance(&mut self, steps: usize) {
        let steps = steps.min(MAX_SLOTS - 1);
        if steps == 0 {
            self.render_fields();
            return;
        }
        let chunk = self.chunk();
        let base = self.base_flags();
        let t0 = self.time;

        let mut su = vec![0u8; steps * SLOT as usize];
        let mut iu = Vec::new();
        let mut chunk_end = vec![false; steps];
        let mut since = 0;
        for s in 0..steps {
            since += 1;
            let end = since == chunk || s + 1 == steps;
            chunk_end[s] = end;
            let mut fl = base;
            if end || s + 2 == steps {
                fl |= flag::MACRO;
            }
            let u = self.step_uniform(t0 + s as u64, fl, s as u32);
            su[s * SLOT as usize..][..112].copy_from_slice(bytemuck::bytes_of(&u));
            if end {
                let mut ink = self.ink;
                ink.dt = since as f32;
                let off = iu.len();
                iu.resize(off + SLOT as usize, 0);
                iu[off..off + 48].copy_from_slice(bytemuck::bytes_of(&ink));
                since = 0;
            }
        }
        self.queue.write_buffer(&self.step_u, 0, &su);
        self.queue.write_buffer(&self.ink_u, 0, &iu);
        self.frame = self.frame.wrapping_add(1);
        let pu = PartU {
            nx: self.nx as u32,
            ny: self.ny as u32,
            count: MAX_PARTICLES,
            frame: self.frame,
            dt: steps as f32,
            row0: self.rows.0 as f32,
            row1: self.rows.1 as f32,
            u_ref: self.u_ref,
            flags: base & 3,
            live: self.live.min(MAX_PARTICLES),
            ..Default::default()
        };
        self.queue.write_buffer(&self.part_u, 0, bytemuck::bytes_of(&pu));
        self.write_field_uniform();

        let mut enc = self.device.create_command_encoder(&Default::default());
        enc.clear_buffer(&self.force, 0, Some(steps as u64 * 8));
        let (gx, gy) = (dispatch(self.nx, WG_X), dispatch(self.ny, WG_Y));
        let (ix, iy) = (dispatch(self.nx, 16), dispatch(self.ny, 16));
        let mut chunk_i = 0u32;
        let mut s = 0;
        while s < steps {
            // The last step runs in its own pass, after the previous field is copied aside
            // (the ∂u/∂t term needs both).
            let stop = if s < steps - 1 { steps - 1 } else { steps };
            if s == steps - 1 {
                enc.copy_buffer_to_buffer(&self.mac, 0, &self.macp, 0, (self.n * 16) as u64);
            }
            let mut pass = enc.begin_compute_pass(&Default::default());
            while s < stop {
                pass.set_pipeline(&self.k.step);
                pass.set_bind_group(0, &self.step_bg[self.cur], &[(s as u64 * SLOT) as u32]);
                pass.dispatch_workgroups(gx, gy, 1);
                self.cur ^= 1;
                if self.density_filter.is_some() {
                    // Bound with this step's uniform, but with `fin` the new populations.
                    pass.set_pipeline(&self.k.inlet_filter);
                    pass.set_bind_group(0, &self.step_bg[self.cur], &[(s as u64 * SLOT) as u32]);
                    pass.dispatch_workgroups((self.nx.max(self.ny) as u32).div_ceil(64), 1, 1);
                }
                if chunk_end[s] {
                    let off = [chunk_i * SLOT as u32];
                    for (p, bg) in [&self.k.forward, &self.k.backward, &self.k.correct, &self.k.finish].into_iter().zip(&self.ink_bg) {
                        pass.set_pipeline(p);
                        pass.set_bind_group(0, bg, &off);
                        pass.dispatch_workgroups(ix, iy, 1);
                    }
                    chunk_i += 1;
                }
                s += 1;
            }
            if s == steps {
                pass.set_pipeline(&self.k.advect);
                pass.set_bind_group(0, &self.part_bg, &[]);
                pass.dispatch_workgroups(MAX_PARTICLES.div_ceil(256), 1, 1);
                pass.set_pipeline(&self.k.fields);
                pass.set_bind_group(0, &self.field_bg, &[]);
                pass.dispatch_workgroups(ix, iy, 1);
            }
        }

        // Forces for every step, then the probe cell's moments.
        let fbytes = steps as u64 * 8;
        let stage = self.readback.staging(&self.device, fbytes + 16);
        enc.copy_buffer_to_buffer(&self.force, 0, &stage, 0, fbytes);
        enc.copy_buffer_to_buffer(&self.mac, self.probe.unwrap_or(0) as u64 * 16, &stage, fbytes, 16);
        self.queue.submit([enc.finish()]);
        self.readback.map(stage, What::Forces { first: t0, count: steps as u32 });
        self.time += steps as u64;
    }

    fn write_field_uniform(&self) {
        let (g_beta, t_ref, grav) = self.thermal.unwrap_or((0.0, 0.0, [0.0; 2]));
        let mut flags = self.base_flags() & 3;
        if self.thermal.is_some() {
            flags |= 16;
        }
        let u = FieldU {
            nx: self.nx as u32,
            ny: self.ny as u32,
            flags,
            term: self.term,
            u_ref: self.u_ref,
            l_ref: self.l_ref,
            nu: self.viscosity(),
            cs2: self.cs2,
            gx: self.body_force[0],
            gy: self.body_force[1],
            g_beta,
            t_ref,
            grav_x: grav[0],
            grav_y: grav[1],
            ..Default::default()
        };
        self.queue.write_buffer(&self.field_u, 0, bytemuck::bytes_of(&u));
    }

    /// Refresh the display textures without stepping (paused, or the term changed).
    pub fn render_fields(&mut self) {
        self.write_field_uniform();
        let mut enc = self.device.create_command_encoder(&Default::default());
        {
            let mut pass = enc.begin_compute_pass(&Default::default());
            pass.set_pipeline(&self.k.fields);
            pass.set_bind_group(0, &self.field_bg, &[]);
            pass.dispatch_workgroups(dispatch(self.nx, 16), dispatch(self.ny, 16), 1);
        }
        self.queue.submit([enc.finish()]);
    }

    /// Ask for the macroscopic field (skipped while one is still on its way).
    pub fn request_fields(&mut self) -> bool {
        if self.readback.in_flight(|w| matches!(w, What::Fields { .. })) {
            return false;
        }
        let bytes = (self.n * 16) as u64;
        let stage = self.readback.staging(&self.device, 2 * bytes);
        let mut enc = self.device.create_command_encoder(&Default::default());
        enc.copy_buffer_to_buffer(&self.mac, 0, &stage, 0, bytes);
        enc.copy_buffer_to_buffer(&self.macp, 0, &stage, bytes, bytes);
        self.queue.submit([enc.finish()]);
        self.readback.map(stage, What::Fields { step: self.time });
        true
    }

    /// Ask for the populations of cell (x, y).
    pub fn request_probe(&mut self, x: usize, y: usize) {
        if x >= self.nx || y >= self.ny {
            return;
        }
        let idx = (y * self.nx + x) as u64;
        let stage = self.readback.staging(&self.device, 64);
        let mut enc = self.device.create_command_encoder(&Default::default());
        for i in 0..Q as u64 {
            enc.copy_buffer_to_buffer(&self.f[self.cur], (i * self.n as u64 + idx) * 4, &stage, i * 4, 4);
        }
        enc.copy_buffer_to_buffer(&self.mac, idx * 16, &stage, 36, 16);
        self.queue.submit([enc.finish()]);
        self.readback.map(stage, What::Probe { step: self.time, x, y });
    }

    fn decode(&self, what: What, bytes: Vec<u8>) -> Readout {
        match what {
            What::Forces { first, count } => {
                let v: &[i32] = bytemuck::cast_slice(&bytes[..count as usize * 8]);
                let m: &[f32] = bytemuck::cast_slice(&bytes[count as usize * 8..count as usize * 8 + 16]);
                let probe = if self.probe.is_some() { (m[1] * self.lift[0] + m[2] * self.lift[1]) as f64 } else { 0.0 };
                Readout::Samples(
                    (0..count as usize)
                        .map(|i| Sample {
                            step: first + i as u64 + 1,
                            fx: v[2 * i] as f64 / FORCE_SCALE,
                            fy: v[2 * i + 1] as f64 / FORCE_SCALE,
                            probe,
                            wake: 0.0,
                        })
                        .collect(),
                )
            }
            What::Fields { step } => {
                let all: &[[f32; 4]] = bytemuck::cast_slice(&bytes);
                Readout::Fields { step, mac: all[..self.n].to_vec(), macp: all[self.n..2 * self.n].to_vec() }
            }
            What::Probe { step, x, y } => {
                let v: &[f32] = bytemuck::cast_slice(&bytes[..52]);
                let mut f = [0.0; Q];
                f.copy_from_slice(&v[..Q]);
                // The GPU stores f_i − w_i, as the CPU solver does.
                for (fi, w) in f.iter_mut().zip(W) {
                    *fi += w;
                }
                Readout::Probe { step, x, y, f, mac: [v[9], v[10], v[11], v[12]] }
            }
        }
    }

    /// Measurements that have arrived, oldest first. Never blocks.
    pub fn poll(&mut self) -> Vec<Readout> {
        let got = self.readback.collect(&self.device);
        got.into_iter().map(|(w, b)| self.decode(w, b)).collect()
    }

    /// Wait for every measurement in flight (tests, recording).
    pub fn finish(&mut self) -> Vec<Readout> {
        let got = self.readback.wait(&self.device);
        got.into_iter().map(|(w, b)| self.decode(w, b)).collect()
    }

    /// Draw (`solid = true`) or erase obstacle cells. Edge cells and the designed parts are
    /// left alone when erasing; edge cells are never drawn. Returns whether anything changed.
    pub fn paint(&mut self, cells: &[(usize, usize)], solid: bool) -> bool {
        let (nx, ny) = (self.nx, self.ny);
        let mut lo = usize::MAX;
        let mut hi = 0;
        for &(x, y) in cells {
            if x == 0 || y == 0 || x + 1 >= nx || y + 1 >= ny {
                continue;
            }
            let k = y * nx + x;
            if self.solid[k] == solid || (!solid && self.parts_mask[k]) {
                continue;
            }
            self.solid[k] = solid;
            let f = &mut self.flags_cpu[k];
            *f = if solid { *f | cell::SOLID } else { *f & !cell::SOLID };
            *f |= cell::RESET;
            lo = lo.min(k);
            hi = hi.max(k);
        }
        if lo > hi {
            return false;
        }
        let range = |v: &[u32]| bytemuck::cast_slice::<u32, u8>(&v[lo..=hi]).to_vec();
        self.queue.write_buffer(&self.flags, lo as u64 * 4, &range(&self.flags_cpu));
        let mut enc = self.device.create_command_encoder(&Default::default());
        {
            let mut pass = enc.begin_compute_pass(&Default::default());
            pass.set_pipeline(&self.k.reset);
            for bg in &self.reset_bg {
                pass.set_bind_group(0, bg, &[]);
                pass.dispatch_workgroups(dispatch(nx, WG_X), dispatch(ny, WG_Y), 1);
            }
        }
        self.queue.submit([enc.finish()]);
        for f in &mut self.flags_cpu[lo..=hi] {
            *f &= !cell::RESET;
        }
        self.queue.write_buffer(&self.flags, lo as u64 * 4, &range(&self.flags_cpu));
        self.any_solid = self.solid.iter().any(|&s| s);
        self.solid_dirty = true;
        self.wall_rule = 0;
        true
    }

    /// Download the full state into `sim` (populations are left on the GPU; moments, dye and
    /// temperature are copied). Blocks.
    pub fn download(&mut self, sim: &mut Sim) {
        let bytes = (self.n * 16) as u64;
        let stage = self.readback.staging(&self.device, bytes);
        let mut enc = self.device.create_command_encoder(&Default::default());
        enc.copy_buffer_to_buffer(&self.mac, 0, &stage, 0, bytes);
        self.queue.submit([enc.finish()]);
        let slice = stage.slice(..);
        slice.map_async(wgpu::MapMode::Read, |_| {});
        let _ = self.device.poll(wgpu::Maintain::Wait);
        {
            let view = slice.get_mapped_range();
            let m: &[[f32; 4]] = bytemuck::cast_slice(&view);
            let l = &mut sim.lbm;
            for (k, v) in m.iter().enumerate() {
                l.rho[k] = v[0];
                l.ux[k] = v[1];
                l.uy[k] = v[2];
            }
            if let Some(th) = &mut sim.thermal {
                for (k, v) in m.iter().enumerate() {
                    th.field.c[k] = v[3];
                }
            }
        }
        stage.unmap();
    }

    /// Read the populations back as f_i − w_i, array-of-structs like
    /// [`crate::lbm::Lbm::f_shifted`]. Blocks.
    pub fn populations(&mut self) -> Vec<f32> {
        let bytes = (self.n * Q * 4) as u64;
        let stage = self.readback.staging(&self.device, bytes);
        let mut enc = self.device.create_command_encoder(&Default::default());
        enc.copy_buffer_to_buffer(&self.f[self.cur], 0, &stage, 0, bytes);
        self.queue.submit([enc.finish()]);
        let slice = stage.slice(..);
        slice.map_async(wgpu::MapMode::Read, |_| {});
        let _ = self.device.poll(wgpu::Maintain::Wait);
        let soa: Vec<f32> = bytemuck::cast_slice(&slice.get_mapped_range()).to_vec();
        stage.unmap();
        let mut aos = vec![0.0; self.n * Q];
        for c in 0..self.n {
            for i in 0..Q {
                aos[c * Q + i] = soa[i * self.n + c];
            }
        }
        aos
    }

    /// Read the ink buffer (dye, dye·hue, temperature, smoke). Blocks.
    pub fn ink(&mut self) -> Vec<[f32; 4]> {
        let bytes = (self.n * 16) as u64;
        let stage = self.readback.staging(&self.device, bytes);
        let mut enc = self.device.create_command_encoder(&Default::default());
        // The current ink is buffer c.
        enc.copy_buffer_to_buffer(&self.inks[0], 0, &stage, 0, bytes);
        self.queue.submit([enc.finish()]);
        let slice = stage.slice(..);
        slice.map_async(wgpu::MapMode::Read, |_| {});
        let _ = self.device.poll(wgpu::Maintain::Wait);
        let v = bytemuck::cast_slice(&slice.get_mapped_range()).to_vec();
        stage.unmap();
        v
    }
}
