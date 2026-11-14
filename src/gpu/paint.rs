//! The GPU picture of a [`Flow`]: the field and dye in a linear HDR target, the tracer
//! particles as additive comets, the obstacles with a rim light and shadow, then bloom, ACES
//! tone mapping, vignette and grain into an sRGB texture that egui (or a PNG) can show.
//!
//! Nothing here reads back from the GPU except [`Painter::capture`], which is asynchronous.

use super::flow::Flow;
use super::shaders;
use super::util::{self, Readback, Slot};
use crate::geometry::Part;
use bytemuck::{Pod, Zeroable};
use wgpu::util::DeviceExt;

/// HDR working format.
const HDR: wgpu::TextureFormat = wgpu::TextureFormat::Rgba16Float;
/// Output format (egui expects sRGB textures).
pub const OUT: wgpu::TextureFormat = wgpu::TextureFormat::Rgba8UnormSrgb;
/// Bloom mip levels below the half-resolution bright pass.
const BLOOM_LEVELS: usize = 5;

/// What the picture shows and how it is graded.
#[derive(Clone, Copy, Debug)]
pub struct Look {
    /// 0 aurora, 1 dye, 2 vorticity, 3 speed, 4 pressure, 5 temperature, 6 a momentum term.
    pub look: u32,
    /// Multiplier on the vorticity that saturates the colour. 1 is the automatic scale (the
    /// 98.5th percentile of |ω| over the fluid, see [`Painter::observe`]).
    pub vort_scale: f32,
    /// Term value (in U³/L) that saturates the colour.
    pub term_scale: f32,
    pub t_lo: f32,
    pub t_hi: f32,
    pub ink_gain: f32,
    /// Vorticity glow under the smoke.
    pub glow: f32,
    pub contours: f32,
    /// Hue rotation of the dye palette (turns).
    pub hue: f32,
    pub exposure: f32,
    pub bloom: f32,
    pub threshold: f32,
    pub particles: bool,
    /// Comet width in pixels.
    pub particle_width: f32,
    pub particle_gain: f32,
    /// Comet length: the distance travelled in this many solver steps.
    pub trail: f32,
    /// 0: coloured by speed, 1: white.
    pub particle_colour: u32,
}

impl Default for Look {
    fn default() -> Self {
        Look {
            look: 0,
            vort_scale: 1.0,
            term_scale: 1.0,
            t_lo: 0.0,
            t_hi: 1.0,
            ink_gain: 1.0,
            glow: 0.55,
            contours: 0.35,
            hue: 0.0,
            exposure: 1.0,
            bloom: 0.55,
            threshold: 0.75,
            particles: true,
            particle_width: 1.0,
            particle_gain: 0.22,
            trail: 240.0,
            particle_colour: 0,
        }
    }
}

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable)]
struct SceneU {
    view: [f32; 4],
    grid: [f32; 4],
    target: [f32; 4],
    scales: [f32; 4],
    opts: [f32; 4],
    /// Grid rectangle the view-matched parts texture covers (x0, y0, w, h); w = 0 when none.
    prect: [f32; 4],
}

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable)]
struct DrawU {
    view: [f32; 4],
    target_w: f32,
    target_h: f32,
    width: f32,
    gain: f32,
    u_ref: f32,
    trail: f32,
    colour: u32,
    time: f32,
}

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable)]
struct PostU {
    texel: [f32; 2],
    threshold: f32,
    knee: f32,
    strength: f32,
    exposure: f32,
    time: f32,
    encode: f32,
}

/// Size-dependent render targets and the bind groups that read them.
struct Targets {
    w: u32,
    h: u32,
    hdr: wgpu::TextureView,
    out_tex: wgpu::Texture,
    out: wgpu::TextureView,
    mips: Vec<(wgpu::TextureView, u32, u32)>,
    /// Bright pass, downsamples, upsamples, final.
    post: Vec<(wgpu::BindGroup, wgpu::Buffer)>,
}

pub struct Painter {
    scene_pl: wgpu::RenderPipeline,
    solids_pl: wgpu::RenderPipeline,
    parts_pl: wgpu::RenderPipeline,
    bright_pl: wgpu::RenderPipeline,
    down_pl: wgpu::RenderPipeline,
    up_pl: wgpu::RenderPipeline,
    final_pl: wgpu::RenderPipeline,
    post_l: wgpu::BindGroupLayout,
    sampler: wgpu::Sampler,
    dummy: wgpu::TextureView,
    scene_u: wgpu::Buffer,
    draw_u: wgpu::Buffer,
    scene_g: wgpu::BindGroup,
    scene_l: wgpu::BindGroupLayout,
    /// Views bound to the scene group: velocity, ink, parts, cells.
    scene_views: [wgpu::TextureView; 4],
    pview: PartsView,
    draw_g: wgpu::BindGroup,
    cells: wgpu::Texture,
    nx: u32,
    ny: u32,
    t: Targets,
    captures: Readback<(u32, u32)>,
    /// Automatic vorticity scale in U/L, smoothed over observations.
    w_auto: Option<f32>,
}

/// 98.5th percentile of |ω|·L/U over fluid cells of a macroscopic field (ρ, ux, uy, T),
/// sampled on a sparse lattice so it costs well under a millisecond.
pub fn vorticity_scale(mac: &[[f32; 4]], solid: &[bool], nx: usize, ny: usize, u_ref: f32, l_ref: f32) -> f32 {
    let stride = ((nx * ny) as f32 / 40_000.0).sqrt().max(1.0) as usize;
    let mut v = Vec::with_capacity(40_000);
    for y in (1..ny.saturating_sub(1)).step_by(stride) {
        for x in (1..nx.saturating_sub(1)).step_by(stride) {
            let k = y * nx + x;
            if solid[k] || solid[k - 1] || solid[k + 1] || solid[k - nx] || solid[k + nx] {
                continue;
            }
            let w = 0.5 * ((mac[k + 1][2] - mac[k - 1][2]) - (mac[k + nx][1] - mac[k - nx][1]));
            if w.is_finite() {
                v.push(w.abs());
            }
        }
    }
    if v.is_empty() {
        return 1.0;
    }
    let k = ((v.len() as f32 * 0.985) as usize).min(v.len() - 1);
    let p = *v.select_nth_unstable_by(k, |a, b| a.total_cmp(b)).1;
    (p * l_ref / u_ref.max(1e-6)).max(0.05)
}

fn tex(device: &wgpu::Device, label: &str, w: u32, h: u32, format: wgpu::TextureFormat, usage: wgpu::TextureUsages) -> wgpu::Texture {
    device.create_texture(&wgpu::TextureDescriptor {
        label: Some(label),
        size: wgpu::Extent3d { width: w.max(1), height: h.max(1), depth_or_array_layers: 1 },
        mip_level_count: 1,
        sample_count: 1,
        dimension: wgpu::TextureDimension::D2,
        format,
        usage,
        view_formats: &[],
    })
}

fn view(t: &wgpu::Texture) -> wgpu::TextureView {
    t.create_view(&Default::default())
}

fn pipeline(
    device: &wgpu::Device,
    module: &wgpu::ShaderModule,
    layout: &wgpu::BindGroupLayout,
    vs: &str,
    fs: &str,
    format: wgpu::TextureFormat,
    blend: Option<wgpu::BlendState>,
) -> wgpu::RenderPipeline {
    device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
        label: Some(fs),
        layout: Some(&util::pipeline_layout(device, layout)),
        vertex: wgpu::VertexState { module, entry_point: Some(vs), buffers: &[], compilation_options: Default::default() },
        fragment: Some(wgpu::FragmentState {
            module,
            entry_point: Some(fs),
            targets: &[Some(wgpu::ColorTargetState { format, blend, write_mask: wgpu::ColorWrites::ALL })],
            compilation_options: Default::default(),
        }),
        primitive: Default::default(),
        depth_stencil: None,
        multisample: Default::default(),
        multiview: None,
        cache: None,
    })
}

const ADD: wgpu::BlendState = wgpu::BlendState {
    color: wgpu::BlendComponent { src_factor: wgpu::BlendFactor::One, dst_factor: wgpu::BlendFactor::One, operation: wgpu::BlendOperation::Add },
    alpha: wgpu::BlendComponent { src_factor: wgpu::BlendFactor::One, dst_factor: wgpu::BlendFactor::One, operation: wgpu::BlendOperation::Add },
};

/// The parts drawn for the current view at the output's resolution, so they stay sharp at any
/// zoom (the fixed texture has only a few pixels per cell).
struct PartsView {
    parts: Vec<Part>,
    tex: wgpu::Texture,
    view: wgpu::TextureView,
    size: (u32, u32),
    /// The view drawn into `tex`.
    rect: [f32; 4],
    /// The last view seen and for how many frames it has held.
    seen: [f32; 4],
    still: u32,
}

impl PartsView {
    fn new(device: &wgpu::Device, parts: &[Part]) -> PartsView {
        let tex = parts_view_tex(device, 1, 1);
        let view = tex.create_view(&Default::default());
        PartsView { parts: parts.to_vec(), tex, view, size: (1, 1), rect: [0.0; 4], seen: [0.0; 4], still: 0 }
    }
}

fn parts_view_tex(device: &wgpu::Device, w: u32, h: u32) -> wgpu::Texture {
    tex(device, "parts view", w, h, wgpu::TextureFormat::Rgba8UnormSrgb, wgpu::TextureUsages::TEXTURE_BINDING | wgpu::TextureUsages::COPY_DST)
}

fn scene_group(
    device: &wgpu::Device,
    l: &wgpu::BindGroupLayout,
    u: &wgpu::Buffer,
    sampler: &wgpu::Sampler,
    v: &[wgpu::TextureView; 4],
    pview: &wgpu::TextureView,
) -> wgpu::BindGroup {
    util::group(
        device,
        l,
        &[
            (0, u.as_entire_binding()),
            (1, wgpu::BindingResource::TextureView(&v[0])),
            (2, wgpu::BindingResource::TextureView(&v[1])),
            (3, wgpu::BindingResource::Sampler(sampler)),
            (4, wgpu::BindingResource::TextureView(&v[2])),
            (5, wgpu::BindingResource::TextureView(&v[3])),
            (6, wgpu::BindingResource::TextureView(pview)),
        ],
    )
}

/// Supersampling of the parts texture: as sharp as the GPU allows, up to 4 pixels a cell.
fn parts_supersampling(nx: usize, ny: usize, max_dim: u32) -> u32 {
    let m = nx.max(ny).max(1) as u32;
    (max_dim.min(4096) / m).clamp(1, 4)
}

impl Painter {
    /// A painter for `flow`, whose designed obstacle `parts` are drawn as vectors.
    pub fn new(device: &wgpu::Device, queue: &wgpu::Queue, flow: &Flow, parts: &[Part], w: u32, h: u32) -> Painter {
        let frag = wgpu::ShaderStages::FRAGMENT;
        let scene_l = util::layout(
            device,
            "scene",
            frag,
            &[(0, Slot::Uniform), (1, Slot::Tex), (2, Slot::Tex), (3, Slot::Sampler), (4, Slot::Tex), (5, Slot::Tex), (6, Slot::Tex)],
        );
        let draw_l = util::layout(device, "draw", wgpu::ShaderStages::VERTEX_FRAGMENT, &[(0, Slot::Uniform), (1, Slot::Ro)]);
        let post_l = util::layout(device, "post", frag, &[(0, Slot::Uniform), (1, Slot::Tex), (2, Slot::Sampler), (3, Slot::Tex)]);

        let scene_m = util::module(device, "scene", shaders::SCENE);
        let parts_m = util::module(device, "particles", shaders::PARTICLES);
        let post_m = util::module(device, "post", shaders::POST);
        let over = wgpu::BlendState::PREMULTIPLIED_ALPHA_BLENDING;
        let scene_pl = pipeline(device, &scene_m, &scene_l, "vs_full", "fs_scene", HDR, None);
        let solids_pl = pipeline(device, &scene_m, &scene_l, "vs_full", "fs_solids", HDR, Some(over));
        let parts_pl = pipeline(device, &parts_m, &draw_l, "vs", "fs", HDR, Some(ADD));
        let bright_pl = pipeline(device, &post_m, &post_l, "vs_full", "fs_bright", HDR, None);
        let down_pl = pipeline(device, &post_m, &post_l, "vs_full", "fs_down", HDR, None);
        let up_pl = pipeline(device, &post_m, &post_l, "vs_full", "fs_up", HDR, Some(ADD));
        let final_pl = pipeline(device, &post_m, &post_l, "vs_full", "fs_final", OUT, None);

        let sampler = device.create_sampler(&wgpu::SamplerDescriptor {
            label: Some("linear"),
            address_mode_u: wgpu::AddressMode::ClampToEdge,
            address_mode_v: wgpu::AddressMode::ClampToEdge,
            mag_filter: wgpu::FilterMode::Linear,
            min_filter: wgpu::FilterMode::Linear,
            ..Default::default()
        });
        let dummy = view(&tex(device, "dummy", 1, 1, HDR, wgpu::TextureUsages::TEXTURE_BINDING));

        // Designed parts, drawn once with tiny-skia at a few pixels per cell.
        let (nx, ny) = (flow.nx as u32, flow.ny as u32);
        let ss = parts_supersampling(flow.nx, flow.ny, device.limits().max_texture_dimension_2d);
        let (pw, ph) = if parts.is_empty() { (1, 1) } else { (nx * ss, ny * ss) };
        let mut pm = tiny_skia::Pixmap::new(pw, ph).expect("parts texture size");
        if !parts.is_empty() {
            let s = ss as f32;
            crate::art::draw_parts(&mut pm, parts, &|x, y| (x as f32 * s, y as f32 * s), s, (0.6 * s).max(1.0));
        }
        let parts_tex = device.create_texture_with_data(
            queue,
            &wgpu::TextureDescriptor {
                label: Some("parts"),
                size: wgpu::Extent3d { width: pw, height: ph, depth_or_array_layers: 1 },
                mip_level_count: 1,
                sample_count: 1,
                dimension: wgpu::TextureDimension::D2,
                format: wgpu::TextureFormat::Rgba8UnormSrgb,
                usage: wgpu::TextureUsages::TEXTURE_BINDING,
                view_formats: &[],
            },
            Default::default(),
            pm.data(),
        );
        let cells = tex(device, "cells", nx, ny, wgpu::TextureFormat::R8Unorm, wgpu::TextureUsages::TEXTURE_BINDING | wgpu::TextureUsages::COPY_DST);

        let scene_u = util::uniform(device, "scene", std::mem::size_of::<SceneU>() as u64);
        let draw_u = util::uniform(device, "draw", std::mem::size_of::<DrawU>() as u64);
        let (tv, ti, tp, tc) = (view(&flow.tvel), view(&flow.tink), view(&parts_tex), view(&cells));
        let pview = PartsView::new(device, parts);
        let scene_views = [tv, ti, tp, tc];
        let scene_g = scene_group(device, &scene_l, &scene_u, &sampler, &scene_views, &pview.view);
        let draw_g = util::group(device, &draw_l, &[(0, draw_u.as_entire_binding()), (1, flow.parts.as_entire_binding())]);

        let t = Self::targets(device, &post_l, &sampler, &dummy, w, h);
        Painter {
            scene_pl,
            solids_pl,
            parts_pl,
            bright_pl,
            down_pl,
            up_pl,
            final_pl,
            post_l,
            sampler,
            dummy,
            scene_u,
            draw_u,
            scene_g,
            scene_l,
            scene_views,
            pview,
            draw_g,
            cells,
            nx,
            ny,
            t,
            captures: Readback::default(),
            w_auto: None,
        }
    }

    fn targets(device: &wgpu::Device, post_l: &wgpu::BindGroupLayout, sampler: &wgpu::Sampler, dummy: &wgpu::TextureView, w: u32, h: u32) -> Targets {
        let (w, h) = (w.max(1), h.max(1));
        let rt = wgpu::TextureUsages::RENDER_ATTACHMENT | wgpu::TextureUsages::TEXTURE_BINDING;
        let hdr = view(&tex(device, "hdr", w, h, HDR, rt));
        let out_tex = tex(device, "out", w, h, OUT, rt | wgpu::TextureUsages::COPY_SRC);
        let out = view(&out_tex);
        let mut mips = Vec::new();
        let (mut mw, mut mh) = (w, h);
        for i in 0..BLOOM_LEVELS {
            mw = (mw / 2).max(1);
            mh = (mh / 2).max(1);
            mips.push((view(&tex(device, &format!("bloom{i}"), mw, mh, HDR, rt)), mw, mh));
        }
        let size = std::mem::size_of::<PostU>() as u64;
        let mut post = Vec::new();
        let mut add = |src: &wgpu::TextureView, bloom: &wgpu::TextureView| {
            let u = util::uniform(device, "post", size);
            let g = util::group(
                device,
                post_l,
                &[
                    (0, u.as_entire_binding()),
                    (1, wgpu::BindingResource::TextureView(src)),
                    (2, wgpu::BindingResource::Sampler(sampler)),
                    (3, wgpu::BindingResource::TextureView(bloom)),
                ],
            );
            post.push((g, u));
        };
        add(&hdr, dummy);
        for i in 1..BLOOM_LEVELS {
            add(&mips[i - 1].0, dummy);
        }
        for i in (1..BLOOM_LEVELS).rev() {
            add(&mips[i].0, dummy);
        }
        add(&hdr, &mips[0].0);
        Targets { w, h, hdr, out_tex, out, mips, post }
    }

    /// Keep the parts drawn at the output's own resolution: once the view has held still for a
    /// few frames (or the output changed size), draw the visible parts again with tiny-skia for
    /// exactly this view. Returns the grid rectangle that drawing covers, or zeros while the
    /// shader should use the fixed supersampled texture.
    fn update_parts_view(&mut self, device: &wgpu::Device, queue: &wgpu::Queue, view: [f32; 4]) -> [f32; 4] {
        let pv = &mut self.pview;
        if pv.parts.is_empty() {
            return [0.0; 4];
        }
        let size = (self.t.w, self.t.h);
        if view == pv.seen {
            pv.still = pv.still.saturating_add(1);
        } else {
            pv.seen = view;
            pv.still = 0;
        }
        let resized = pv.size != size;
        if (resized || pv.still >= 3) && (resized || view != pv.rect) {
            let (w, h) = size;
            let mut pm = tiny_skia::Pixmap::new(w, h).expect("parts view size");
            let s = w as f32 / view[2].max(1e-3);
            let tf = |x: f64, y: f64| (((x as f32) - view[0]) * s, ((y as f32) - view[1]) * (h as f32 / view[3].max(1e-3)));
            crate::art::draw_parts(&mut pm, &pv.parts, &tf, s, (0.5 * s).clamp(1.0, 2.5));
            if resized {
                pv.tex = parts_view_tex(device, w, h);
                pv.view = pv.tex.create_view(&Default::default());
                pv.size = size;
                self.scene_g = scene_group(device, &self.scene_l, &self.scene_u, &self.sampler, &self.scene_views, &pv.view);
            }
            queue.write_texture(
                wgpu::TexelCopyTextureInfo { texture: &pv.tex, mip_level: 0, origin: wgpu::Origin3d::ZERO, aspect: wgpu::TextureAspect::All },
                pm.data(),
                wgpu::TexelCopyBufferLayout { offset: 0, bytes_per_row: Some(4 * w), rows_per_image: Some(h) },
                wgpu::Extent3d { width: w, height: h, depth_or_array_layers: 1 },
            );
            pv.rect = view;
        }
        if pv.size == size && pv.rect[2] > 0.0 {
            pv.rect
        } else {
            [0.0; 4]
        }
    }

    /// Change the output size (cheap when it is unchanged).
    pub fn resize(&mut self, device: &wgpu::Device, w: u32, h: u32) {
        if (w.max(1), h.max(1)) != (self.t.w, self.t.h) {
            self.t = Self::targets(device, &self.post_l, &self.sampler, &self.dummy, w, h);
        }
    }

    pub fn size(&self) -> (u32, u32) {
        (self.t.w, self.t.h)
    }

    /// The finished picture (sRGB).
    pub fn output(&self) -> &wgpu::TextureView {
        &self.t.out
    }

    /// Paint `flow` into the output. `view` is the visible grid rectangle (x0, y0, width,
    /// height in cells) and `time` the wall-clock time in seconds (for the grain).
    /// Feed a macroscopic field back (from [`Flow::request_fields`]) to update the automatic
    /// colour scale for vorticity.
    pub fn observe(&mut self, flow: &Flow, mac: &[[f32; 4]]) {
        let new = vorticity_scale(mac, flow.solid(), flow.nx, flow.ny, flow.u_ref, flow.l_ref as f32);
        self.w_auto = Some(match self.w_auto {
            Some(old) => 0.85 * old + 0.15 * new,
            None => new,
        });
    }

    /// The vorticity (in U/L) that saturates the colour now.
    pub fn vorticity_scale(&self) -> f32 {
        self.w_auto.unwrap_or(3.0)
    }

    pub fn render(&mut self, device: &wgpu::Device, queue: &wgpu::Queue, flow: &mut Flow, view: [f32; 4], look: &Look, time: f32) {
        if flow.solid_dirty {
            let solid = flow.solid();
            let mask = flow.parts_mask();
            let data: Vec<u8> = (0..solid.len()).map(|k| if solid[k] && !mask[k] { 255 } else { 0 }).collect();
            queue.write_texture(
                wgpu::TexelCopyTextureInfo { texture: &self.cells, mip_level: 0, origin: wgpu::Origin3d::ZERO, aspect: wgpu::TextureAspect::All },
                &data,
                wgpu::TexelCopyBufferLayout { offset: 0, bytes_per_row: Some(self.nx), rows_per_image: Some(self.ny) },
                wgpu::Extent3d { width: self.nx, height: self.ny, depth_or_array_layers: 1 },
            );
            flow.solid_dirty = false;
        }
        let (w, h) = (self.t.w as f32, self.t.h as f32);
        let su = SceneU {
            view,
            grid: [self.nx as f32, self.ny as f32, 1.0, 0.0],
            target: [w, h, time, look.look as f32],
            scales: [look.vort_scale * self.vorticity_scale(), look.term_scale, look.t_lo, look.t_hi],
            opts: [look.ink_gain, look.glow, look.contours, look.hue],
            prect: [0.0; 4],
        };
        let su = SceneU { prect: self.update_parts_view(device, queue, view), ..su };
        queue.write_buffer(&self.scene_u, 0, bytemuck::bytes_of(&su));
        // Thinner comets when zoomed out, so a dense field stays a texture and not a fog.
        let px_per_cell = w / view[2].max(1.0);
        let du = DrawU {
            view,
            target_w: w,
            target_h: h,
            width: look.particle_width * px_per_cell.clamp(0.6, 2.0),
            gain: look.particle_gain,
            u_ref: flow.u_ref,
            trail: look.trail,
            colour: look.particle_colour,
            time,
        };
        queue.write_buffer(&self.draw_u, 0, bytemuck::bytes_of(&du));

        let mut enc = device.create_command_encoder(&Default::default());
        {
            let mut rp = pass(&mut enc, &self.t.hdr, true);
            rp.set_bind_group(0, &self.scene_g, &[]);
            rp.set_pipeline(&self.scene_pl);
            rp.draw(0..3, 0..1);
            if look.particles && flow.live > 0 {
                rp.set_pipeline(&self.parts_pl);
                rp.set_bind_group(0, &self.draw_g, &[]);
                rp.draw(0..6, 0..flow.live);
            }
            rp.set_pipeline(&self.solids_pl);
            rp.set_bind_group(0, &self.scene_g, &[]);
            rp.draw(0..3, 0..1);
        }

        // Bloom: bright pass to half size, down the chain, back up adding each level.
        let knee = 0.5 * look.threshold.max(0.05);
        let post = |enc: &mut wgpu::CommandEncoder, i: usize, pl: &wgpu::RenderPipeline, dst: &wgpu::TextureView, clear: bool, texel: [f32; 2], strength: f32| {
            let (g, u) = &self.t.post[i];
            let pu = PostU { texel, threshold: look.threshold, knee, strength, exposure: look.exposure, time, encode: 0.0 };
            queue.write_buffer(u, 0, bytemuck::bytes_of(&pu));
            let mut rp = pass(enc, dst, clear);
            rp.set_pipeline(pl);
            rp.set_bind_group(0, g, &[]);
            rp.draw(0..3, 0..1);
        };
        let texel = |w: u32, h: u32| [1.0 / w as f32, 1.0 / h as f32];
        let m = &self.t.mips;
        post(&mut enc, 0, &self.bright_pl, &m[0].0, true, texel(self.t.w, self.t.h), 1.0);
        for i in 1..BLOOM_LEVELS {
            post(&mut enc, i, &self.down_pl, &m[i].0, true, texel(m[i - 1].1, m[i - 1].2), 1.0);
        }
        for (j, i) in (1..BLOOM_LEVELS).rev().enumerate() {
            post(&mut enc, BLOOM_LEVELS + j, &self.up_pl, &m[i - 1].0, false, texel(m[i].1, m[i].2), 1.0);
        }
        post(&mut enc, 2 * BLOOM_LEVELS - 1, &self.final_pl, &self.t.out, true, texel(self.t.w, self.t.h), look.bloom);
        queue.submit([enc.finish()]);
    }

    /// Copy the current picture to the CPU; it arrives as RGBA8 from [`Painter::captured`].
    pub fn capture(&mut self, device: &wgpu::Device, queue: &wgpu::Queue) {
        let (w, h) = (self.t.w, self.t.h);
        let row = (w * 4).div_ceil(256) * 256;
        let buf = self.captures.staging(device, (row * h) as u64);
        let mut enc = device.create_command_encoder(&Default::default());
        enc.copy_texture_to_buffer(
            wgpu::TexelCopyTextureInfo { texture: &self.t.out_tex, mip_level: 0, origin: wgpu::Origin3d::ZERO, aspect: wgpu::TextureAspect::All },
            wgpu::TexelCopyBufferInfo {
                buffer: &buf,
                layout: wgpu::TexelCopyBufferLayout { offset: 0, bytes_per_row: Some(row), rows_per_image: Some(h) },
            },
            wgpu::Extent3d { width: w, height: h, depth_or_array_layers: 1 },
        );
        queue.submit([enc.finish()]);
        self.captures.map(buf, (w, h));
    }

    pub fn captures_pending(&self) -> bool {
        self.captures.in_flight(|_| true)
    }

    /// Finished captures as (width, height, tightly packed RGBA8). `wait` blocks for them.
    pub fn captured(&mut self, device: &wgpu::Device, wait: bool) -> Vec<(u32, u32, Vec<u8>)> {
        let done = if wait { self.captures.wait(device) } else { self.captures.collect(device) };
        done.into_iter()
            .map(|((w, h), bytes)| {
                let row = ((w * 4).div_ceil(256) * 256) as usize;
                let mut px = Vec::with_capacity((w * h * 4) as usize);
                for y in 0..h as usize {
                    px.extend_from_slice(&bytes[y * row..y * row + w as usize * 4]);
                }
                (w, h, px)
            })
            .collect()
    }
}

fn pass<'a>(enc: &'a mut wgpu::CommandEncoder, target: &'a wgpu::TextureView, clear: bool) -> wgpu::RenderPass<'a> {
    enc.begin_render_pass(&wgpu::RenderPassDescriptor {
        label: None,
        color_attachments: &[Some(wgpu::RenderPassColorAttachment {
            view: target,
            resolve_target: None,
            ops: wgpu::Operations {
                load: if clear { wgpu::LoadOp::Clear(wgpu::Color::BLACK) } else { wgpu::LoadOp::Load },
                store: wgpu::StoreOp::Store,
            },
        })],
        depth_stencil_attachment: None,
        timestamp_writes: None,
        occlusion_query_set: None,
    })
}
