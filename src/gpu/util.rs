//! Small wgpu helpers: bind group layouts from a list of slots, bind groups, buffers and an
//! asynchronous readback pool.

use std::sync::atomic::{AtomicU8, Ordering};
use std::sync::Arc;
use wgpu::util::DeviceExt;

/// One binding slot of a layout.
#[derive(Clone, Copy)]
pub enum Slot {
    Uniform,
    /// Uniform with a dynamic offset and this binding size.
    UniformDyn(u64),
    Ro,
    Rw,
    Tex,
    /// Write-only storage texture.
    Store(wgpu::TextureFormat),
    Sampler,
}

pub fn layout(device: &wgpu::Device, label: &str, vis: wgpu::ShaderStages, slots: &[(u32, Slot)]) -> wgpu::BindGroupLayout {
    let entries: Vec<wgpu::BindGroupLayoutEntry> = slots
        .iter()
        .map(|&(binding, s)| {
            let buf = |ty, dynamic: bool, size: Option<u64>| wgpu::BindingType::Buffer {
                ty,
                has_dynamic_offset: dynamic,
                min_binding_size: size.and_then(wgpu::BufferSize::new),
            };
            let ty = match s {
                Slot::Uniform => buf(wgpu::BufferBindingType::Uniform, false, None),
                Slot::UniformDyn(n) => buf(wgpu::BufferBindingType::Uniform, true, Some(n)),
                Slot::Ro => buf(wgpu::BufferBindingType::Storage { read_only: true }, false, None),
                Slot::Rw => buf(wgpu::BufferBindingType::Storage { read_only: false }, false, None),
                Slot::Tex => wgpu::BindingType::Texture {
                    sample_type: wgpu::TextureSampleType::Float { filterable: true },
                    view_dimension: wgpu::TextureViewDimension::D2,
                    multisampled: false,
                },
                Slot::Store(format) => wgpu::BindingType::StorageTexture {
                    access: wgpu::StorageTextureAccess::WriteOnly,
                    format,
                    view_dimension: wgpu::TextureViewDimension::D2,
                },
                Slot::Sampler => wgpu::BindingType::Sampler(wgpu::SamplerBindingType::Filtering),
            };
            wgpu::BindGroupLayoutEntry { binding, visibility: vis, ty, count: None }
        })
        .collect();
    device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor { label: Some(label), entries: &entries })
}

pub fn group(device: &wgpu::Device, layout: &wgpu::BindGroupLayout, entries: &[(u32, wgpu::BindingResource)]) -> wgpu::BindGroup {
    let entries: Vec<wgpu::BindGroupEntry> =
        entries.iter().map(|(b, r)| wgpu::BindGroupEntry { binding: *b, resource: r.clone() }).collect();
    device.create_bind_group(&wgpu::BindGroupDescriptor { label: None, layout, entries: &entries })
}

pub fn pipeline_layout(device: &wgpu::Device, l: &wgpu::BindGroupLayout) -> wgpu::PipelineLayout {
    device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor { label: None, bind_group_layouts: &[l], push_constant_ranges: &[] })
}

pub fn compute(device: &wgpu::Device, module: &wgpu::ShaderModule, l: &wgpu::BindGroupLayout, entry: &str) -> wgpu::ComputePipeline {
    device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
        label: Some(entry),
        layout: Some(&pipeline_layout(device, l)),
        module,
        entry_point: Some(entry),
        compilation_options: Default::default(),
        cache: None,
    })
}

pub fn module(device: &wgpu::Device, label: &str, src: &str) -> wgpu::ShaderModule {
    device.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some(label), source: wgpu::ShaderSource::Wgsl(src.into()) })
}

pub fn storage(device: &wgpu::Device, label: &str, data: &[u8]) -> wgpu::Buffer {
    device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
        label: Some(label),
        contents: data,
        usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::COPY_SRC,
    })
}

pub fn uniform(device: &wgpu::Device, label: &str, size: u64) -> wgpu::Buffer {
    device.create_buffer(&wgpu::BufferDescriptor {
        label: Some(label),
        size,
        usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
        mapped_at_creation: false,
    })
}

const WAITING: u8 = 0;
const DONE: u8 = 1;
const FAILED: u8 = 2;

/// A copy to the CPU in flight.
pub struct Pending<T> {
    pub buf: wgpu::Buffer,
    state: Arc<AtomicU8>,
    pub tag: T,
}

/// Readbacks that never block: buffers are mapped asynchronously and collected once the GPU
/// has finished with them. Staging buffers are reused.
pub struct Readback<T> {
    free: Vec<wgpu::Buffer>,
    pending: Vec<Pending<T>>,
}

impl<T> Default for Readback<T> {
    fn default() -> Self {
        Readback { free: Vec::new(), pending: Vec::new() }
    }
}

impl<T> Readback<T> {
    /// A staging buffer of `size` bytes to copy into.
    pub fn staging(&mut self, device: &wgpu::Device, size: u64) -> wgpu::Buffer {
        if let Some(i) = self.free.iter().position(|b| b.size() == size) {
            return self.free.swap_remove(i);
        }
        device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("readback"),
            size,
            usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        })
    }

    /// Start mapping `buf` (call after the submit that copies into it).
    pub fn map(&mut self, buf: wgpu::Buffer, tag: T) {
        let state = Arc::new(AtomicU8::new(WAITING));
        let s = state.clone();
        buf.slice(..).map_async(wgpu::MapMode::Read, move |r| {
            s.store(if r.is_ok() { DONE } else { FAILED }, Ordering::Release);
        });
        self.pending.push(Pending { buf, state, tag });
    }

    pub fn in_flight(&self, f: impl Fn(&T) -> bool) -> bool {
        self.pending.iter().any(|p| f(&p.tag))
    }

    /// Finished copies, oldest first, as (tag, bytes).
    pub fn collect(&mut self, device: &wgpu::Device) -> Vec<(T, Vec<u8>)> {
        let _ = device.poll(wgpu::Maintain::Poll);
        let mut out = Vec::new();
        // Results are handed out in order: stop at the first copy still waiting.
        while let Some(p) = self.pending.first() {
            match p.state.load(Ordering::Acquire) {
                WAITING => break,
                st => {
                    let p = self.pending.remove(0);
                    if st == DONE {
                        let bytes = p.buf.slice(..).get_mapped_range().to_vec();
                        p.buf.unmap();
                        out.push((p.tag, bytes));
                        if self.free.len() < 8 {
                            self.free.push(p.buf);
                        }
                    }
                }
            }
        }
        out
    }

    /// Block until everything in flight has landed (tests and recording).
    pub fn wait(&mut self, device: &wgpu::Device) -> Vec<(T, Vec<u8>)> {
        let _ = device.poll(wgpu::Maintain::Wait);
        self.collect(device)
    }
}
