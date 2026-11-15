//! GPU solver and renderer.

pub mod flow;
pub mod paint;
pub mod shaders;
pub mod util;

/// A device without a window, for tests and offline rendering. `None` when there is no adapter.
pub fn headless() -> Option<(wgpu::Device, wgpu::Queue)> {
    let instance = wgpu::Instance::new(&wgpu::InstanceDescriptor::default());
    let adapter = pollster::block_on(instance.request_adapter(&wgpu::RequestAdapterOptions {
        power_preference: wgpu::PowerPreference::HighPerformance,
        ..Default::default()
    }))?;
    pollster::block_on(adapter.request_device(
        &wgpu::DeviceDescriptor { label: Some("navier-stokes"), required_features: wgpu::Features::empty(), required_limits: adapter.limits(), memory_hints: Default::default() },
        None,
    ))
    .ok()
}
