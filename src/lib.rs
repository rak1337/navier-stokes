//! `navier-stokes` — a 2D incompressible Navier–Stokes engine built on the lattice Boltzmann method.
//!
//! The flow solver ([`lbm::Lbm`]) is a D2Q9 BGK lattice Boltzmann scheme with optional
//! Smagorinsky large-eddy simulation, Guo body forcing and halfway bounce-back obstacles.
//! In the low-Mach limit it recovers
//!
//! ```text
//! ∂u/∂t + (u·∇)u = −∇p/ρ + ν∇²u + g,     ∇·u = 0
//! ```
//!
//! Passive or active scalars (dye, temperature) ride on the velocity field via
//! [`scalar::Scalar`]. [`sim::Sim`] glues the pieces together, [`scenarios`] holds ready-made
//! cases, [`render`] turns fields into images and [`validation`] checks the solver against
//! analytic and benchmark solutions.
//!
//! All quantities are in lattice units: one cell = 1, one step = 1, density ≈ 1.
//! Choose a reference velocity `U` (keep it below ~0.1 so Mach = U·√3 stays small) and a
//! length `L` in cells; the viscosity follows from the Reynolds number, `ν = U·L / Re`.

// Lattice code loops over the Q directions and reads several per-direction tables (CX, CY, W,
// OPP) with one index, which clippy's range-loop lint would turn into zipped iterators. Casts
// from `Real` are no-ops in the default f32 build but needed with the `f64` feature.
#![allow(clippy::needless_range_loop, clippy::unnecessary_cast)]

/// Floating-point type of the CPU solver: `f32` by default, `f64` with the `f64` feature.
#[cfg(not(feature = "f64"))]
pub type Real = f32;
#[cfg(feature = "f64")]
pub type Real = f64;

#[cfg(all(feature = "f64", feature = "gpu"))]
compile_error!("the f64 feature is for the headless CPU solver; build with --no-default-features --features f64");

pub mod arnoldi;
pub mod art;
pub mod audio;
pub mod benchmark;
pub mod bodyart;
pub mod diagnostics;
pub mod errmodel;
pub mod geometry;
#[cfg(feature = "gpu")]
pub mod gpu;
pub mod lattice;
pub mod gapmodes;
pub mod lbm;
pub mod linalg;
pub mod machine;
pub mod mms;
pub mod perturb;
pub mod porous;
pub mod stability;
pub mod mathtex;
pub mod output;
pub mod render;
pub mod scalar;
pub mod scenarios;
pub mod sim;
pub mod spectrum;
pub mod study;
#[cfg(feature = "studio")]
pub mod studio;
pub mod tracers;
pub mod validation;
