# navier

**Watch air flow around a race car, a cylinder, a wing or a city block, computed live from the
equations of fluid motion, and see what those equations mean while it runs.**

`navier` is a 2D fluid simulator written in Rust. It comes with:

- **`nsim studio`**, an interactive app. The flow is solved on the GPU, and you can steer it,
  draw walls into it, and take its equations apart term by term.
- **`nsim run`**, which writes images, video, a sound track of the wake and a CSV of forces.
- **`nsim validate`**, which checks the solver against known exact and benchmark answers.
- **`nsim study`**, which refines the grid step by step and reports how fast the error falls.

The method is derived in [docs/theory.md](docs/theory.md), the evidence that the code is right
is in [docs/verification.md](docs/verification.md), and [docs/reading.md](docs/reading.md) is a
reading path through the literature, with room for your own notes.

![nsim run racecar: dye lines in the air show the vortices shed by the wheels and wings](docs/racecar.png)

## What are the Navier–Stokes equations?

Every fluid you meet obeys the same two equations: air over a car, water in a pipe, blood in an
artery, smoke from a chimney, wind between buildings. They were written down by Navier and
Stokes between 1822 and 1845:

```text
∂u/∂t + (u·∇)u = −(1/ρ)∇p + ν∇²u + g        ∇·u = 0
```

The first equation is Newton's second law, F = ma, for a small parcel of fluid. Each term has a
plain meaning:

| Term | What it means |
| --- | --- |
| ∂u/∂t | How fast the velocity at a fixed point is changing |
| (u·∇)u | The fluid carries its own motion along with it. This term is nonlinear, and it makes eddies and turbulence. |
| −(1/ρ)∇p | Fluid is pushed from high pressure towards low pressure |
| ν∇²u | Viscosity, the fluid's internal friction, smooths out differences in speed |
| g | Outside forces such as gravity |
| ∇·u = 0 | Whatever flows into a small box flows out again: the fluid is not squeezed |

The unknowns are *fields*: a velocity u and a pressure p at every point in space, changing in
time. To **solve** the equations is to find those fields for a given shape and inflow.

### Why it matters

- **Engineering.** Drag on cars and planes, lift on wings, wind loads on buildings, cooling of
  chips, and pumps, turbines and pipelines are all designed with flow simulation (CFD) before
  anything is built. Wind tunnels are slow and expensive; a simulation lets you try a hundred
  shapes.
- **Nature and medicine.** Weather and climate models, ocean currents, blood flow and breathing.
- **Mathematics.** Nobody has proved that smooth solutions always exist in 3D. It is one of the
  seven Millennium Prize Problems, with a $1M prize.
- **Why it is hard.** There is no general formula for the answer. The (u·∇)u term makes a flow
  feed back on itself, so small eddies spawn smaller ones down to tiny scales. That is
  turbulence, and it is why the equations are solved numerically, on a grid, one time step at a
  time.

### The one number to know: Reynolds number

Re = U·L/ν compares the push of the fluid's momentum (speed U, size L) with the drag of its
viscosity ν. Two flows with the same shape and the same Re look the same. That is why a small
model in a wind tunnel can stand in for a full-size car, and why this simulator labels each
scenario by Re.

| Re | What you see | Examples |
| --- | --- | --- |
| below 1 | Smooth and syrupy; the flow wraps symmetrically around a body | Bacteria, honey |
| 40 to 200 | A regular street of vortices shed from side to side | Wires singing in the wind |
| 10³ to 10⁵ | Unsteady, turbulent wakes | Cars, birds, buildings |
| 10⁶ and above | Fully turbulent | Aircraft, ships, weather |

### How this project solves them

Most CFD codes discretize the equations directly. `navier` uses the **lattice Boltzmann
method** (LBM) instead. Each grid cell holds nine numbers: how much fluid is moving in each of
nine directions (rest, four sides, four diagonals). Every time step does two simple things:

1. **Stream.** Each number moves to the neighbouring cell in its direction.
2. **Collide.** In each cell the nine numbers relax towards a balanced equilibrium. The rate of
   that relaxation sets the viscosity.

Averaged over the nine directions, these two steps reproduce the Navier–Stokes equations at low
speeds. Because every cell does the same small job independently, the method suits GPUs: the
studio updates hundreds of millions of cells a second. Walls are handled by bouncing the
numbers back where they hit a solid cell. Eddies too small for the grid are modelled with a
turbulence model (Smagorinsky LES). The studio's Guide tab walks through all of this step by
step on the running flow.

## Quick start

You need [Rust](https://rustup.rs) (stable). ffmpeg is optional and adds MP4 output. From the
repository folder:

```bash
cargo build --release
```

Open the studio. It starts with the race car:

```bash
./target/release/nsim studio
```

Or open another scenario:

```bash
./target/release/nsim studio cylinder
```

Render a scenario to files instead. This writes `out/racecar/final.png`, `animation.gif`,
`wake.wav` and `history.csv`:

```bash
./target/release/nsim run racecar --gif --audio
```

Check the solver against known answers:

```bash
./target/release/nsim validate
```

`nsim list` shows every scenario, and `nsim run --help` shows every flag.

## Using the studio

The window has four areas:

- **Centre.** The flow itself. Dye or tracer particles show where the air goes. The live
  equation sits over it; click a term to paint where that term is large.
- **Left.** Pick a scenario and change it. Re, the turbulence model and the speed act at once.
  Resolution (detail) and model settings such as body shape, size, angle of attack or city
  density take effect on **Apply**. Every setting has a line saying what it does.
- **Right.** **Guide** is a short course in eleven chapters: what the equations say, each term,
  Reynolds number, why the problem is hard, how LBM solves it, one time step on a cell you
  pick, walls and turbulence, and what the results are used for. Its numbers come from the
  running flow. **Live math** measures every term of the equation on the flow as it runs.
- **Bottom.** Drag and lift, energy and spectra over time.

Things to try first:

1. Open `cylinder`, then drag Re from 40 to 300 and watch the wake go from steady to a vortex
   street.
2. Pick the **Wall** tool and draw an obstacle into a running flow.
3. Click **Probe**, then click a cell to see its nine populations against equilibrium.
4. Open `airfoil`, raise the angle of attack past about 15° on the left, Apply, and watch the
   wing stall.
5. Press 📷 for a PNG or **Rec** for an MP4. Both go to `out/studio/`.

| Input | Action |
| --- | --- |
| Space | Play or pause |
| → | Step one frame |
| [ and ] | Slower or faster |
| Scroll, right drag | Zoom about the cursor, pan |
| F | Fit the view |
| E | Show or hide the equations |
| R | Reset with the current settings |
| P | Snapshot |
| Esc | Clear the probe |
| ⌘+ and ⌘− | Larger or smaller text (also the Aa slider) |

The studio runs on wgpu: Metal on macOS, Vulkan or OpenGL on Linux, DX12 on Windows. On an
M-series laptop the race car runs at about 700 million cell updates per second (MLUPS) and
120+ fps. The bodies are vector drawings, redrawn at screen resolution whenever the view
settles, so they stay sharp at any zoom. On Linux the studio needs a Vulkan or GL driver and the
window libraries. On Debian or Ubuntu:

```bash
sudo apt install libxkbcommon-dev libwayland-dev libx11-dev libxcursor-dev libxrandr-dev libxi-dev libvulkan1 mesa-vulkan-drivers
```

It runs under both Wayland and X11. For a build without any window (servers, CI), use
`cargo build --release --no-default-features`; `nsim run` and `nsim validate` still work.

## Scenarios

| Scenario | What it shows | `--re` is measured on |
| --- | --- | --- |
| `racecar` | A top-down open-wheel car at Re 10⁴: dye coloured by speed, with the wake turned into sound | car length |
| `cylinder` | The von Kármán vortex street, with Strouhal number and drag. Other bodies via `--shape`. | diameter |
| `airfoil` | Any NACA 4-digit wing section (`--naca 2412 --aoa 8`): lift, drag, stall | chord |
| `city` | Wind through a block of buildings, with gusts at street level | building size |
| `cavity` | Lid-driven cavity, compared with Ghia et al. at Re 100 and 1000 | box size |
| `poiseuille` | Channel flow with an exact parabolic profile | channel height |
| `taylor-green` | A decaying vortex array with exact energy decay | box size |
| `kelvin-helmholtz` | A shear layer rolling up into billows | box size |
| `rayleigh-benard` | Convection between a hot floor and a cold lid (`--ra`, `--pr`) | layer height |
| `custom` | Any shape from an image (`--mask shape.png`; dark pixels are solid) | obstacle height |

Measured with the default settings:

| Scenario | Result |
| --- | --- |
| `racecar` | Stable over 32k steps, C_d ≈ 1.16 per car length |
| `airfoil` (2412, 8°) | C_l ≈ 0.98, C_d ≈ 0.19 |
| `cylinder` (Re 150) | St ≈ 0.19, C_d ≈ 1.49 |
| `rayleigh-benard` (Ra 10⁵) | Nu ≈ 4.3, against a reference of about 3.9–4.3 |

C_d and C_l are the drag and lift coefficients: force divided by ½ρU²L. St, the Strouhal number,
is how often vortices are shed, as f·L/U. Nu, the Nusselt number, says how much faster heat
moves with convection than by conduction alone.

![Von Kármán vortex street behind the cylinder](docs/cylinder.png)

## `nsim run` flags

| Flag | Meaning |
| --- | --- |
| `--re` | Reynolds number on the scenario's reference length |
| `--detail` | Resolution multiplier on the scenario's default grid, such as `1.5` |
| `--nx`, `--ny` | Grid size in cells, set directly |
| `--u` | Inflow speed in lattice units (keep at or below 0.1) |
| `--les` | Smagorinsky constant; `0` turns the turbulence model off |
| `--steps`, `--every`, `--warmup` | Run length, steps between frames, and steps before the first frame |
| `--mode` | View: `art`, `dye`, `vorticity`, `speed`, `pressure`, `temperature` |
| `--scale` | Integer pixels per cell (the art view defaults to about 1080 px wide) |
| `--no-equations` | Leave the equations out of the art view |
| `--gif`, `--video`, `--frames` | Animated GIF, MP4 (needs ffmpeg; falls back to GIF), or every frame as PNG |
| `--audio` | `wake.wav`, a sonification of lift and drag, muxed into the MP4 when possible |
| `--fps` | Frame rate of the GIF, video and audio |
| `--size`, `--shape`, `--seed` | Body size as a fraction of the domain; body shape for `cylinder` (`circle`, `square`, `diamond`, `ellipse`, `plate`, `wedge`); layout for `city` |
| `--mask`, `--naca`, `--aoa`, `--ra`, `--pr` | Settings for particular scenarios |
| `--live` | Open the scenario, with these settings, in the studio instead of writing files |
| `-o`, `--threads` | Output directory (default `out/<scenario>`), worker threads |

## What it solves, exactly

The incompressible Navier–Stokes equations, plus a dye or temperature field carried by the flow:

```text
∂u/∂t + (u·∇)u = −∇p/ρ + ν∇²u + F        ∇·u = 0
∂c/∂t + u·∇c   = κ∇²c
```

| Part | Method |
| --- | --- |
| Flow | D2Q9 lattice Boltzmann, one fused pull-stream and collide pass, f32, on the CPU (rayon) or the GPU (wgpu) |
| Collision | Regularized BGK (Latt & Chopard 2006). It filters the non-hydrodynamic modes that make plain BGK noisy at τ near ½. Under a body force the reconstruction keeps the force's non-equilibrium flux, so forced flows are exact at any τ. |
| Turbulence | Smagorinsky LES. The local relaxation time comes from the non-equilibrium stress, so no finite differences are needed. |
| Body force | Guo forcing (gravity, pressure gradient, Boussinesq buoyancy) |
| Walls | Halfway bounce-back on any cell mask, including moving lids. Curved bodies can use interpolated bounce-back (Bouzidi et al. 2001), which places the wall at its true position instead of the cell staircase (CPU solver). |
| Inflow | Equilibrium velocity inlet, uniform or with a prescribed profile, ramped smoothly from rest |
| Outflow | Pressure outlet at ρ = 1, plus a viscous sponge layer near open edges to absorb sound waves |
| Scalar | Semi-Lagrangian MacCormack advection with the Selle et al. limiter, explicit diffusion |
| Diagnostics | Momentum-exchange drag and lift, Strouhal number from a windowed spectrum, Nusselt number, kinetic energy |

The viscosity is ν = (τ − ½)/3 in lattice units, where τ is the collision's relaxation time.

## Choosing lattice parameters

Each run reports its Mach number and τ, so you can check them before trusting the output.

- **Velocity.** Keep `u` at or below 0.05–0.1, which is a Mach number of about 0.09–0.17.
  Compressibility error grows as Ma². The engineering scenarios default to 0.05.
- **Relaxation time.** τ = ½ + 3ν. Values of τ close to ½ mean high Re on a small grid. The
  regularized collision and LES keep such runs stable, but structures smaller than a few cells
  are not physical.
- **Resolution.** Re_cell = U·Δx/ν, roughly Re/L in cells. Above about 10–20, the LES does the
  work and the result is a large-eddy simulation, not a DNS.
- **Run time.** One flow-through takes `nx / u` steps. Wakes need 2–4 flow-throughs to settle,
  and convection and cavities need far longer, which is why their defaults run 160k–200k steps.
- **Instability.** A NaN or negative density ends the run with a hint. The usual fixes are a
  lower `--re`, a larger `--les` (such as 0.18), a lower `--u` or a finer grid.

## Validation

`nsim validate` runs the fast checks in a few seconds, and `cargo test --release` runs them too.
`nsim validate --full` adds the slow ones and takes about five minutes.

| Case | Metric | Result | Limit |
| --- | --- | --- | --- |
| Poiseuille channel, 32 cells | relative L2 error | 2.9e-4 | 1e-2 |
| Forced channel at τ = 0.55, 20 cells | relative L2 error | 3.6e-3 | 1e-2 |
| Taylor–Green vortex, 64² | \|E/E_exact − 1\| | 1.3e-3 | 1e-2 |
| Lid-driven cavity Re 100, 64² | max \|u/U − Ghia\| | 5.9e-3 | 2e-2 |
| Lid-driven cavity Re 1000, 160² | max \|u/U − Ghia\| | 9.6e-3 | 4e-2 |
| Cylinder wake Re 100, D = 20 | \|St − 0.175\| | 1.8e-3 (St 0.177) | 2e-2 |
| Schäfer–Turek 2D-1 (Re 20), D = 20 | drag, pressure drop vs reference | 0.88%, 0.83% | 1.5% |
| Schäfer–Turek 2D-2 (Re 100), D = 20 | peak drag, peak lift, Strouhal | 2.7%, 1.5%, 0.0006 | 4%, 3%, 0.005 |

The last four rows are in `--full` only. The cylinder-wake reference sits slightly above the
unconfined value of 0.165, because the channel blocks 12.5% of the flow. The Schäfer–Turek
benchmark is the standard test for this kind of solver; see
[docs/verification.md](docs/verification.md) for its setup and for the full results.

### Grid convergence: `nsim study`

A solver can match a benchmark at one resolution by luck. A convergence study shows that the
error falls at the rate the method promises as the grid is refined. `nsim study` runs one and
writes CSV tables and a Markdown report:

```bash
nsim study taylor-green -o out/study-tg
nsim study cylinder --d 10,20,40 --walls both -o out/study-cyl
nsim study cylinder-2d2 --d 20,40 --walls bouzidi
```

The results, in brief:

- **Taylor–Green** (exact solution): second order, observed orders 2.01, 2.00, 2.01, 2.00 in
  64-bit floats. The default 32-bit build stops improving near an error of 3·10⁻⁴, the round-off
  floor; build with `--no-default-features --features f64` to go below it.
- **Schäfer–Turek 2D-1** with curved (Bouzidi) walls: drag and pressure drop converge at order
  2.2. The grid-converged drag is 5.574 against the reference 5.5795 (−0.10%), and the finest
  grid, D = 40, is within 0.10%.
- **Open items:** the small steady lift converges to a value 8% above the reference, and the
  peak lift at Re 100 is not yet monotone in the grid. Both are described in verification.md.

## As a library

```rust
use navier::scenarios::{self, Params};

let mut sim = scenarios::build("airfoil", &Params { re: Some(5000.0), aoa: Some(12.0), ..Default::default() })?;
for _ in 0..20_000 {
    sim.step();
}
for line in sim.summary() {
    println!("{line}");
}
// sim.lbm.ux / uy / rho hold the fields; sim.history holds forces over time.
```

To add a scenario, write a function in `src/scenarios.rs` that builds a `Sim` (grid, walls, edges,
dye) and add it to `LIST`.

## Source layout

| File | Contents |
| --- | --- |
| `lattice.rs` | D2Q9 velocities, weights and equilibrium |
| `lbm.rs` | Solver kernel, boundaries, LES, sponge, forcing |
| `scalar.rs` | Dye and temperature transport |
| `sim.rs` | Sim wrapper: inlet ramp, coupling, force history, summary |
| `geometry.rs` | Shapes: cylinder, NACA profile, car (built from named parts), buildings, image masks |
| `scenarios.rs` | Built-in cases |
| `diagnostics.rs` | Forces, spectra, Nusselt number, energy |
| `validation.rs` | The checks run by `nsim validate` |
| `benchmark.rs` | The Schäfer–Turek cylinder benchmark: setup, surface pressure, steady and periodic runs |
| `study.rs` | Grid-convergence studies and their CSV and Markdown reports (`nsim study`) |
| `render.rs`, `art.rs` | Colour maps, views and the art view for `nsim run` |
| `bodyart.rs` | Shaded vector drawing of obstacles (metal, paint, carbon, rubber, roofs), sharp at any resolution |
| `mathtex.rs` | A small equation typesetter for the images and the studio |
| `tracers.rs` | Tracer particles |
| `output.rs` | PNG, GIF, MP4, WAV writers |
| `audio.rs` | Sonification |
| `gpu/` | wgpu solver (`flow.rs`, WGSL kernels) and renderer (`paint.rs`, `scene.wgsl`), checked step for step against the CPU solver in `tests/gpu.rs` |
| `studio/` | The studio: `engine.rs` (GPU stepping, pacing, capture), `worker.rs` (analysis thread), `terms.rs` (each term of the equations), `guide.rs` (the guide), `eqs.rs` (typeset equations), `mod.rs` (UI) |

## Known limits

- **2D only.** Real wakes at Re 10⁴ are three-dimensional. In 2D, energy moves to large scales
  (the inverse cascade), so small vortices merge into strong, long-lived cores. Peak speeds of
  3–8 U in those cores come from that and from under-resolution, not from the physics. The
  summary prints a note when the peak is above 3 U. Mean forces and the large-scale wake are
  reliable; the extreme peaks are not.
- **Curved walls on the CPU only.** The GPU solver, and so the studio, uses staircase walls and
  uniform inlets. The benchmark numbers below come from the CPU solver.
- **Low Mach number and incompressible.** No shocks and no compressible aerodynamics.
- **One uniform grid.** No local refinement, so thin boundary layers at high Re are
  under-resolved. Drag at high Re is indicative, not a certification number.
- **Large GIFs.** A full race car run writes a GIF of about 70 MB. With ffmpeg installed
  (`brew install ffmpeg`), `--video --audio` writes `video.mp4` (about 2.3 MB, H.264) and
  `video_with_sound.mp4` (about 2.7 MB, with the wake sound as AAC).

## Roadmap

- 3D D3Q19 with the same regularized LES collision, and slice and isosurface rendering
- Grid refinement near bodies
- A two-relaxation-time (TRT) collision, which makes the wall position independent of τ
- Bouzidi walls and profile inlets in the GPU solver
- Moving and rotating bodies (wheels, rotors, flapping wings)
- A multiphase model (Shan–Chen) for droplets and free surfaces
- Lagrangian particles for sprays and tracer studies
