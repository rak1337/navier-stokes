# navier-stokes

A 2D incompressible flow solver in Rust, checked against exact solutions and published benchmarks, with a GPU studio
that shows the Navier–Stokes equations at work while the flow runs.

**Live:** [navier-stokes.rakshak.dev](https://navier-stokes.rakshak.dev), with renders, the race-car film and the
verification results

![nsim run racecar: streamlines and vortices behind a top-down open-wheel car at Re 1500](docs/racecar.png)

## Quick start

You need [Rust](https://rustup.rs) stable (tested with 1.94.0). From the repository folder:

```bash
cargo build --release
```

Check that the solver works on your machine. This takes a few seconds and prints a pass or fail
for each case:

```bash
./target/release/nsim validate
```

Open the studio. It starts with the race car:

```bash
./target/release/nsim studio
```

Render a scenario to files. This takes about a minute on an M4 Mac mini and writes
`out/cylinder/final.png`, `history.csv` and `run.txt`:

```bash
./target/release/nsim run cylinder
```

`nsim list` shows every scenario, and `nsim run --help` shows every flag.

### Prerequisites

| Need | For | Notes |
| --- | --- | --- |
| Rust stable | everything | Tested with rustc 1.94.0 on macOS. |
| A GPU with Metal, Vulkan, DX12 or OpenGL | `nsim studio` | Through wgpu. Not needed for a headless build. |
| ffmpeg | `--video`, sound muxed into MP4 | Optional. Without it, `--video` falls back to a GIF. `brew install ffmpeg` on macOS. |

<details>
<summary>Linux: window and GPU libraries for the studio</summary>

On Debian or Ubuntu:

```bash
sudo apt install libxkbcommon-dev libwayland-dev libx11-dev libxcursor-dev libxrandr-dev libxi-dev libvulkan1 mesa-vulkan-drivers
```

The studio runs under both Wayland and X11.
</details>

## Features

`navier-stokes` solves the incompressible Navier–Stokes equations with the lattice Boltzmann
method (D2Q9, regularized collision, Smagorinsky LES). One binary, `nsim`, does four things:

| Command | What it does |
| --- | --- |
| `nsim studio` | Interactive app. The flow runs on the GPU; you can steer it, draw walls into it and measure each term of the equations live. |
| `nsim run` | Batch run on the CPU. Writes PNG, GIF or MP4, a WAV sonification of the wake, a CSV of forces, and a `run.txt` with the machine and the cost of the run. |
| `nsim validate` | Checks the solver against exact and benchmark answers. |
| `nsim study` | Grid-convergence studies with the observed order of accuracy. |

The method is derived in [docs/theory.md](docs/theory.md), the evidence that the code is right is
in [docs/verification.md](docs/verification.md), and [docs/reading.md](docs/reading.md) is a
reading path through the literature.

## Usage

### The studio (GPU)

```bash
./target/release/nsim studio cylinder
```

- **Centre:** the flow, shown with dye or tracer particles. The live equation sits over it;
  click a term to paint where that term is large.
- **Left:** pick a scenario and change it. Re, the turbulence model and the speed act at once.
  Resolution and model settings such as body size or angle of attack take effect on **Apply**.
- **Right:** **Guide**, an eleven-chapter course on the equations and the method, with numbers
  taken from the running flow, and **Live math**, which measures every term of the equations.
- **Bottom:** drag and lift, energy and spectra over time.

Things to try: open `cylinder` and drag Re from 40 to 300 to watch a vortex street form; draw an
obstacle with the **Wall** tool; click **Probe** and then a cell to see its nine populations; in
`airfoil`, raise the angle of attack past about 15° and watch the wing stall. 📷 saves a PNG and
**Rec** an MP4, both to `out/studio/`.

<details>
<summary>Keys</summary>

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
| ⌘+ and ⌘− | Larger or smaller text |
</details>

### Batch runs (CPU)

```bash
./target/release/nsim run airfoil --naca 2412 --aoa 8 --video --audio
```

Output goes to `out/<scenario>/` unless you pass `-o`. Every run also writes `run.txt`: the
settings, the results, the machine it ran on and what it cost. For example, the 410-cell race car
grid check:

```text
forces     C_d = 2.436, C_l = 0.048 (mean over 2nd half, per L = 410)
machine    Apple M4, Mac mini (Mac16,10), 10 cores (4 performance + 6 efficiency), 16 GB RAM, macOS 27.2.1
cost       wall 40m 07s, 10 threads, CPU 6h 10m (9.2 cores busy on average), peak memory 216 MB, 104 MLUPS over the whole run
```

<details>
<summary>All <code>nsim run</code> flags</summary>

| Flag | Meaning |
| --- | --- |
| `--re` | Reynolds number on the scenario's reference length |
| `--detail` | Resolution multiplier on the scenario's default grid, such as `1.5` |
| `--nx`, `--ny` | Grid size in cells, set directly |
| `--u` | Inflow speed in lattice units (keep at or below 0.1) |
| `--les` | Smagorinsky constant; `0` turns the turbulence model off |
| `--collision` | Collision operator: `bgk`, `rbgk` (regularized), `trt` or `trt:<Λ>`; the default is the scenario's own. The studio runs all three on the GPU |
| `--walls` | Wall rule for the scenario's bodies: `staircase` (default), `bouzidi`, `cli` or `cli-damped`; the studio runs all four on the GPU |
| `--steps`, `--every`, `--warmup` | Run length, steps between frames, and steps before the first frame |
| `--mode` | View: `art`, `dye`, `vorticity`, `speed`, `pressure`, `temperature` |
| `--scale` | Integer pixels per cell (the art view defaults to about 1080 px wide) |
| `--no-equations` | Leave the equations out of the art view |
| `--gif`, `--video`, `--frames` | Animated GIF, MP4 (needs ffmpeg; falls back to GIF), or every frame as PNG |
| `--audio` | `wake.wav`, a sonification of lift and drag, muxed into the MP4 when possible |
| `--fps` | Frame rate of the GIF, video and audio |
| `--size`, `--shape`, `--seed` | Body size; body shape for `cylinder` (`circle`, `square`, `diamond`, `ellipse`, `plate`, `wedge`); layout for `city` |
| `--mask`, `--naca`, `--aoa`, `--ra`, `--pr` | Settings for particular scenarios |
| `--live` | Open the scenario, with these settings, in the studio instead of writing files |
| `-o`, `--threads` | Output directory (default `out/<scenario>`), worker threads |
</details>

### Headless (servers, CI)

```bash
cargo build --release --no-default-features
```

This leaves out the studio and the GPU code. `nsim run`, `nsim validate` and `nsim study` still
work. For 64-bit floats in the CPU solver, add `--features f64`.

### As a library

The crate is `navier-stokes`; in code it is `navier_stokes`.

```rust
use navier_stokes::scenarios::{self, Params};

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

### Scenarios

| Scenario | What it shows | `--re` is measured on |
| --- | --- | --- |
| `racecar` | A top-down open-wheel car at Re 1500, with the wake turned into sound | car length |
| `ground-effect` | A race car from the side on a rolling or fixed road (`--road`, `--ride`): downforce from an inverted-wing underbody | car length |
| `cylinder` | The von Kármán vortex street, Strouhal number and drag. Other bodies via `--shape`. | diameter |
| `airfoil` | Any NACA 4-digit section (`--naca 2412 --aoa 8`): lift, drag, stall | chord |
| `city` | Wind through a block of buildings | building size |
| `cavity` | Lid-driven cavity, compared with Ghia et al. at Re 100 and 1000 | box size |
| `poiseuille` | Channel flow with an exact parabolic profile | channel height |
| `taylor-green` | A decaying vortex array with exact energy decay | box size |
| `kelvin-helmholtz` | A shear layer rolling up into billows | box size |
| `rayleigh-benard` | Convection between a hot floor and a cold lid (`--ra`, `--pr`) | layer height |
| `custom` | Any shape from an image (`--mask shape.png`; dark pixels are solid) | obstacle height |

Results with the default settings:

| Scenario | Result |
| --- | --- |
| `cylinder` (Re 150) | St ≈ 0.19, C_d ≈ 1.49 |
| `racecar` (Re 1500, U 0.02, L = 205 cells, 10% blockage) | C_d = 0.958 ± 0.058 per car length, mean over 10–30 L/U of a 30 L/U run; the same on a coarser grid. The lift flaps between about ±2.5 with a period of 6–8 L/U and averages to zero, so the default 9 L/U run (C_d 0.904, C_l 0.720 over its second half) cannot settle it. Peak speed 0.039 in lattice units (1.96 U, Mach 0.068). See the blockage study below. |
| `ground-effect` (Re 3000, U 0.03, L = 300 cells, ride 0.05 L, rolling road) | Downforce C_L = 1.108, C_d = 0.438 per car length (L/D 2.53), mean over the second half of a 9 L/U run. Peak speed 0.057 in lattice units (1.90 U, Mach 0.099). See the rolling-versus-fixed study below. |
| `airfoil` (2412, 8°, Re 6000) | C_l ≈ 0.55, C_d ≈ 0.15, mean over the second half. The lift has not settled in the default 16 chord flow-throughs, so these are indicative only. |
| `rayleigh-benard` (Ra 10⁵, Pr 0.71, aspect 4) | Unsteady. Nu over the second half is 5.12 (standard deviation 0.44) at 128 rows and 5.05 (0.71) at 64 rows. No published value for this configuration was found. Against Clever & Busse's steady rolls the solver converges in the grid to 0.44% (Ra 10⁴) and 2.2% (5·10⁴) below the reference (docs/verification.md §10). |

C_d and C_l are drag and lift divided by ½ρU²L. St = f·L/U is the shedding frequency. Nu is how
much faster heat moves with convection than by conduction alone.

#### Race car: blockage and grid study

A car in a channel feels the walls. `--size` sets the car length as a fraction of the channel
width, and the blockage (car width over channel width) is 0.49 times that. The car length was
held at 205 cells while the channel widened. Means over the second half of the default 9 L/U
run, which carries about ±0.1 in drag from the slow wake flapping:

| Blockage | Grid | C_d | Peak speed |
| --- | --- | --- | --- |
| 39% | 256 × 1331 | 1.354 | 2.56 U |
| 20% | 512 × 1331 | 1.154 | 2.51 U |
| 10% (default) | 1024 × 1331 | 0.904 | 1.82 U |
| 5% | 2048 × 1331 | 0.830 | 1.96 U |

Drag falls as the walls move away and changes little below 10% blockage. On grids of 137, 205
and 307 cells per car length, with the LES filter held at the same physical width, the drag
history agrees through the start-up, and 30 L/U runs on the first two give 0.948 ± 0.071 and
0.958 ± 0.058 (docs/verification.md §11). All runs: Re 1500, U 0.02, τ 0.508, LES C_s 0.17, on
an Apple M4 Mac mini.

Before 0.6.1 the race car's inlet let its density float, which made the channel a quarter-wave
resonator: the drag swung between −9 and +11 and the figures quoted here were window-dependent.
The inlet is now pinned like every other scenario's.

#### Ground effect: rolling versus fixed road

`ground-effect` puts the car on a road that rolls with the air, as on a real road or a wind
tunnel's rolling belt, or on a road fixed to the car, as in a tunnel without one. Downforce
C_L = −C_l per car length, mean over the second half of a 9 L/U run:

| Ride height / L | Rolling C_L | Rolling C_d | Fixed C_L | Fixed C_d | Rolling gain |
| --- | --- | --- | --- | --- | --- |
| 0.02 | 0.966 | 0.501 | 0.635 | 0.315 | +52% |
| 0.05 (default) | 1.108 | 0.438 | 0.993 | 0.362 | +12% |
| 0.08 | 1.425 | 0.487 | 1.113 | 0.385 | +28% |
| 0.12 | 1.671 | 0.510 | 1.214 | 0.375 | +38% |

A fixed road under-predicts downforce at every ride height, and by a third at the lowest. Unlike
a real car, downforce here rises as the car goes up: at Re 3000 the boundary layers on the body
and road are thick enough to choke the gap over this whole range, so the expected peak at a low
ride is not reached. Treat the numbers as a demonstration (see Known limits). All runs: L = 300
cells, 1500 × 375 grid, Re 3000, U 0.03, BGK, τ 0.509, LES C_s 0.17, 7–9.5 minutes each on an
Apple M4 Mac mini.

![Von Kármán vortex street behind the cylinder](docs/cylinder.png)

## How it works

<details>
<summary>The Navier–Stokes equations in plain terms</summary>

```text
∂u/∂t + (u·∇)u = −(1/ρ)∇p + ν∇²u + g        ∇·u = 0
```

The first equation is Newton's second law for a small parcel of fluid:

| Term | Meaning |
| --- | --- |
| ∂u/∂t | How fast the velocity at a fixed point changes |
| (u·∇)u | The fluid carries its own motion along. This nonlinear term makes eddies and turbulence. |
| −(1/ρ)∇p | Fluid is pushed from high pressure towards low pressure |
| ν∇²u | Viscosity smooths out differences in speed |
| g | Outside forces such as gravity |
| ∇·u = 0 | What flows into a small box flows out again |

The Reynolds number Re = U·L/ν compares momentum with viscosity. Two flows with the same shape and
Re look the same, which is why each scenario is labelled by Re. A cylinder starts shedding
vortices near Re 47; cars and buildings sit at 10⁵ and above.

Lattice Boltzmann does not discretize these equations directly. Each cell holds nine populations,
the amounts of fluid moving in nine directions. Each step streams every population to its
neighbour and relaxes it towards equilibrium; the relaxation rate sets the viscosity. Summed over
the nine directions, the populations obey Navier–Stokes at low Mach number. Every cell does the
same small job, which suits GPUs. The studio's Guide tab walks through this on the running flow,
and [docs/theory.md](docs/theory.md) has the derivation.
</details>

| Part | Method |
| --- | --- |
| Flow | D2Q9 lattice Boltzmann, one fused pull-stream and collide pass, on the CPU (rayon) or the GPU (wgpu). 32-bit by default; 64-bit CPU build with `--features f64`. |
| Collision | Regularized BGK (Latt & Chopard 2006), with the forcing term's non-equilibrium flux kept |
| Turbulence | Smagorinsky LES, with the local relaxation time from the non-equilibrium stress |
| Body force | Guo forcing (gravity, pressure gradient, Boussinesq buoyancy) |
| Walls | Halfway bounce-back on any cell mask, including moving lids. Interpolated bounce-back (Bouzidi et al. 2001) for curved bodies on the CPU. |
| Inflow | Equilibrium velocity inlet, uniform or profiled, ramped from rest; optional local inlet density |
| Outflow | Pressure outlet at ρ = 1, plus a sponge layer near open edges to absorb sound waves |
| Scalar | Semi-Lagrangian MacCormack advection with the Selle et al. limiter, explicit diffusion |
| Diagnostics | Momentum-exchange drag and lift, Strouhal number, Nusselt number, kinetic energy |

<details>
<summary>Choosing lattice parameters</summary>

Each run prints its Mach number and τ.

- **Velocity.** Keep `u` at or below 0.05–0.1 (Mach 0.09–0.17). Compressibility error grows as
  Ma². Peaks near sharp edges can be several times U, so check the `max |u|` line; the summary
  warns above 0.15.
- **Relaxation time.** τ = ½ + 3ν. τ close to ½ means high Re on a small grid. LES keeps such
  runs stable, but structures smaller than a few cells are not physical. Without LES the
  regularized collision is not more stable than BGK or TRT (docs/verification.md §9).
- **Resolution.** Re_cell ≈ Re / (L in cells). Above about 10–20 the LES does the work and the
  result is a large-eddy simulation, not a DNS.
- **Run time.** One flow-through of a body of length L takes L/U steps; wakes need several to
  settle. Convection and cavities run 160k–200k steps by default.
</details>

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

The last four rows are in `--full` only. The cylinder-wake reference sits above the unconfined
0.165 because the channel blocks 12.5% of the flow.

`nsim study` refines the grid and reports the observed order of accuracy:

```bash
./target/release/nsim study taylor-green -o out/study-tg
```

- **Taylor–Green** (exact solution): second order, observed orders 2.01, 2.00, 2.01, 2.00 in
  64-bit floats. The 32-bit build stores f_i − w_i and follows it to N = 256 (error 7.9·10⁻⁵),
  then stops improving at N = 512, its round-off floor.
- **Schäfer–Turek 2D-1** with curved (Bouzidi) walls, 64-bit: drag and pressure drop converge at
  order 2.2; the grid-converged drag is 5.573 against the reference 5.5795 (−0.11%).
- **Schäfer–Turek 2D-2** (Re 100): with TRT the peak lift settles at 0.985 (D = 80), 1.5% below
  the 1996 band but within 0.05% of the converged FEATFLOW finite-element value (0.9859). The
  band, not the solver, is off. See [docs/verification.md](docs/verification.md) §4.4 and §8.4.

### Determinism and reproducibility

- A CPU run is deterministic: the same settings give a byte-identical `history.csv`, with any
  thread count (checked on `cylinder` with 10 and 3 threads). `city` layouts take `--seed`. The race car numbers above can be reproduced with
  `nsim run racecar --size 0.8` (0.4, 0.2, 0.1) and `--size 0.8 --detail 2`.
- The GPU solver is checked step for step against the CPU solver in `tests/gpu.rs` (tolerance
  2e-5). It is not bit-identical to the CPU, and GPU results can differ slightly between drivers.
- Every `nsim run` writes its settings, results, machine and cost to `run.txt` next to the images.

## Performance

Throughput is measured in MLUPS, millions of lattice-cell updates per second. `nsim run` prints it
while running and writes the whole-run figure to `run.txt`. Measured on an Apple M4 Mac mini
(10 cores, 16 GB, macOS 27.2.1):

| Solver | Case | MLUPS |
| --- | --- | --- |
| CPU, 32-bit, 10 threads (rayon) | race car, 0.34 to 2.7 million cells | 99 to 112 |
| GPU (Metal, wgpu), studio | race car | 400 to 609 |

The CPU figure includes rendering and output. The default race car run, 1.36 million cells for
92 000 steps, took 19m 37s at 106 MLUPS. The default cylinder (230 400 cells, 24 000 steps) took 51
seconds at 109 MLUPS, the median of three runs that ranged from 44 to 60 seconds. Other programs
were using part of the CPU during these runs. Peak memory for the 1.36 million cell grid was 283 MB.
The CPU solver uses about 9 of the 10 cores; more cores and more memory bandwidth should scale it,
but no other machine has been measured yet. If you run on another machine, the `machine` and `cost` lines of `run.txt` make the numbers comparable.

## Known limits

- **2D only.** Real wakes at these Re are three-dimensional. In 2D, energy moves to large scales,
  so vortices merge into strong, long-lived cores. Peak speeds of 2–3 U come from that and from
  sharp edges.
- **Demonstration forces.** The `city` and `custom` forces have not been checked against any
  reference. The race car and ground-effect forces are converged in the grid with the LES filter
  held fixed (docs/verification.md §11), but a 2D slice of a car is not a 3D car.
- **Ground-effect forces are a demonstration.** The `ground-effect` car is a 2D cut through a
  sidepod at an effective Re of a few thousand, set mostly by the LES, so its boundary layers are
  far thicker than on a real car. Its forces have no reference to compare with; on refinement
  they agree within 6%. The wheels are drawn but not solid.
- **Regularized collision next to a moving wall.** Once τ − ½ is below about 0.6 U, the default
  regularized collision lets a checkerboard mode grow beside an edge wall sliding at U. It
  resets the fourth-order (xxyy) ghost moment every step, and that is the cause: relaxing that
  moment as BGK does removes the mode. BGK and TRT are not affected. `ground-effect` uses BGK,
  `nsim run` warns, and `--collision bgk` or `trt` avoids it. See
  [docs/verification.md](docs/verification.md) §9.
- **Curved walls are opt-in.** The scenarios build staircase bodies unless `--walls` asks for
  Bouzidi, CLI or damped CLI. Those three run on the GPU too, checked step for step against the
  CPU solver on the 2D-2 channel and on `cylinder`, `airfoil` and `racecar`. Drawing or erasing
  walls in the studio turns its curved walls back to staircase, and `custom` masks stay
  staircase. The MGULI/MGDLI rules and moving curved walls are CPU only. The benchmark
  numbers come from the CPU solver. On the default `cylinder` (D = 30, Re 150) Bouzidi walls give
  C_d = 1.408, St = 0.1937 and a mean lift of 0.007, against staircase's 1.493, 0.1923 and
  −0.052, at 111 instead of 121 MLUPS (one run each, `nsim run cylinder --walls bouzidi`).
- **Low Mach, incompressible.** No shocks and no compressible aerodynamics.
- **One uniform grid.** No local refinement, so thin boundary layers at high Re are
  under-resolved.
- **Performance measured on one machine** so far (Apple M4 Mac mini).

## Troubleshooting

<details>
<summary>The run stops with "unstable", NaN or negative density</summary>

Lower `--re`, raise `--les` (for example 0.18), lower `--u`, or refine with `--detail 1.5`.
</details>

<details>
<summary>The studio does not open on Linux</summary>

Install the libraries under Prerequisites and check that a Vulkan or GL driver is present
(`vulkaninfo` or `glxinfo`). Use the headless build if there is no GPU.
</details>

<details>
<summary><code>--video</code> writes a GIF instead</summary>

ffmpeg is not on your `PATH`. Install it, or keep the GIF. A full race car GIF is about 70 MB;
the MP4 is a few MB.
</details>

<details>
<summary>The 32-bit Taylor–Green study stops converging at N = 512</summary>

That is the 32-bit round-off floor, near an error of 10⁻⁴. Build with
`--no-default-features --features f64`.
</details>

## Development

```bash
cargo test --release           # unit and integration tests
./target/release/nsim validate --full   # the full validation suite
```

### Project layout

```mermaid
flowchart LR
    CLI["main.rs (nsim)"] --> SC[scenarios.rs]
    Studio[studio/] --> SC
    SC --> Sim[sim.rs]
    Sim --> LBM["lbm.rs + lattice.rs (CPU)"]
    Studio --> GPU["gpu/ (wgpu)"]
    Sim --> Diag[diagnostics.rs]
    CLI --> Out["render.rs, art.rs, output.rs, audio.rs"]
    CLI --> Val["validation.rs, benchmark.rs, study.rs"]
```

| Path | Contents |
| --- | --- |
| `src/lattice.rs`, `src/lbm.rs` | D2Q9 lattice; solver kernel, boundaries, LES, sponge, forcing |
| `src/sim.rs`, `src/scenarios.rs` | Sim wrapper (inlet ramp, force history, summary); built-in cases |
| `src/geometry.rs`, `src/bodyart.rs` | Shapes (cylinder, NACA, car, buildings, image masks) and their vector drawing |
| `src/scalar.rs`, `src/tracers.rs` | Dye and temperature transport; tracer particles |
| `src/diagnostics.rs` | Forces, spectra, Nusselt number, energy |
| `src/validation.rs`, `src/benchmark.rs`, `src/study.rs`, `src/errmodel.rs` | `nsim validate`, Schäfer–Turek benchmark, `nsim study`, the 2D-1 drag error model |
| `src/render.rs`, `src/art.rs`, `src/mathtex.rs` | Views, the art view and its equation typesetter |
| `src/output.rs`, `src/audio.rs`, `src/machine.rs` | PNG, GIF, MP4, WAV writers; sonification; machine and cost reporting |
| `src/gpu/` | wgpu solver (`flow.rs`, WGSL in `shaders.rs`) and renderer |
| `src/studio/` | The studio app: engine, analysis worker, term measurement, guide, UI |
| `tests/` | `validation.rs` (benchmarks), `gpu.rs` (GPU against CPU), `knobs.rs` (studio settings) |
| `docs/` | Theory, verification, reading list, images, logo |
| `.github/workflows/ci.yml` | CI: tests on macOS and Linux, fast validation |
| `paper/` | Methods paper on the damped CLI wall rule (`paper/paper.md`, LaTeX and PDF in `paper/arxiv/`) and the JOSS software paper draft (`paper/joss/`) |

## Releases and deployment

- The version is in `Cargo.toml` (and `CITATION.cff`); each release is described in [CHANGELOG.md](CHANGELOG.md),
  which follows [Semantic Versioning](https://semver.org).
- navier-stokes.rakshak.dev is a static Cloudflare Worker (`wrangler.toml`): Cloudflare Workers Builds runs
  `./scripts/build-site.sh` and `npx wrangler deploy` on every push to `main`, serving `site/` and its media.

### Roadmap

- 3D D3Q19 with the same regularized LES collision
- Grid refinement near bodies
- Moving and rotating bodies (wheels, rotors, flapping wings)
- A multiphase model (Shan–Chen) for droplets and free surfaces

### Citation

A paper is in preparation in `paper/`. Until it is published, cite the repository.
[CITATION.cff](CITATION.cff) has the same entry, and GitHub shows it under "Cite this repository":

```bibtex
@software{navier_stokes,
  title   = {navier-stokes: a verified two-dimensional lattice Boltzmann solver},
  author  = {Rakshak},
  year    = {2026},
  url     = {https://github.com/rak1337/navier-stokes},
  version = {0.7.2}
}
```

## Contributing

Run the tests before sending a change:

```bash
cargo test --release
```

- A change to `lbm.rs`, `lattice.rs`, the boundaries or `diagnostics.rs` must also pass
  `nsim validate --full`. Do not loosen a tolerance to get a pass; find the cause.
- A change to the kernel needs MLUPS measured before and after, on the same machine.
- New flow scenarios start from rest, use the inlet ramp and sponge (`Sim::with_inlets`), and keep
  lattice velocities at or below 0.1.
- Generated output goes to `out/`, which is ignored by git.

[CONTRIBUTING.md](CONTRIBUTING.md) has the full guide, including what evidence a pull request
needs. CI runs the tests on macOS and Linux and the fast validation on Linux.

## License

Licensed under either of [MIT](LICENSE-MIT) or [Apache-2.0](LICENSE-APACHE), at your option.
Unless you say otherwise, any contribution you submit is licensed the same way.

The logo is drawn by [docs/logo/make_logo.py](docs/logo/make_logo.py): streamlines computed from
a uniform flow past a cylinder plus four point vortices, under the same license.
