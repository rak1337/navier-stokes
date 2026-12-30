# Changelog

All notable changes to this project. Versions follow [Semantic Versioning](https://semver.org).

## Unreleased

### Documentation

- The validation table has the numbers of a fresh `nsim validate --full`, the same on a Mac and on Linux. Four dated from the
  first version: Poiseuille 4.0e-4 (was 2.9e-4), forced channel 2.9e-3 (3.6e-3), and the cavities 6.0e-3 (5.9e-3) and
  9.2e-3 (9.6e-3). All are far inside their limits.
- Studio guide: the note under the validation table says which error each case uses.

## 0.8.1 (2026-12-30)

### Fixed

- The inlet ramp ends at exactly the speed that was asked for, on the CPU and the GPU. It used to stop
  short by a factor of 1 - 3/ramp², which is 3 parts in a million for a ramp of 1000 steps.
  `nsim validate --full` gives the same results to the digits published. In Schäfer–Turek 2D-1 the
  pressure-drop error goes from 8.23e-3 to 8.25e-3, and the run settles after 109 388 steps instead
  of the 102 051 quoted in `docs/verification.md`.

## 0.8.0 (2026-12-30)

The CPU solver uses vector instructions, and small faults in the studies, the command line and the studio are
fixed. No published number moved.

### Changed

- The CPU solver works on eight cells at once where no wall or edge is near, so the compiler can use
  vector instructions. Every population, density, velocity and force is bit-identical to the
  cell-by-cell loop (`tests/lanes.rs`), which stays available through `Lbm::lanes = false`.
- `nsim run poiseuille` takes `--re` and `--les`, which it used to ignore. The centre speed stays
  the same and the force follows the viscosity. The default run gets longer as Re rises, because
  the profile takes longer to develop. Without `--re` nothing changes.

### Fixed

- Studio: `nsim run --live` with `--shape`, `--naca`, `--road` or `--ride` showed the default in the
  controls and went back to it on Reset.
- Studio guide: the Rayleigh card shows the number instead of the word "live". The wire and the
  pillar in the Reynolds-number example are now at the same Re. The creeping-flow row (Re < 5) no
  longer has a button that runs Re 10. The racecar's "short car" button is called "narrow channel",
  which is what it does.
- `nsim study cylinder` left every wall model except staircase and Bouzidi out of its report and CSV.
- `nsim study` gives no Richardson estimate when the differences between grids do not shrink. It
  used to print an infinite or meaningless one.
- `NSIM_MMS_COUETTE=1 nsim study mms` refuses staircase walls, which cannot rotate: the run had
  nothing to drive it, and its error was 100%.
- `nsim run rayleigh-benard` says that `--re` is not used. `--ra` and `--pr` set that flow.
- `examples/collision_stability.rs` checks the last step too. A run that blew up in its last 500 steps
  was reported as ok.
- `nsim run --fps 0` is refused. With `--audio` it used to panic.

### Removed

- The `NSIM_STAB_DUMP` debug print in the box stability study.

## 0.7.2 (2026-12-24)

Paper and documentation only: no solver changes, and no measured numbers moved.

### Added

- `paper/arxiv/`: the paper on the lagged halfway term as LaTeX and PDF, with the submission
  metadata. It has not been submitted anywhere yet.
- The paper states how AI tools were used, and cites d'Humières and Ginzburg (2009) and
  Khirevich et al. (2015) properly.

### Fixed

- The full delay β = 1 meets the reflection bound only at q = ½, not for every q > ½ (paper §7,
  `docs/verification.md` §8.5).
- The frequencies ω/π quoted for q > ½ are where |R| peaks with β 2% above the bound, and the
  last two are 0.022 and 0.006, not 0.023 and 0.007 (paper §4.1, `docs/verification.md` §8.7).
- The Jacobian's central differences have truncation error O(h²) ≈ 10⁻¹²; the step is not
  quadratic in the populations, since it divides by the density.
- Clearer wording: bulk attenuation is per cell of gap, there and back; the lift ripple is a
  peak-to-peak swing; C_l,max at D = 80 agrees with the reference to 0.05% with damped CLI and
  0.07% with Bouzidi.
- The paper no longer says damped CLI damps q = ½ most strongly.

## 0.7.1 (2026-12-21)

### Documentation

- The README follows the standard layout shared by all rakshak.dev projects: quick start, features, usage,
  how it works, validation, performance, known limits, development, releases and deployment. No solver changes and
  no numbers moved.
- The repository's website link points at navier-stokes.rakshak.dev.

## 0.7.0 (2026-12-11)

### Changed

- **Populations are stored as f_i − w_i** on the CPU and the GPU (Lehmann et al. 2022), so
  32-bit floats no longer spend their digits on the constant w_i. The step works in
  δρ = ρ − 1, and the equilibrium's linear term uses the momentum j instead of ρu, so the
  rounding of u = j/ρ near ρ = 1 no longer builds up in the momentum. In 32-bit floats the
  Taylor–Green error now follows the 64-bit one to N = 256 (7.9·10⁻⁵ against 8.5·10⁻⁵; it was
  5.7·10⁻⁴) and the floor moves to N = 512. The 2D-1 lift at D = 10–40 is within 1·10⁻⁵ of the
  64-bit values, and every run meets the 10⁻⁷ stopping test. The annulus residual floor falls
  from 5·10⁻⁶ to 1.5·10⁻⁷. GPU and CPU populations now agree to 10⁻⁹–10⁻⁸ instead of ~10⁻⁶
  (`docs/verification.md` §2, §4.2). Throughput is unchanged: CPU median 189 against 193 MLUPS
  (paired change −0.8%, inside the noise), GPU 860 against 856 MLUPS.
- **Breaking:** `Lbm::f` is now `Lbm::f_shifted` and returns f_i − w_i; `Lbm::populations` still returns f_i.
  `Lbm::state` and `Lbm::set_state` use the shifted values.

### Added

- `Lbm::init_deviation`, which takes δρ instead of ρ so that a small initial pressure keeps its
  32-bit digits; the Taylor–Green study uses it.

### Fixed

- `docs/theory.md` no longer says the solver has no TRT collision.

## 0.6.4 (2026-12-11)

### Added

- **The filtered inlet density runs on the GPU.** The kernel keeps ρ_in − 1 as an integer count
  of 2⁻³⁰ with the remainder carried forward, since WGSL has no 64-bit floats and Metal's fast
  math defeats a two-sum in f32 pairs. A state the CPU solver has built carries over. Two new
  GPU tests: the 2D-2 channel step for step, and a slow filter run 60 000 steps to a steady
  state, where a stalled filter would show. GPU throughput is unchanged (911 MLUPS on the race
  car, solver only).

### Fixed

- The docs of `Lbm::inlet_profile` and `Lbm::inlet_local_density` no longer say "CPU solver
  only"; the GPU kernel supports both.

## 0.6.3 (2026-12-11)

### Added

- **A filtered inlet density** (`Lbm::inlet_density_filter`, CPU solver). The inlet keeps
  imposing the velocity but uses a low-passed copy of the inlet cells' density, so it holds its
  density through a sound wave while following the channel's pressure drop. It has the
  floating inlet's steady state exactly and removes the 2D-2 channel's organ-pipe mode while
  keeping its flux and Strouhal number (`docs/verification.md` §11). The 2D-2 benchmark keeps its
  floating inlet by default; `NSIM_2D2_INLET=filtered:<k>` selects the filtered one at
  α = k/n_x. `examples/benchmark_inlet.rs` compares the inlets, with `MODES` and `WARMUP`.

### Changed

- The 2D-2 inlet check now runs a longer warm-up too: the floating inlet's organ-pipe mode is a
  start-up transient that decays, to about 5·10⁻³ in C_d by 40 convective times, not the
  sustained 0.02 the 10-time runs of 0.6.2 suggested.
- The methods paper is dated, and its Marson et al. (2021) reference now has the journal's
  author list and title. The JOSS draft carries the ORCID iD and affiliation.

## 0.6.2 (2026-12-11)

### Added

- **The 2D-2 benchmark inlet is checked for the race car's resonance**
  (`examples/benchmark_inlet.rs`, `docs/verification.md` §11). Its floating-density inlet
  carries a weak organ-pipe mode, about 0.02 in C_d (0.7% of C_d,max), while a pinned inlet
  would remove it but lose 1–2% of the flow and move St by 3–6%, so the benchmark keeps it.
- The paper and `CITATION.cff` carry the author's ORCID iD; the paper's affiliation is set.

### Changed

- `cargo clippy --all-targets` is clean, in the default and the `f64` build (58 warnings
  before). Two lints are allowed crate-wide with a reason: indexing several per-direction
  tables by one loop variable, and casts from `Real` that the `f64` build needs. `Lcg::next` is
  renamed `Lcg::uniform`.
- CI's Linux jobs run on `ubuntu-24.04` instead of `ubuntu-latest`, whose move to 26.04 broke
  the package install once.

## 0.6.1 (2026-12-11)

### Fixed

- **The race car's drag was ringing.** `racecar` was the only scenario whose inlet let its
  density float with the interior. That made the channel a quarter-wave resonator (period
  4·n_y/c_s), which the start-up rang at a drag amplitude of about ±5, so the quoted C_d = 1.00
  depended on where the averaging window cut the cycle. The inlet density is now pinned, as in
  every other scenario; it still delivers 0.99 of the flux at 39% blockage
  (`examples/racecar_inlet.rs`). The long-run drag is C_d = 0.958 ± 0.058, and the lift flaps
  between about ±2.5 around zero. The README's figures and blockage table are rerun.

### Added

- **Grid studies of the default car scenarios** (`docs/verification.md` §11), with the LES
  filter held at the same physical width (C_s × detail). `ground-effect` agrees within 6%
  over L = 200, 300 and 450 cells, inside two standard errors. `racecar` agrees within 1% over
  30 L/U runs at L = 137 and 205 cells.

## 0.6.0 (2026-12-10)

### Added

- **TRT on the GPU.** The GPU kernel runs the two-relaxation-time collision, with the Guo
  forcing split into even and odd parts as on the CPU, so `nsim run --live --collision trt`
  works in the studio. Four new tests in `tests/gpu.rs` check it against the CPU step for step
  (`cylinder`, `racecar` with LES, `rayleigh-benard`, and 2D-2 with damped CLI walls). The
  branch costs the GPU kernel about 2% when TRT is off.
- **Scenario force checks** (`docs/verification.md` §11). `airfoil` as NACA 0012 at Re = 1000,
  α = 0 gives C_d = 0.119 at 10% blockage, the value of Di Ilio et al. (2018) and XFOIL.
  `ground-effect` in laminar flow keeps its drag, downforce and Strouhal number within 2.1% over
  car lengths of 200, 300 and 450 cells.

### Changed

- `--collision` is now a scenario parameter, so the studio applies it too. Open items move to
  §12 of `docs/verification.md`.

## 0.5.0 (2026-12-10)

### Added

- **Curved bodies in the scenarios and the studio.** `nsim run --walls bouzidi|cli|cli-damped`
  (and `--live`, the studio) builds the scenario's bodies with interpolated walls instead of
  staircase cells, on the CPU and the GPU. The default stays `staircase`. `tests/gpu.rs` checks
  `cylinder`, `airfoil` and `racecar` with curved walls against the CPU solver step for step.

### Changed

- The held-wall temperature boundary of 0.4.0 has a fast path for rows away from the walls,
  bringing `rayleigh-benard` back to within about 3% of its 0.3.0 throughput (from about 9%).
  Results are unchanged to the last digit.
- `docs/verification.md` §10 compares the Rayleigh–Bénard values with Fei & Luo's own lattice
  Boltzmann solver, which sits 0.41% below Clever & Busse at Ra = 10⁴ (this solver: 0.44%).
  §9 records that a BGK band beside a moving wall does not remove the regularized collision's
  wall mode.
- The README lists `--collision` and `--walls`, and the roadmap drops TRT, which shipped in
  0.3.0, and curved bodies in the scenarios.

## 0.4.0 (2026-12-10)

### Added

- **Curved walls and shaped inlets on the GPU.** The GPU kernel has Bouzidi, CLI and damped CLI
  walls and the parabolic inlet profile. `tests/gpu.rs` checks each wall rule against the CPU
  solver step for step on the 2D-2 channel at D = 10 (populations within 8e-7 after 400 steps).
  The GPU kernel's speed did not change. The scenarios still build staircase bodies.
- **`nsim run --collision`** picks the collision operator for any scenario.
- **More 2D-2 output.** `nsim study cylinder-2d2` also prints C_d,min, C_l,min, the midpoints
  (max + min)/2 that FEATFLOW tabulates, and the time means over whole shedding periods.
- **Rayleigh–Bénard against Clever & Busse (1974).** `examples/rb_clever_busse.rs` runs steady
  rolls at Pr = 0.71 and wavenumber 3.117 (`docs/verification.md` §10).

### Fixed

- **The moving-wall instability of the regularized collision is explained.** Resetting the
  fourth-order (xxyy) ghost moment every step lets a checkerboard mode grow beside an edge wall
  sliding at U once τ − ½ is below about 0.6 U (growth 1.035 per step at τ = 0.5045, U = 0.05).
  Relaxing that moment as BGK does removes it. That fix was not kept: it cost about 3% of CPU
  throughput even when not selected, and BGK and TRT already avoid the mode. `nsim run` now
  warns in that range (`docs/verification.md` §9).
- **Rayleigh–Bénard converges in the grid.** The plate temperatures were held on the centres of
  the first and last rows, half a cell inside the no-slip walls, so the flow layer was one cell
  deeper than the thermal layer. That gave a first-order error in Nu (+7% on 32 rows at
  Ra = 10⁴). The temperature is now held on the walls themselves, on the CPU and the GPU. At
  Ra = 10⁴, Nu is now within 0.05% of its converged value from 32 rows. The scenario's Nu
  changes: 5.12 instead of 5.43 at the default Ra = 10⁵ on 128 rows.
  `examples/rb_clever_busse.rs` also reports the plate conduction (`docs/verification.md` §10).

### Changed

- The README no longer says the regularized collision keeps low-τ runs stable. Without LES it
  is not more stable than BGK or TRT: on `cylinder` at Re 1000 it blew up where they did not.

## 0.3.0 (2026-12-03)

### Added

- **`ground-effect` scenario.** A race car seen from the side, on a road that either rolls with
  the air (`--road rolling`, the real case and a wind tunnel's rolling belt) or is fixed to the
  car (`--road fixed`). The body is a sidepod section: an inverted NACA 4412 raked 9° nose-down,
  with a two-element rear wing. `--ride` sets the gap from the body's lowest point to the road.
  The wheels are drawn but are not solid, since they sit outboard of this cut. The studio has it
  with `road` and `ride` knobs. See the README for the rolling-versus-fixed sweep.
- Edge moving walls (`Boundary::MovingWall`) now ramp up with the inlets, on the CPU and the
  GPU, so a scenario with a moving road starts from rest.
- **A priori drag error model.** `nsim study error-model` fits the 2D-1 drag error with TRT or
  BGK and damped CLI walls to E = e₀ + (a + bΛ + cΛ²)h² + (m + nΛ)Ū². The fit uses 22 runs and
  has an RMS residual of 2.2e-4. It predicts 10 held-out runs, BGK included as
  Λ = (τ − ½)², to within 5.2e-4. `--target` picks the cheapest (D, Ū, Λ) for a drag accuracy.
  For 1e-3 it picks D = 20, Ū = 0.0532, Λ = 1, which measured −2.7e-6 in 25 s; the
  conventional D = 40 run took 650 s. At Λ = 3/16 the drag error is mostly Mach (8.8·Ū²), not
  grid. That corrects the τ reading of §4.3 (`docs/verification.md` §4.5).
- **Curved-wall verification.** `nsim study mms` runs a manufactured solution: a body-forced
  flow in an annulus whose walls cut the lattice at irregular distances. It checks the wall rule
  on its own and measures how the error changes with τ. Staircase walls converge at first order;
  Bouzidi and CLI walls converge at second order. `nsim study stability` measures the
  least-damped mode of a small closed box at rest, for any q per side. See
  `docs/verification.md` §8.
- **TRT collision** (`--collision trt`, Λ = 3/16) and two new curved-wall rules. `--walls cli`
  is Ginzburg's central linear interpolation, whose steady solution does not depend on τ at fixed
  Λ. `--walls cli-damped` takes a fraction β = min(¼, 2q, 1 − q) of the halfway term from the
  previous step, where q is the link's wall distance, and for q > ½ also at most
  8(τ − ½)/(2q − 1). It has the
  same steady solution as CLI, but it damps the staggered-momentum mode (the staggered invariant
  of Ginzburg et al. 2008, §5.4) that plain CLI amplifies once the fluid moves (+5.7e-6 per step
  at Re 5, growing as u²). Where the paper's full delay diverges (τ ≤ 0.6) or settles on a wrong
  state (τ = 2), the quarter lag converges to CLI's solution. A fixed β = ¼ is unstable at rest
  on wall links with q ≤ 0.005–0.04 at τ ≥ 1.7; capping β at 2q removes that in every rest case
  tried up to τ = 32, without changing the steady solution or the throughput. The 1 − q cap keeps
  β inside the all-frequency free-streaming bound 4·min(q, 1 − q)/(1 + 2q); the viscous cap,
  which binds only for τ < 0.5156, keeps narrow-gap sound modes damped as τ → ½. With both,
  336 channel cases at rest (widths 2–24, τ = 0.5001–0.52, q = 0.55–0.999) are damped, where
  min(¼, 2q) grew at q ≥ 0.9, τ = 0.505 (`docs/verification.md` §8.7). `NSIM_CLI_LAG`,
  `NSIM_CLI_LAG_SLOPE`, `NSIM_CLI_LAG_TOP` and `NSIM_CLI_LAG_VISC` override β, the slope and
  the two caps for studies. On the 2D-2 cylinder it matches plain CLI to 0.1% and, at
  τ = 0.5045, cuts the period-2 lift ripple from 4.3e-2 to 5.3e-3 (`NSIM_2D2_RIPPLE=1` prints it).
- **Ginzburg's MGULI and MGDLI walls, for comparison** (`--walls mguli|mgdli|mgli`; `mgli` splits
  at q = ½). They share CLI's steady state; each is unstable at rest on the other side of
  q = ½, and the split leaves q = ½ neutral (`docs/verification.md` §8.6). `NSIM_CLI_NB_LAG`
  applies the LI+ neighbour-term lag to CLI.
- **Moving walls.** `Lbm::set_wall_velocity` sets a wall velocity on every cut link, with each
  rule's own coefficient. `NSIM_MMS_COUETTE=1` runs circular Couette flow in the annulus, and
  `NSIM_2D2_ROTATE=α` turns the 2D-2 cylinder at αŪ. `NSIM_2D2_BODY=naca:0012:20` replaces the
  cylinder by a NACA four-digit aerofoil at an angle of attack (`docs/verification.md` §8.8).
  The test `rotating_wall_couette_flow` checks damped CLI, Bouzidi and MGLI on the Couette flow.
- `nsim study stability` reports the mean growth rate over the second half of the probe, not the
  last window, and rescales the lagged wall history with the populations. The last-window rate
  had reported a slow transient as a growing plain-CLI mode at rest.

### Changed

- **Faster CPU kernel.** Cells away from the grid edges skip the edge tests when they read their
  neighbours. The `cylinder` scenario goes from 99 to 116 MLUPS and the race car from 95 to 110
  (Apple M4, 10 threads, old and new run alternately), with identical `history.csv` files.
  `examples/kernel_bench.rs` times the solver without rendering or output.
- The JOSS software paper moved to `paper/joss/`; `paper/paper.md` is now the methods paper on
  damped CLI.
- **2D-2 peak lift is no longer an open item.** `docs/verification.md` now quotes the converged
  finite-element series on the benchmark's FEATFLOW page (C_l,max = 0.9859–0.9860 on levels 5–6).
  The D = 80 TRT runs (0.9853–0.9855) agree with it to 0.05%; the 1.5% shortfall was against the
  1996 band of 0.99–1.01, not against a converged value.
- **New colour scheme: Obsidian & Gold.** The art view, the field views (vorticity, speed,
  temperature), the GPU studio renderer and particles, the studio UI, the race car livery and the
  logo now share one palette. It has an obsidian ground (`#0b0a09`), slow flow in pewter steel
  (`#7d8799`), the free stream in ivory (`#efe6d2`) and fast flow in gold (`#d9a441`), with slate
  and bronze for the two senses of vorticity. Captions and the guide now say gold and steel
  instead of coral and teal.

### Known issues

- The regularized collision is unstable next to an edge wall moving at U when τ is close to ½.
  In a periodic channel at ν = 0.0015–0.003 (τ ≈ 0.505) with 1% noise, the error grows to about
  2 U within 500 steps, and with an inlet it leaves a band of reverse flow over the wall. BGK and
  TRT stay at the noise level, and the regularized collision is stable from ν = 0.006. Using the
  local density in the moving-wall term does not help. `ground-effect` uses BGK for this reason;
  the cause is not yet found.

## 0.2.0 (2026-11-15)

### Changed

- **Renamed** the crate to `navier-stokes` (library `navier_stokes`). Code that used the old
  crate name needs its `use` lines updated. The binary is still `nsim`.
- **Race car scenario widened.** `--size` now sets the car length as a fraction of the channel
  width, and the default is 10% blockage (was 39%). The defaults are now U 0.02 and Re 1500 (were
  0.05 and 3800, which drove the wing tips to Mach 0.5–0.7 and made the run unstable). A blockage
  study puts C_d at about 1.0 per car length, with a peak speed of 0.050 in lattice units
  (Mach 0.087). The run length is now measured in car-length flow-throughs.

### Added

- `nsim run` writes `run.txt`: settings, results, the machine (processor, model, cores, memory,
  OS), and the cost of the run (wall time, CPU time, average busy cores, peak memory, whole-run
  MLUPS). The machine and cost lines are also printed.
- The GPU solver supports the local inlet density used by the race car, so the studio matches
  the CPU solver for that scenario.
- A logo (`docs/logo/`), used in the README and as the studio window icon.
- `LICENSE-MIT`, `LICENSE-APACHE`, `CONTRIBUTING.md`, `CITATION.cff` and this changelog.
- GitHub Actions CI: headless tests and validation on Linux, a studio build check on Linux, and
  the full test suite on macOS.
- A JOSS paper draft in `paper/`.

### Documentation

- The README is rewritten: quick start, every way to run it, measured performance with the
  hardware named, the race car blockage study, reproducibility, troubleshooting and citation.
- `docs/verification.md` names the measuring machine and lists the race car forces as an open
  item.

## 0.1.0 (2026-11-14)

First version: D2Q9 regularized lattice Boltzmann solver with Smagorinsky LES, Bouzidi curved
walls, scalar transport, ten scenarios, the GPU studio, `nsim validate` against exact solutions
and the Schäfer–Turek benchmark, and `nsim study` grid-convergence studies.
