# Contributing to navier-stokes

Thank you for helping. This is a numerical solver, so a change is only done when it is shown to
be correct, not just when it compiles. This page says what that means here.

## Set up

You need Rust stable (tested with 1.94.0). Build and run the fast checks:

```bash
cargo build --release
cargo test --release
```

On Linux, the studio also needs the window and GPU libraries listed in the README. Without a GPU,
work in the headless build, which leaves out the studio and the GPU solver:

```bash
cargo test --release --no-default-features
```

## What every change needs

- **Tests pass.** `cargo test --release` must pass. CI runs it on macOS (full build) and Linux
  (headless).
- **Physics changes pass the full validation.** A change to `src/lbm.rs`, `src/lattice.rs`, the
  boundaries or `src/diagnostics.rs` must also pass:

  ```bash
  ./target/release/nsim validate --full
  ```

  It takes about five minutes. Put its table in the pull request.
- **No loosened tolerances.** If a check fails, find the cause. Do not raise the limit.
- **Kernel changes are measured.** For a change to the solver kernel, report MLUPS before and
  after on the same machine, with the machine named. `nsim run` prints MLUPS while it runs, and
  the `machine` and `cost` lines of `run.txt` give the rest.
- **GPU changes match the CPU.** The GPU solver is compared step for step with the CPU solver in
  `tests/gpu.rs`. A new GPU feature needs its CPU counterpart and a case in that test.
- **Docs stay true.** If a change moves a number in the README or in `docs/verification.md`,
  update it from a fresh run.

## Rules for the physics

- Lattice velocities stay at or below 0.1. Check the `max |u|` line of the run summary: peaks
  near sharp edges can be several times the inflow speed.
- New flow scenarios start from rest and use the inlet ramp and sponge (`Sim::with_inlets`).
- Two boundaries were tried and rejected. A velocity bounce-back (Ladd) inlet traps an organ-pipe
  acoustic mode together with the pressure outlet. A zero-gradient outflow gives a cylinder
  Strouhal number that is too low. Talk to us in an issue before you try them again.

## Adding a scenario

Write a function in `src/scenarios.rs` that builds a `Sim` (grid, walls, edges, dye) and add it to
`LIST`. Give it defaults that keep the peak lattice speed under 0.1, state what `--re` is measured
on, and say in the README whether its forces have been checked against a reference.

## Pull requests

- Keep each pull request to one change, with a short description of what changed and why.
- Include the evidence: test output, the `validate --full` table, or MLUPS before and after,
  whichever applies.
- Generated output belongs in `out/`, which git ignores. Do not commit run output, except images
  that the docs use.

## License

By contributing, you agree that your contributions are licensed under MIT OR Apache-2.0, the
same terms as the project.
