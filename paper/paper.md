---
title: 'navier-stokes: a verified two-dimensional lattice Boltzmann solver for teaching and studying incompressible flow'
tags:
  - Rust
  - computational fluid dynamics
  - lattice Boltzmann method
  - Navier–Stokes equations
  - verification
  - large-eddy simulation
authors:
  - name: AUTHOR NAME            # TODO(author): full name as it should appear
    orcid: 0000-0000-0000-0000   # TODO(author): ORCID iD, or remove this line
    affiliation: 1
affiliations:
  - name: AFFILIATION            # TODO(author): institution, city, country (or "Independent researcher")
    index: 1
date: 14 November 2026           # TODO(author): set to the submission date
bibliography: paper.bib
---

# Summary

Fluids such as air and water obey the Navier–Stokes equations, which balance the inertia of a
moving fluid against pressure, viscosity and external forces. `navier-stokes` is a Rust library and
command-line program (`nsim`) that solves these equations in two dimensions for incompressible
flow with the lattice Boltzmann method (LBM) [@Kruger2017]. It simulates flow past bodies such as
cylinders and aerofoils, flows in cavities and channels, and buoyant convection.
It also carries a passive dye or temperature field. Results are written as images, video and
CSV force histories. An interactive application steps the flow on the GPU and shows each term of
the equations on the running field.

The package is built around checking its own answers. `nsim validate` compares the solver with
exact solutions and published benchmarks. `nsim study` refines the grid in steps, reports the
observed order of accuracy, a Richardson-extrapolated value and a grid convergence index (GCI)
[@Roache1994], and writes the tables as CSV and Markdown. The repository documents the
derivation of the method step by step (`docs/theory.md`), the evidence that the implementation
is correct, including the results that are not yet satisfactory (`docs/verification.md`), and a
reading path through the primary literature (`docs/reading.md`).

# Statement of need

Students and researchers who learn the lattice Boltzmann method usually meet it in one of two
forms. One is a short teaching script that runs a single case and gives no evidence of its own
accuracy. The other is a large production framework whose verification is spread across papers
and test suites. `navier-stokes` sits between the two. The solver core (lattice, kernel, boundaries and diagnostics) is about
1,000 lines of Rust, and every modelling choice in it can be traced to a derivation in the documentation
and to a check that can be run.

The intended users are:

1. Students and teachers of computational fluid dynamics who want to see how a discrete kinetic
   model recovers the Navier–Stokes equations, and how a convergence study is done and read.
2. Researchers who need a small, documented 2D reference implementation for testing a boundary
   condition, a collision model or a forcing scheme against a known benchmark before porting the
   idea to a larger code.

For the second group the convergence tooling matters most. A solver can match a benchmark on one
grid by chance. `nsim study` shows whether the error falls at the predicted rate, and where it
stops falling. For example, it showed that 32-bit storage of the populations limits the
Taylor–Green error near $3\times10^{-4}$. That is the round-off floor described by
@Lehmann2022, and the 64-bit build removes it.

# State of the field

Several mature open-source LBM codes exist. Palabos [@Latt2021] and OpenLB [@Krause2021] are
general C++ frameworks for large parallel simulations. waLBerla [@Bauer2021walberla] is a
block-structured multiphysics framework for supercomputers. lbmpy [@Bauer2021lbmpy] generates
optimised kernels from a symbolic description of the method. XLB [@Ataei2024] is a
differentiable, accelerator-oriented library in Python built on JAX. These packages target
three-dimensional, large-scale or differentiable simulation, and they are the right tools for
that work.

`navier-stokes` was built rather than contributed to one of them because its aim is different: a
complete, inspectable 2D path from the kinetic equation to verified benchmark numbers, in one
language, with the verification itself as a first-class command. Adding a teaching-oriented
study tool and a derivation-level document set to a large framework would not make that path
shorter for a reader. `navier-stokes` is therefore a complement to those packages, not a substitute
for them, and its documentation says where it stops: it is two-dimensional, uses one uniform
grid, and is limited to low Mach numbers.

# Software design

The solver uses the D2Q9 lattice [@Qian1992] with a regularized BGK collision
[@Bhatnagar1954; @Latt2006]. The regularization removes the non-hydrodynamic part of the
non-equilibrium populations, which makes runs with relaxation times close to ½ more robust. Body
forces use the scheme of @Guo2002, and the regularization keeps the force's contribution to the
first-order non-equilibrium flux. Without that, the forced flow rate would depend on the
relaxation time. Unresolved eddies are modelled with the Smagorinsky model [@Smagorinsky1963] in
the lattice form of @Hou1996. The local stress comes from the non-equilibrium populations, so no
finite differences are needed. Curved walls use interpolated bounce-back [@Bouzidi2001], and
forces on bodies use momentum exchange [@Ladd1994; @Mei2002]. Inlets start from rest with a
smooth ramp, and a viscous sponge near open boundaries absorbs acoustic waves. Two simpler
boundary choices were tested and rejected, for reasons given in the documentation: a velocity
bounce-back inlet and a zero-gradient outlet. The dye and temperature fields use semi-Lagrangian
MacCormack advection with the limiter of @Selle2008.

The design follows from three decisions:

* **One fused kernel, one precision switch.** Streaming and collision run in a single pull pass
  over the grid, parallelised with `rayon`. The floating-point type is a compile-time feature:
  32-bit by default for speed, 64-bit for convergence studies, where 32-bit round-off would
  otherwise hide the discretisation error.
* **Separate solver, scenarios, diagnostics and output.** The kernel (`lbm.rs`) does not know
  which scenario it runs. Scenarios build a grid, a wall mask and boundary conditions.
  Diagnostics (forces, spectra, Nusselt number) and writers (PNG, GIF, MP4, WAV) only read
  fields. A GPU solver written in WGSL through `wgpu` implements the same staircase-wall scheme,
  and a test checks it step for step against the CPU solver.
* **Verification as code.** Benchmark set-ups, reference values and tolerances live in the
  library (`benchmark.rs`, `validation.rs`, `study.rs`), not in separate scripts. The fast checks
  run in `cargo test`, and the published tables are regenerated with one command each.

# Verification

`nsim validate --full` checks Poiseuille flow, body-force-driven channel flow, the decay of a
Taylor–Green vortex, the lid-driven cavity at Re 100 and Re 1000 [@Ghia1982], the Strouhal number
of a confined cylinder wake, and the Schäfer–Turek cylinder benchmarks 2D-1 and 2D-2
[@Schafer1996]. With curved walls at 20 cells per diameter, the 2D-1 drag and pressure drop are
within 0.9% of the reference values. In the 2D-2 case, peak drag is within 2.7%, peak lift within
1.5%, and the Strouhal number within 0.0007.

Grid convergence was checked in 64-bit arithmetic. The Taylor–Green vortex converges at observed
order 2.00–2.01. For 2D-1 with curved walls, drag and pressure drop converge at order about 2.2.
The Richardson-extrapolated drag is 5.573, against the reference 5.5795, a difference of −0.11%
with a GCI of 0.26%. The documentation also reports the open results:

* The small steady lift converges at order 1.7. Its extrapolated value is 2.9% above the
  reference, inside its 3.6% GCI.
* The 2D-2 peak lift does not yet converge monotonically.
* At a fixed grid the drag error depends on the relaxation time, as expected for single-relaxation
  walls.

![Vortex street behind a cylinder computed with `nsim run cylinder --detail 1.5`.](cylinder.png)

# Research impact statement

TODO(author): JOSS asks for evidence of realised impact, or of credible near-term significance.
State only what is true. Possible items: courses or reading groups that use the code, studies or
theses that used it, issues or contributions from other users, or a concrete planned use with a
date. If there is none yet, describe the near-term use plainly. Do not invent adoption.

# AI usage disclosure

TODO(author): confirm and complete before submission. JOSS requires the tools and versions, where
they were used, the nature and scope of the assistance, and a statement that the authors
reviewed, edited and validated all AI-assisted output and made the core design decisions.

Draft: Claude (Anthropic) was used through Claude Code, including the Claude Opus 5.5 model
(`claude-opus-5-5`); list any other models used in earlier sessions. It assisted with writing
and refactoring the solver code, tests, documentation and a first draft of this paper. All
benchmark numbers quoted here were produced by running the software and were checked against
its output. The author [describe your actual review: what you read, re-derived, re-ran and
decided yourself].

# Acknowledgements

TODO(author): funding, or "This work received no specific funding."; people to thank.

# References
