# Reading guide

This page is a route through the literature behind this code, in the order that builds on itself.
Each entry says what to read and what to take from it. The last section is left for your own notes.

Everything listed here is a real, citable source. Where only part of a book is needed, the
chapters are given.

## Stage 1: the fluid mechanics

The goal is to know what the Navier–Stokes equations say, what the Reynolds number does, and why a
cylinder sheds vortices.

1. **Tritton, D. J. (1988). *Physical Fluid Dynamics*, 2nd ed. Oxford University Press.**
   Chapters 1–3 (the equations, dynamical similarity and the Reynolds number), and the chapter on
   flow past a cylinder. It is mostly physical explanation with little heavy mathematics, and is
   the best first book.
2. **Kundu, P. K., Cohen, I. M. & Dowling, D. R. (2016). *Fluid Mechanics*, 6th ed. Academic
   Press.** The chapters on viscous flow and boundary layers, for the derivations Tritton skips.
3. **Van Dyke, M. (1982). *An Album of Fluid Motion*. Parabolic Press.** Photographs of real
   flows, including the cylinder wake at the Reynolds numbers simulated here. Compare them with
   the studio's dye view.

## Stage 2: the lattice Boltzmann method

The goal is to be able to derive the viscosity formula ν = (τ − ½)/3 yourself and to understand
every line of `src/lbm.rs`.

4. **Krüger, T. et al. (2017). *The Lattice Boltzmann Method: Principles and Practice*.
   Springer.** This is the main reference for the code.
   * Ch. 1–3: introduction, the fluid dynamics needed, and the lattice Boltzmann equation.
     Check the chapter titles in your edition; the topics below are in this order.
   * Ch. 4 (Chapman–Enskog analysis). Hard but central: it is where ν = c_s²(τ − ½) comes from.
   * Ch. 5 (boundary conditions): bounce-back, the τ-dependence of the wall position, and
     velocity and pressure boundaries.
   * Ch. 6 (forces): Guo forcing, and why the half-force velocity shift is needed.
   * Ch. 7 (non-dimensionalisation): lattice units, acoustic and diffusive scaling. This is the
     background to §7 of [theory.md](theory.md).
   * The later chapters on MRT and TRT collisions (the TRT "magic parameter" mentioned in
     [verification.md](verification.md)), on boundaries for fluid–structure interaction
     (Bouzidi interpolation and momentum exchange), on sound waves (the organ-pipe mode found in
     the Schäfer–Turek runs) and on implementation (memory layout and performance).
5. **Succi, S. (2001). *The Lattice Boltzmann Equation for Fluid Dynamics and Beyond*. Oxford
   University Press.** A broader and more physical view, useful once Krüger et al. is familiar.
6. **Chen, S. & Doolen, G. D. (1998). Lattice Boltzmann method for fluid flows. *Annual Review of
   Fluid Mechanics* 30, 329–364.** A short review that places the method among the others.

The primary papers, to read after the corresponding chapter:

* Qian, d'Humières & Lallemand (1992) for the D2Q9 BGK model.
* Latt & Chopard (2006) for the regularized collision used here.
* Guo, Zheng & Shi (2002) for forcing.
* Bouzidi, Firdaouss & Lallemand (2001) for curved walls.

Full entries are in the reference list of [theory.md](theory.md).

## Stage 3: verification and benchmarks

The goal is to know how to show that a solver is right, and how to report it.

7. **Roache, P. J. (1998). *Verification and Validation in Computational Science and
   Engineering*. Hermosa.** The difference between verification (solving the equations right)
   and validation (solving the right equations), observed order of accuracy, and Richardson
   extrapolation.
8. **Roache, P. J. (1994). Perspective: a method for uniform reporting of grid refinement
   studies. *Journal of Fluids Engineering* 116, 405–413.** The grid convergence index (GCI),
   the standard way to put an error bar on a converged number.
9. **Schäfer, M. & Turek, S. (1996). Benchmark computations of laminar flow around a cylinder.
   In *Flow Simulation with High-Performance Computers II*, Notes on Numerical Fluid Mechanics
   48, 547–566. Vieweg.** The benchmark in `nsim study cylinder`: read the problem definition and
   the comparison of the original 17 groups' results.
10. **Ghia, U., Ghia, K. N. & Shin, C. T. (1982). High-Re solutions for incompressible flow using
    the Navier–Stokes equations and a multigrid method. *Journal of Computational Physics* 48,
    387–411.** The cavity reference data used by `nsim validate`.
11. **Taylor, G. I. & Green, A. E. (1937). Mechanism of the production of small eddies from large
    ones. *Proceedings of the Royal Society A* 158, 499–521.** The source of the exact decaying
    vortex used in the convergence study.

## Stage 4: turbulence and large-eddy simulation

Only needed for the high-Re scenarios (car, airfoil), which use the Smagorinsky model.

12. **Pope, S. B. (2000). *Turbulent Flows*. Cambridge University Press.** Ch. 13 on large-eddy
    simulation, including the Smagorinsky model and its limits.
13. **Davidson, P. A. (2015). *Turbulence: An Introduction for Scientists and Engineers*, 2nd ed.
    Oxford University Press.** The chapter on two-dimensional turbulence, which explains the
    inverse energy cascade noted under the README's known limits.

## Stage 5: performance

14. **Williams, S., Waterman, A. & Patterson, D. (2009). Roofline: an insightful visual
    performance model for multicore architectures. *Communications of the ACM* 52(4), 65–76.**
    The LBM kernel is limited by memory bandwidth, not arithmetic. The roofline model shows how
    close the measured MLUPS is to the hardware limit.
15. **Wellein, G., Zeiser, T., Hager, G. & Donath, S. (2006). On the single processor performance
    of simple lattice Boltzmann kernels. *Computers & Fluids* 35, 910–919.** Data layouts and
    bandwidth limits for LBM kernels specifically.

## Stage 6: the paper

16. **Smith, A. M., Niemeyer, K. E., Katz, D. S., Barba, L. A. et al. (2018). Journal of Open
    Source Software (JOSS): design and first-year review. *PeerJ Computer Science* 4, e147.**
    What a JOSS paper is and what its reviewers check. Read the journal's current author
    guidelines on its website as well; they change.
17. Related open-source LBM codes, for the "state of the field" section a JOSS paper needs.
    These three are described in the 2021 special issue of *Computers & Mathematics with
    Applications*, volume 81:
    * Palabos: Latt, J. et al. (2021), 334–350.
    * OpenLB: Krause, M. J. et al. (2021), 258–288.
    * waLBerla: Bauer, M. et al. (2021), 478–501.

## Your notes

Use this section for your own summaries, questions and the equations you have derived. Writing
the Chapman–Enskog derivation out by hand once is worth more than reading it three times.

<!-- Add notes below this line. -->
