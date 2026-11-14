# Theory: from Navier–Stokes to the lattice Boltzmann method

This page states the equations the solver uses and where each one comes from. It is a map, not
a textbook: each section names the source that proves its claims. The reading guide in
[reading.md](reading.md) gives the order in which to study those sources. The numerical evidence
that the code does what this page says is in [verification.md](verification.md).

All quantities below are in lattice units unless stated: the cell size Δx = 1 and the time step
Δt = 1.

## 1. The target equations

The solver approximates the incompressible Navier–Stokes equations for a Newtonian fluid of
constant density ρ₀:

$$
\frac{\partial \mathbf u}{\partial t} + (\mathbf u\cdot\nabla)\mathbf u
  = -\frac{1}{\rho_0}\nabla p + \nu\nabla^2\mathbf u + \frac{\mathbf F}{\rho_0},
\qquad \nabla\cdot\mathbf u = 0 .
$$

Here **u** is the velocity, p the pressure, ν the kinematic viscosity and **F** a body force per
unit volume. A passive scalar c (dye or temperature) is carried along with diffusivity κ:

$$
\frac{\partial c}{\partial t} + \mathbf u\cdot\nabla c = \kappa\nabla^2 c .
$$

The flow depends on the parameters only through the Reynolds number Re = UL/ν, where U and L are
a reference speed and length. Two flows with the same geometry and Re are the same flow at
different scales. This is why a simulation in lattice units can stand for a physical flow (§7).

## 2. The kinetic picture

The lattice Boltzmann method (LBM) does not discretise the equations above directly. It
discretises a kinetic equation for the *distribution function* f(**x**, **ξ**, t): the density of
particles at position **x** moving with velocity **ξ**. The Boltzmann equation with the
Bhatnagar–Gross–Krook (BGK) collision model is

$$
\frac{\partial f}{\partial t} + \boldsymbol\xi\cdot\nabla f = -\frac{1}{\tau}\left(f - f^{\mathrm{eq}}\right),
$$

where f^eq is the Maxwell–Boltzmann distribution with the local density and velocity, and τ is a
relaxation time (Bhatnagar, Gross & Krook 1954). Its velocity moments give the density and
momentum:

$$
\rho = \int f\,d\boldsymbol\xi, \qquad \rho\mathbf u = \int \boldsymbol\xi f\,d\boldsymbol\xi .
$$

The Chapman–Enskog expansion (Chapman & Cowling 1970) expands f around f^eq in the Knudsen
number, the ratio of the mean free path to the flow length scale. To second order, the moments
obey the compressible Navier–Stokes equations with pressure p = ρc_s² and viscosity ν = c_s²τ.
At low Mach number, Ma = |**u**|/c_s ≪ 1, these reduce to the incompressible equations of §1,
with errors of order Ma².

## 3. The lattice: D2Q9

The method keeps only a few particle velocities. D2Q9 uses nine velocities **c**ᵢ in 2D: the rest
velocity, four to the nearest neighbours and four along the diagonals. Their weights wᵢ are 4/9,
1/9 and 1/36, and the lattice speed of sound is c_s = 1/√3 (Qian, d'Humières & Lallemand 1992).
The velocities and weights are in `src/lattice.rs`.

These nine velocities are the fewest that still integrate the moments needed for Navier–Stokes
exactly: the density, momentum and momentum flux of a second-order expansion of the Maxwellian.
The equilibrium is that expansion:

$$
f_i^{\mathrm{eq}}(\rho,\mathbf u) = w_i\rho\left[1 + \frac{\mathbf c_i\cdot\mathbf u}{c_s^2}
  + \frac{(\mathbf c_i\cdot\mathbf u)^2}{2c_s^4} - \frac{\mathbf u\cdot\mathbf u}{2c_s^2}\right].
$$

Integrating the BGK equation along each characteristic **c**ᵢ for one time step, with the
trapezoidal rule for the collision term and a change of variable, gives the lattice Boltzmann
equation (Krüger et al. 2017, ch. 3):

$$
f_i(\mathbf x + \mathbf c_i,\ t+1) = f_i(\mathbf x, t)
  - \frac{1}{\tau}\left[f_i(\mathbf x,t) - f_i^{\mathrm{eq}}(\mathbf x,t)\right] + \left(1-\frac{1}{2\tau}\right)S_i .
$$

The right-hand side is the *collision*, which is local to each cell. Moving each fᵢ to its
neighbour is the *streaming* step. The change of variable shifts the viscosity to

$$
\nu = c_s^2\left(\tau - \tfrac12\right) = \frac{\tau - \tfrac12}{3},
$$

so τ must stay above ½. In the Chapman–Enskog analysis the scheme is second-order accurate in
space and time, with an extra compressibility error of order Ma².

**In the code.** `Lbm::step` in `src/lbm.rs` fuses both steps into one pass. Each cell *pulls*
the nine populations that arrive at it, collides them and writes the result to a second array.
The two arrays then swap.

## 4. Collision

### 4.1 Regularized BGK

Plain BGK relaxes every non-equilibrium mode at the same rate. The modes that do not take part
in hydrodynamics (the "ghost" modes) are barely damped when τ is close to ½, and they appear as
checkerboard noise. The regularized collision (Latt & Chopard 2006) keeps only the part of the
non-equilibrium distribution that hydrodynamics needs, rebuilt from its moments:

$$
f_i^{\mathrm{neq}} \approx w_i\left[\frac{\mathbf c_i\cdot\mathbf j^{\mathrm{neq}}}{c_s^2}
  + \frac{\mathbf Q_i : \boldsymbol\Pi^{\mathrm{neq}}}{2c_s^4}\right],\qquad
\mathbf Q_i = \mathbf c_i\mathbf c_i - c_s^2\mathbf I,
$$

where Π^neq = Σᵢ **c**ᵢ**c**ᵢ (fᵢ − fᵢ^eq) and **j**^neq = Σᵢ **c**ᵢ (fᵢ − fᵢ^eq). The
post-collision state is fᵢ^eq + (1 − 1/τ) fᵢ^neq + (1 − 1/2τ) Sᵢ.

Without a force **j**^neq is zero, and many texts drop it. **It is not zero with Guo forcing**
(§4.2): the equilibrium uses the half-force velocity, so **j**^neq = −**F**/2. If the term is
dropped, each step adds (3 − 1/τ)/2 of the force instead of all of it. The force is then right
only at τ = 1, and at τ = 0.55 a force-driven channel runs 41% slow. An earlier version of this
code had that bug, and the Poiseuille check missed it because it ran at τ near 1. The test
`forced_channel_is_independent_of_tau` in `tests/validation.rs` now covers τ from 0.55 to 1. The
GPU kernel had the same bug and has the same fix; `tests/gpu.rs` caught the mismatch in the
buoyancy-driven Rayleigh–Bénard case. The details are in
[verification.md](verification.md#3-forced-channel-at-several-relaxation-times).

### 4.2 Body force: Guo forcing

A body force enters through the source term (Guo, Zheng & Shi 2002a)

$$
S_i = w_i\left[\frac{\mathbf c_i - \mathbf u}{c_s^2} + \frac{(\mathbf c_i\cdot\mathbf u)\,\mathbf c_i}{c_s^4}\right]\cdot\mathbf F ,
$$

with the velocity defined as ρ**u** = Σᵢ **c**ᵢ fᵢ + **F**/2. The half-force shift and the factor
(1 − 1/2τ) remove the discrete-lattice errors that a naive force term leaves in the momentum
equation. The solver uses this for gravity, imposed pressure gradients and Boussinesq buoyancy.

### 4.3 Turbulence: Smagorinsky large-eddy simulation

At high Re, the smallest eddies are smaller than a cell. The Smagorinsky model (Smagorinsky 1963)
represents their effect as an extra eddy viscosity, ν_t = (C_s Δ)²|S̄|. In the LBM, the strain
rate is proportional to the non-equilibrium stress Π^neq, so the local relaxation time can be
solved for in closed form without finite differences (Hou et al. 1996):

$$
\tau_{\mathrm{eff}} = \tfrac12\left(\tau_0 + \sqrt{\tau_0^2 + 18\sqrt2\,C_s^2\,|\boldsymbol\Pi^{\mathrm{neq}}|/\rho}\right).
$$

For this formula the stress includes the Guo correction ½(**F u** + **u F**). The benchmarks in
[verification.md](verification.md) run with the model off (C_s = 0), because they resolve every
scale.

## 5. Boundaries

### 5.1 Walls: halfway bounce-back

A population that would stream into a solid cell comes back along the link it left:
f_ī(**x**_f, t+1) = f*_i(**x**_f, t), where ī is the opposite direction and the star means
post-collision. This puts the no-slip wall halfway along the link. It is second-order accurate
for walls aligned with the grid. The exact wall position depends weakly on τ (He et al. 1997;
Ginzburg, Verhaeghe & d'Humières 2008), which matters near τ = 1 and above.

A curved wall drawn on the grid becomes a staircase of cells. The staircase moves the wall by up
to half a cell, which is a first-order geometric error.

### 5.2 Curved walls: Bouzidi interpolated bounce-back

Bouzidi, Firdaouss & Lallemand (2001) correct for the true wall position. Let q ∈ (0, 1] be the
fraction of the link from the fluid node **x**_f to the wall:

$$
f_{\bar\imath}(\mathbf x_f, t+1) =
\begin{cases}
2q\,f^*_i(\mathbf x_f) + (1-2q)\,f^*_i(\mathbf x_f - \mathbf c_i), & q < \tfrac12,\\[4pt]
\dfrac{1}{2q}\,f^*_i(\mathbf x_f) + \dfrac{2q-1}{2q}\,f^*_{\bar\imath}(\mathbf x_f), & q \ge \tfrac12 .
\end{cases}
$$

With q = ½ both lines reduce to halfway bounce-back. `Lbm::set_curved_walls` finds q for every
wall link by bisection on the exact shape. The code labels directions the other way round: in
`src/lbm.rs` direction i is the one *arriving* at the fluid node, so the same formulas appear
with i and ī swapped. When the second fluid node is missing (a gap one cell wide), the code
falls back to halfway bounce-back.

### 5.3 Forces on bodies: momentum exchange

Every wall link carries momentum into the wall: the population sent toward the wall and the one
returned from it. Summed over all links of a body, this gives the hydrodynamic force (Ladd 1994;
Mei et al. 2002):

$$
\mathbf F = \sum_{\text{links}} \mathbf c_{\bar\imath}\left[f^*_{\bar\imath}(\mathbf x_f) + f_i(\mathbf x_f)\right],
$$

with i the direction arriving at the fluid node. Drag and lift coefficients follow as
C_d = 2F_x/(ρŪ²D) and C_l = 2F_y/(ρŪ²D), with y pointing up (the grid itself is y-down, so the code flips the sign). The bodies here are fixed, so the Galilean-invariance
corrections needed for moving bodies are not applied.

### 5.4 Inflow and outflow

* **Velocity inlet.** Populations entering from outside take the equilibrium at the prescribed
  velocity. For the Schäfer–Turek benchmark that velocity is a parabolic profile sampled at the
  ghost node the population comes from, and the density is the cell's own (`inlet_profile` and
  `inlet_local_density`). The flow ramps up smoothly from rest (`Sim::with_inlets`), so the
  start-up pressure wave stays small. A velocity bounce-back inlet (Ladd) was rejected because,
  together with the pressure outlet, it traps an organ-pipe acoustic mode.

  Even the equilibrium inlet reflects sound, so the channel between it and the pressure outlet
  (ρ fixed, a pressure node) behaves like a pipe closed at one end. Its lowest mode is a quarter
  wave with period 4·nx/c_s = 4√3·nx steps. A ramp shorter than that period excites the mode,
  and the ringing adds to the instantaneous forces: in the Schäfer–Turek 2D-2 case it raised
  C_d,max by a few percent (from about 5% above the reference to under 3% at D = 20). The benchmark setup therefore ramps over three periods (`benchmark.rs`),
  and its averaging window starts after the ramp ends.
* **Pressure outlet.** The non-equilibrium extrapolation of Guo, Zheng & Shi (2002b): the incoming
  population is the equilibrium at ρ = 1 and the neighbour's velocity, plus the neighbour's
  non-equilibrium part. A zero-gradient outlet was rejected because it gave a cylinder Strouhal
  number that was too low.
* **Sponge layer.** Near open edges, τ rises smoothly by up to 0.5 over max(12, n/16) cells. The
  extra viscosity absorbs sound waves before they reflect. The Schäfer–Turek setup keeps only the
  outlet sponge, because an inlet sponge would sit right in front of the cylinder.

## 6. The passive scalar

The dye or temperature field is advected by a semi-Lagrangian MacCormack scheme with the limiter
of Selle et al. (2008), and diffused explicitly. In the Boussinesq scenarios, temperature feeds
back into the flow as a buoyancy force through §4.2.

## 7. Lattice units, scaling and the error budget

A simulation is fixed by three numbers: the resolution N (cells across the reference length L),
the lattice velocity U (cells per step) and the Reynolds number. The lattice viscosity follows:
ν = UN/Re, and τ = ½ + 3ν.

There are two sources of error, the discretisation and compressibility:

$$
\varepsilon \approx a\,\Delta x^2 + b\,\mathrm{Ma}^2, \qquad \Delta x = L/N,\quad \mathrm{Ma} = U\sqrt3 .
$$

* **Acoustic scaling** keeps U fixed while refining. The Ma² term stays the same, so convergence
  stalls once a Δx² falls below b Ma².
* **Diffusive scaling** keeps τ fixed, so U ∝ 1/N and Ma ∝ Δx. Both terms then fall as Δx², and
  the scheme converges cleanly at second order. The studies in `nsim study` use this scaling.

The coefficient a depends on τ through the boundary closures. At a fixed grid, the Schäfer–Turek
drag error grows with τ − ½, close to quadratically (see
[verification.md](verification.md#43-the-effect-of-τ-at-a-fixed-grid)). This is a known property of
bounce-back-type walls with single-relaxation collisions. Two-relaxation-time (TRT) collisions
with the "magic" parameter Λ = 3/16 make the wall position independent of τ (Ginzburg,
Verhaeghe & d'Humières 2008); this solver does not implement TRT.

The code computes in 32-bit floats by default. Round-off then limits the relative error to a few
times 10⁻⁴, which shows up in the finest Taylor–Green grids. Build with
`--no-default-features --features f64` (headless, no GPU) to remove that floor.

Practical limits: keep U ≤ 0.1 (Ma ≤ 0.17), and keep τ above about 0.51 unless the LES is on.

## References

* Bhatnagar, P. L., Gross, E. P. & Krook, M. (1954). A model for collision processes in gases. *Physical Review* 94, 511–525.
* Bouzidi, M., Firdaouss, M. & Lallemand, P. (2001). Momentum transfer of a Boltzmann-lattice fluid with boundaries. *Physics of Fluids* 13, 3452–3459.
* Chapman, S. & Cowling, T. G. (1970). *The Mathematical Theory of Non-uniform Gases*, 3rd ed. Cambridge University Press.
* Ginzburg, I., Verhaeghe, F. & d'Humières, D. (2008). Two-relaxation-time lattice Boltzmann scheme: about parametrization, velocity, pressure and mixed boundary conditions. *Communications in Computational Physics* 3, 427–478.
* Guo, Z., Zheng, C. & Shi, B. (2002a). Discrete lattice effects on the forcing term in the lattice Boltzmann method. *Physical Review E* 65, 046308.
* Guo, Z., Zheng, C. & Shi, B. (2002b). Non-equilibrium extrapolation method for velocity and pressure boundary conditions in the lattice Boltzmann method. *Chinese Physics* 11, 366–374.
* He, X., Zou, Q., Luo, L.-S. & Dembo, M. (1997). Analytic solutions of simple flows and analysis of nonslip boundary conditions for the lattice Boltzmann BGK model. *Journal of Statistical Physics* 87, 115–136.
* Hou, S., Sterling, J., Chen, S. & Doolen, G. D. (1996). A lattice Boltzmann subgrid model for high Reynolds number flows. *Fields Institute Communications* 6, 151–166.
* Krüger, T., Kusumaatmadja, H., Kuzmin, A., Shardt, O., Silva, G. & Viggen, E. M. (2017). *The Lattice Boltzmann Method: Principles and Practice*. Springer.
* Ladd, A. J. C. (1994). Numerical simulations of particulate suspensions via a discretized Boltzmann equation. Part 1. *Journal of Fluid Mechanics* 271, 285–309.
* Latt, J. & Chopard, B. (2006). Lattice Boltzmann method with regularized pre-collision distribution functions. *Mathematics and Computers in Simulation* 72, 165–168.
* Mei, R., Yu, D., Shyy, W. & Luo, L.-S. (2002). Force evaluation in lattice Boltzmann methods involving curved geometry. *Physical Review E* 65, 041203.
* Qian, Y. H., d'Humières, D. & Lallemand, P. (1992). Lattice BGK models for Navier–Stokes equation. *Europhysics Letters* 17, 479–484.
* Selle, A., Fedkiw, R., Kim, B., Liu, Y. & Rossignac, J. (2008). An unconditionally stable MacCormack method. *Journal of Scientific Computing* 35, 350–371.
* Smagorinsky, J. (1963). General circulation experiments with the primitive equations. *Monthly Weather Review* 91, 99–164.
