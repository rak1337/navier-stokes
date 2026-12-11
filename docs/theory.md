# Theory: from Navier–Stokes to the lattice Boltzmann method

This page states the equations the solver uses and where each one comes from. It is a map, not
a textbook: each section names the source that proves its claims. The reading guide in
[reading.md](reading.md) gives the order in which to study those sources. The numerical evidence
that the code does what this page says is in [verification.md](verification.md).

All quantities below are in lattice units unless stated: the cell size Δx = 1 and the time step
Δt = 1.

**How to read this page.** Each section has three layers: the idea in words, the equation, and
where it sits in the code. If an equation is new to you, read the words first and come back to
it. The two derivations worked out here (the D2Q9 weights in §3.1 and the origin of the
viscosity in §3.2) are short enough to redo on paper, and redoing them is the fastest way to
understand the method.

**Notation.**

| Symbol | Meaning |
| --- | --- |
| fᵢ(**x**, t) | Population: the amount of fluid at cell **x** moving with lattice velocity **c**ᵢ |
| fᵢ^eq | Equilibrium population, a function of the local ρ and **u** only |
| fᵢ^neq | fᵢ − fᵢ^eq, the departure from equilibrium; it carries the viscous stress |
| ī | The direction opposite to i, so **c**_ī = −**c**ᵢ |
| wᵢ | Lattice weight of direction i |
| c_s | Lattice speed of sound, 1/√3 |
| τ | Relaxation time; ω = 1/τ is the collision frequency |
| ρ, **u** | Density and velocity, the zeroth and first moments of the populations |
| **Π** | Momentum flux tensor Σᵢ **c**ᵢ**c**ᵢ fᵢ (second moment) |
| Ma, Re, Kn | Mach number \|**u**\|/c_s, Reynolds number UL/ν, Knudsen number (mean free path / L) |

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
In the language of numerical integration, the velocities and weights form a Gauss–Hermite
quadrature rule for velocity space (He & Luo 1997; Shan, Yuan & Chen 2006): a sum over nine
points replaces an integral over all velocities, and it is exact for the polynomials in **ξ**
that the Navier–Stokes moments need.

### 3.1 Where the weights come from

The weights are not arbitrary. The lattice must reproduce, by finite sums, the velocity moments
of a Maxwellian at rest up to fourth order. With δ the Kronecker delta, the conditions are

$$
\sum_i w_i = 1,\qquad \sum_i w_i c_{i\alpha}c_{i\beta} = c_s^2\delta_{\alpha\beta},\qquad
\sum_i w_i c_{i\alpha}c_{i\beta}c_{i\gamma}c_{i\delta} =
  c_s^4(\delta_{\alpha\beta}\delta_{\gamma\delta}+\delta_{\alpha\gamma}\delta_{\beta\delta}+\delta_{\alpha\delta}\delta_{\beta\gamma}),
$$

and every odd moment vanishes, which the symmetry of the lattice gives for free. By symmetry
there are only three distinct weights: w₀ for the rest velocity, w₁ for the four axis velocities
and w₂ for the four diagonals. Write the conditions out for the x components:

* zeroth moment: w₀ + 4w₁ + 4w₂ = 1;
* Σ wᵢ c_ix² = c_s²: only the two axis velocities along x and the four diagonals have
  c_ix ≠ 0, so 2w₁ + 4w₂ = c_s²;
* Σ wᵢ c_ix⁴ = 3c_s⁴: since c_ix⁴ = c_ix² for c_ix ∈ {−1, 0, 1}, the same sum gives
  2w₁ + 4w₂ = 3c_s⁴;
* Σ wᵢ c_ix² c_iy² = c_s⁴: only the diagonals contribute, so 4w₂ = c_s⁴.

The second and third lines together force c_s² = 3c_s⁴, so c_s² = 1/3. Then w₂ = 1/36,
w₁ = (1/3 − 4/36)/2 = 1/9 and w₀ = 1 − 4/9 − 4/36 = 4/9. The speed of sound is a property of
the lattice, not a choice, and it is where the 3 in ν = (τ − ½)/3 comes from.

The equilibrium is the second-order expansion of the Maxwellian in **u**:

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

### 3.2 Why τ − ½: a sketch of the Chapman–Enskog analysis

This is the derivation to work through with Krüger et al. (2017, ch. 4) open beside it. It
explains the two facts the method rests on: that the moments of the populations obey the
Navier–Stokes equations, and that the viscosity is c_s²(τ − ½) rather than c_s²τ. Take the
unforced lattice Boltzmann equation with Δt = 1.

**Step 1: Taylor-expand the streaming.** Expanding fᵢ(**x** + **c**ᵢ, t + 1) about (**x**, t)
to second order gives

$$
D_i f_i + \tfrac12 D_i^2 f_i = -\frac{1}{\tau}\left(f_i - f_i^{\mathrm{eq}}\right),
\qquad D_i = \partial_t + \mathbf c_i\cdot\nabla .
$$

The ½Dᵢ² term is the error of moving populations a whole cell at a time. The −½ in the
viscosity will come from it.

**Step 2: separate the scales.** Introduce a small parameter ε, of the order of the Knudsen
number, and write

$$
f_i = f_i^{\mathrm{eq}} + \varepsilon f_i^{(1)} + \varepsilon^2 f_i^{(2)},\qquad
\partial_t = \varepsilon\,\partial_t^{(1)} + \varepsilon^2\partial_t^{(2)},\qquad
\nabla = \varepsilon\,\nabla^{(1)} .
$$

∂_t^(1) is the fast, convective time scale and ∂_t^(2) the slow, viscous one. Collision
conserves mass and momentum, so the corrections carry none: Σᵢ fᵢ^(n) = 0 and
Σᵢ **c**ᵢ fᵢ^(n) = 0 for n ≥ 1.

**Step 3: collect powers of ε.** With Dᵢ^(1) = ∂_t^(1) + **c**ᵢ·∇^(1),

$$
O(\varepsilon):\quad D_i^{(1)} f_i^{\mathrm{eq}} = -\frac{1}{\tau} f_i^{(1)},
\qquad
O(\varepsilon^2):\quad \partial_t^{(2)} f_i^{\mathrm{eq}}
  + \left(1 - \frac{1}{2\tau}\right) D_i^{(1)} f_i^{(1)} = -\frac{1}{\tau} f_i^{(2)} .
$$

The factor (1 − 1/2τ) appears when the ½Dᵢ² term of step 1 is rewritten with the O(ε)
equation: ½(Dᵢ^(1))² fᵢ^eq = −(1/2τ) Dᵢ^(1) fᵢ^(1).

**Step 4: take moments.** Summing the O(ε) equation, and its product with **c**ᵢ, over i gives
the Euler equations, the inviscid limit:

$$
\partial_t^{(1)}\rho + \nabla^{(1)}\!\cdot(\rho\mathbf u) = 0,\qquad
\partial_t^{(1)}(\rho\mathbf u) + \nabla^{(1)}\!\cdot\boldsymbol\Pi^{\mathrm{eq}} = 0,\qquad
\boldsymbol\Pi^{\mathrm{eq}} = \rho c_s^2\mathbf I + \rho\mathbf u\mathbf u .
$$

The pressure p = ρc_s² arrives here, as the isotropic part of Π^eq. The same moments of the
O(ε²) equation give ∂_t^(2)ρ = 0 and

$$
\partial_t^{(2)}(\rho\mathbf u) + \nabla^{(1)}\!\cdot\left[\left(1-\frac{1}{2\tau}\right)\boldsymbol\Pi^{(1)}\right] = 0,
\qquad \boldsymbol\Pi^{(1)} = \sum_i \mathbf c_i\mathbf c_i f_i^{(1)} .
$$

**Step 5: evaluate the non-equilibrium stress.** From the O(ε) equation,
Π^(1) = −τ Σᵢ **c**ᵢ**c**ᵢ Dᵢ^(1) fᵢ^eq. Using the moment conditions of §3.1, and the Euler
equations to remove the time derivative,

$$
\boldsymbol\Pi^{(1)} = -\tau\rho c_s^2\left(\nabla\mathbf u + (\nabla\mathbf u)^{\mathsf T}\right) + O(u^3).
$$

**Step 6: recombine.** Adding the two orders (ε∂_t^(1) + ε²∂_t^(2) = ∂_t), the momentum
equation becomes ∂_t(ρ**u**) + ∇·(ρ**uu**) = −∇p + ∇·**σ**, with the viscous stress

$$
\boldsymbol\sigma = -\left(1-\frac{1}{2\tau}\right)\boldsymbol\Pi^{(1)}
  = \rho\,c_s^2\left(\tau-\tfrac12\right)\left(\nabla\mathbf u + (\nabla\mathbf u)^{\mathsf T}\right).
$$

This is a Newtonian fluid with ν = c_s²(τ − ½). The −½ is the lattice's own numerical
diffusion from step 1, with the opposite sign to the physical viscosity; τ < ½ would give a
negative viscosity, and the scheme would blow up.

**What the sketch also tells you.**

* **The O(u³) term** in step 5 is an error. D2Q9 cannot represent the third velocity moment of
  the Maxwellian exactly, so the stress carries a spurious term of order ρu³. It is negligible at
  Ma ≪ 1, which is one reason for the limit U ≤ 0.1.
* **The regularized collision** (§4.1) keeps only the part of fᵢ^neq that is built from its
  first two moments. Step 6 shows that the Navier–Stokes equations need nothing more.
* **The stress is local.** Π^neq is known in every cell without finite differences, which is
  what makes the Smagorinsky model of §4.3 cheap.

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

On D2Q9 this resets the three ghost moments (xxy, xyy and xxyy) to equilibrium every step. That
is not free: beside a wall sliding at U, with τ − ½ below about 0.6 U, pinning the xxyy ghost
lets a checkerboard mode grow that BGK and TRT do not have
([verification.md §9](verification.md#9-the-regularized-collision-beside-a-moving-wall)).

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

**Where the formula comes from.** Halfway bounce-back assumes the wall is at q = ½. If the wall
is closer (q < ½), a population sent from **x**_f travels to the wall and back, a distance 2q of a
link, so it would land short of **x**_f. The scheme therefore interpolates linearly *before* the
bounce, between **x**_f and the next fluid node behind it, for the value that lands exactly at
**x**_f. If the wall is farther (q ≥ ½), the population would overshoot, so the scheme
interpolates *after* the bounce, between the bounced value and the value already leaving **x**_f
in the opposite direction. Both branches are linear interpolation, which places the wall with
second-order accuracy for any q.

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

with i the direction arriving at the fluid node.

**Why this is the force.** On each wall link, the population f*_ī carries momentum
**c**_ī f*_ī into the wall, and the population fᵢ that comes back carries **c**ᵢ fᵢ out of it.
The difference, **c**_ī f*_ī − **c**ᵢ fᵢ = **c**_ī (f*_ī + fᵢ), is the momentum the wall takes
up in one step; summed over the links it is the force on the body (Δt = 1). The sum is exact for
the discrete scheme, including the interpolated populations of §5.2: it is the momentum the
solver actually exchanges with the wall, not an approximation to it. Drag and lift coefficients follow as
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
Verhaeghe & d'Humières 2008); `--collision trt` selects it.

The code computes in 32-bit floats by default and stores each population as f_i − w_i, its
deviation from rest, so that the 24 bits are not spent on the constant w_i (Lehmann et al.
2022). Round-off then limits the relative error to about 10⁻⁴, which shows up only in the
Taylor–Green grid at N = 512 ([verification.md §2](verification.md#2-convergence-on-an-exact-solution-taylorgreen-vortex)). Build
with `--no-default-features --features f64` (headless, no GPU) to remove that floor.

Practical limits: keep U ≤ 0.1 (Ma ≤ 0.17), and keep τ above about 0.51 unless the LES is on.

**A worked example: the Schäfer–Turek 2D-1 case at D = 20.** The physical problem has a cylinder
of diameter D = 0.1 m, mean inflow Ū = 0.2 m/s and ν = 10⁻³ m²/s, so Re = ŪD/ν = 20.

1. Choose the resolution: D = 20 cells, so Δx = 0.1 m / 20 = 5 mm.
2. Choose the lattice velocity: Ū = 0.03 (`nsim study` uses 0.06·10/D). The peak inflow is
   1.5Ū = 0.045, a Mach number of 0.078.
3. Re fixes the lattice viscosity: ν = ŪD/Re = 0.03 · 20 / 20 = 0.03, so τ = ½ + 3ν = 0.59.
4. The time step follows from matching the velocity:
   Δt = Ū_lattice Δx / Ū_physical = 0.03 · 0.005 / 0.2 = 7.5·10⁻⁴ s. Check it against the
   viscosity: ν_lattice Δx²/Δt = 0.03 · 2.5·10⁻⁵ / 7.5·10⁻⁴ = 10⁻³ m²/s, as required.
5. One convective time D/Ū is 20/0.03 ≈ 667 steps, or 0.5 s.

Doubling the resolution with diffusive scaling halves Ū, keeps τ = 0.59 and quarters Δt. A grid
twice as fine therefore costs sixteen times as much: four times the cells, and four times the
steps per convective time, since D/Ū in steps grows from 20/0.03 to 40/0.015. This is why each
grid in the convergence study of verification.md §4.2 takes about sixteen times as long as the
one before it.

## References

* Bhatnagar, P. L., Gross, E. P. & Krook, M. (1954). A model for collision processes in gases. *Physical Review* 94, 511–525.
* Bouzidi, M., Firdaouss, M. & Lallemand, P. (2001). Momentum transfer of a Boltzmann-lattice fluid with boundaries. *Physics of Fluids* 13, 3452–3459.
* Chapman, S. & Cowling, T. G. (1970). *The Mathematical Theory of Non-uniform Gases*, 3rd ed. Cambridge University Press.
* Ginzburg, I., Verhaeghe, F. & d'Humières, D. (2008). Two-relaxation-time lattice Boltzmann scheme: about parametrization, velocity, pressure and mixed boundary conditions. *Communications in Computational Physics* 3, 427–478.
* Guo, Z., Zheng, C. & Shi, B. (2002a). Discrete lattice effects on the forcing term in the lattice Boltzmann method. *Physical Review E* 65, 046308.
* Guo, Z., Zheng, C. & Shi, B. (2002b). Non-equilibrium extrapolation method for velocity and pressure boundary conditions in the lattice Boltzmann method. *Chinese Physics* 11, 366–374.
* He, X., Zou, Q., Luo, L.-S. & Dembo, M. (1997). Analytic solutions of simple flows and analysis of nonslip boundary conditions for the lattice Boltzmann BGK model. *Journal of Statistical Physics* 87, 115–136.
* He, X. & Luo, L.-S. (1997). Theory of the lattice Boltzmann method: from the Boltzmann equation to the lattice Boltzmann equation. *Physical Review E* 56, 6811–6817.
* Hou, S., Sterling, J., Chen, S. & Doolen, G. D. (1996). A lattice Boltzmann subgrid model for high Reynolds number flows. *Fields Institute Communications* 6, 151–166.
* Krüger, T., Kusumaatmaja, H., Kuzmin, A., Shardt, O., Silva, G. & Viggen, E. M. (2017). *The Lattice Boltzmann Method: Principles and Practice*. Springer.
* Ladd, A. J. C. (1994). Numerical simulations of particulate suspensions via a discretized Boltzmann equation. Part 1. *Journal of Fluid Mechanics* 271, 285–309.
* Latt, J. & Chopard, B. (2006). Lattice Boltzmann method with regularized pre-collision distribution functions. *Mathematics and Computers in Simulation* 72, 165–168.
* Lehmann, M., Krause, M. J., Amati, G., Sega, M., Harting, J. & Gekle, S. (2022). Accuracy and performance of the lattice Boltzmann method with 64-bit, 32-bit, and customized 16-bit number formats. *Physical Review E* 106, 015308.
* Mei, R., Yu, D., Shyy, W. & Luo, L.-S. (2002). Force evaluation in lattice Boltzmann methods involving curved geometry. *Physical Review E* 65, 041203.
* Qian, Y. H., d'Humières, D. & Lallemand, P. (1992). Lattice BGK models for Navier–Stokes equation. *Europhysics Letters* 17, 479–484.
* Selle, A., Fedkiw, R., Kim, B., Liu, Y. & Rossignac, J. (2008). An unconditionally stable MacCormack method. *Journal of Scientific Computing* 35, 350–371.
* Shan, X., Yuan, X.-F. & Chen, H. (2006). Kinetic theory representation of hydrodynamics: a way beyond the Navier–Stokes equation. *Journal of Fluid Mechanics* 550, 413–441.
* Smagorinsky, J. (1963). General circulation experiments with the primitive equations. *Monthly Weather Review* 91, 99–164.
