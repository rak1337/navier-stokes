---
title: 'A lagged halfway term makes central linear interpolation walls stable with flow in the two-relaxation-time lattice Boltzmann method'
authors:
  - name: Rakshak
    orcid: 0009-0006-2200-2789
    affiliation: 1
affiliations:
  - name: Independent researcher
    index: 1
date: 11 December 2026
bibliography: paper.bib
---

# Abstract

Central linear interpolation (CLI) is the curved-wall rule of the two-relaxation-time (TRT)
lattice Boltzmann method whose steady solution does not depend on the relaxation time at fixed
magic parameter [@Ginzburg2003; @Ginzburg2008]. At rest it supports a neutral staggered-momentum
solution [@Ginzburg2008]. We show that flow past a wall that the lattice cuts obliquely makes
this mode grow, while flow along a wall aligned with the lattice does not. On a mirror-symmetric
annulus the growth is second order in the flow speed, and degenerate perturbation theory of the
one-step Jacobian predicts its rate to 0.1–4%; on a straight wall at slope 5/16 it is first order.
In a random disk bed the mode stops plain CLI converging from Re ≈ 5 and makes it diverge from
Re ≈ 20. We remove it by taking a fraction β of the halfway bounce-back term from the previous
time step. The change vanishes at a steady state, so CLI's steady solution and its
τ-independence are kept exactly, and it costs one stored value per wall link. A free-streaming
reflection analysis gives the exact condition β ≤ 4·min(q, 1 − q)/(1 + 2q) for a wall link at cut
fraction q. Near τ = ½ the sound modes of a narrow gap set a second, viscous limit: for modes
uniform along a flat wall the scheme reduces exactly to D1Q3, and a balance of wall gain against
bulk attenuation predicts the threshold of wide gaps to 0.1%. The default lag
β = min(¼, 2q, 1 − q, 8(τ − ½)/(2q − 1)) is damped at rest from τ = 0.5001 to 32, with one
exception that plain CLI shares, and with flow on curved walls, in the disk bed, where it reaches
CLI's τ-independent permeability, and on the unsteady cylinder benchmark 2D-2. It is compared
with the full one-step delay, which diverges at τ ≤ 0.6, and the corrected interpolations MGULI
and MGDLI, each of which is unstable on one side of q = ½.

# 1. Introduction

Interpolated bounce-back rules place a no-slip wall at its true position between lattice nodes.
For a wall link from fluid node x_f along c_i, cut at a fraction q of the link, the two most
common are the two-branch linear rule of @Bouzidi2001 and the central linear interpolation (CLI)
of @Ginzburg2003. With the TRT collision at fixed magic parameter Λ, the bulk solution depends
on the relaxation time τ only through Λ, and CLI is the linear rule that keeps that property at
the wall [@Ginzburg2008]. The Bouzidi rule does not: on the curved-wall test of §3 its error
changes by a factor of five between τ = 0.52 and 2, while CLI's changes by 5%. The property
matters most in porous media, where a permeability that moves with τ is a calibration problem.

CLI has a known weakness. @Ginzburg2008 [§5.4] show that halfway bounce-back, CLI and the
multireflection rule MR1 satisfy their closure relations exactly and so support a staggered
solution, a period-2 momentum j ∝ (−1)^(x+t) that nothing in the scheme damps. They remove it by
a full one-step delay of the halfway term, a remedy that goes back to @Cornubert1991 for
bounce-back and that the preprint of @Ginzburg2003 applies to MR1, and they recommend the
corrected rules MGULI and MGDLI, which do not support it. In closed boxes their companion study
[@Ginzburg2008b, §3.1.2] finds that CLI solutions "may oscillate in time" when the staggered
invariant is present initially, even when no link has q = 0, and that pairing CLI with
MGULI/MGDLI on the adjacent walls suppresses the oscillation. @Ginzburg2023 restate the staggered invariants for the LI+ family and
note that CLI and MR1 "may not converge" at intermediate Reynolds numbers, suggesting the
staggered solutions as a cause. Blends of the current and previous step in the neighbour term
are also known: @Ginzburg2008 allow one in their MLI family, and the LI+ flag I(t) ∈ [0, 1] of
@Ginzburg2023 leaves the steady state unchanged and sets the boundary time step. In all of these
the halfway term is either at the current step or delayed in full. Single-node
schemes take values from the previous step for locality [@ZhaoYong2017; @Marson2021], and
@Zhao2026 proves rest-state stability of TRT with reversible walls, which excludes interpolated
rules.

This paper makes four contributions.

1. It explains how flow destabilises the staggered mode of plain CLI: a global mode at rest,
   coupled to the flow by walls that the lattice cuts obliquely, at a rate that perturbation
   theory of the one-step Jacobian predicts (§3).
2. It proposes a partial lag β on the halfway term alone, which keeps CLI's steady state
   exactly (§2), and derives two limits on β: an exact free-streaming bound and a viscous
   narrow-gap limit near τ = ½ (§4).
3. It shows that the staggered mode is enough to explain the non-convergence of CLI in a random
   disk bed, from Re ≈ 5, and that the lag restores CLI's τ-independent permeability there (§5).
4. It measures the effect on unsteady flow (§6) and compares the lag with the full delay, MGULI
   and MGDLI (§7).

All results come from the open-source solver `navier-stokes` (Rust, CLI `nsim`), and the main
ones are reproduced by an independent reference code; §9 gives the commands. The supporting
tables, with more cases than are shown here, are in `docs/verification.md` §8 of the repository.

# 2. The scheme

We use D2Q9 [@Qian1992] with the TRT collision [@Ginzburg2008] at Λ = 3/16 unless stated, and
body forces enter by the scheme of @Guo2002. Let f*_i be post-collision
populations, ī the direction opposite to i, and κ = (1 − 2q)/(1 + 2q). For a wall link where
c_ī points from x_f to the wall, plain CLI reconstructs the population entering the fluid as

f_i(x_f, t+1) = f*_ī(x_f, t) + κ [f*_ī(x_f + c_i, t) − f*_i(x_f, t)].   (1)

The first term is halfway bounce-back. The damped rule replaces it by a blend of the current and
the previous step,

f_i(x_f, t+1) = (1 − β) f*_ī(x_f, t) + β f*_ī(x_f, t−1) + κ [f*_ī(x_f + c_i, t) − f*_i(x_f, t)].   (2)

At a steady state f*_ī(x_f, t−1) = f*_ī(x_f, t), so (2) has exactly the steady solutions of (1),
for every β, including CLI's τ-independence at fixed Λ. In unsteady flow it adds
β(f*_ī(t−1) − f*_ī(t)), a change of order ∂f/∂t. For a period-2 signal it is a change of order
one, which is what damps the staggered mode. When x_f + c_i is solid, both rules fall back to
halfway bounce-back without the lag. The rule stores one value per wall link.

The lag may depend on the link, since it does not touch the steady state. The default is

β(q, τ) = min(¼, 2q, 1 − q), and for q > ½ also β ≤ 8(τ − ½)/(2q − 1).   (3)

The factor 2q follows from the large-τ bound of §4.1, the factor 1 − q from its low-frequency
branch, and the last cap from the narrow-gap modes of §4.2. The last cap binds only for
τ < 0.5156, since max_q (2q − 1)·min(¼, 1 − q) = ⅛.

Moving walls add each rule's own multiple of 6w_i ρ(c_i·u_w) to the reconstructed population: 1
for halfway bounce-back, Bouzidi at q < ½ and MGULI; 1/(2q) for Bouzidi at q ≥ ½ and MGDLI;
2/(1 + 2q) for CLI and (2). The lag needs no term of its own, because it acts on the difference
of two halfway values and u_w is steady.

# 3. Why the staggered mode grows with flow

**The test.** A steady, divergence-free field is prescribed in an annulus
r₁ = 0.17N ≤ r ≤ r₂ = 0.43N centred in an N × N periodic box, with stream function
ψ = A s²(1 − s)²(1 + ½ cos 2θ + 0.3 sin θ), s = (r − r₁)/(r₂ − r₁). A body force
F = (u·∇)u − ν∇²u makes it exact. The double roots of ψ put u = 0 on both circles, which cut the
lattice links at irregular distances on every grid. Re = u_max(r₂ − r₁)/ν, and the error is the
relative L2 norm of the velocity over the fluid cells, in 64-bit floats. A global mass correction
every 8 steps compensates the mass leak of interpolated walls; an interval of 1 or 64 gives the
same error.

**The failure.** At Re = 5 with plain CLI the residual stops falling and then rises for every
τ ≥ 0.55 at N = 128, and the run diverges at τ = 2. The growing perturbation is the staggered
momentum, spread over the annulus.

**The spectrum.** Let J be the Jacobian of one step about the converged state, over the
populations and the lagged wall history. The product J·v is the central difference
(S(x + hv) − S(x − hv))/2h of the step S, with truncation error O(h²) ≈ 10⁻¹² at h = 10⁻⁶.
Arnoldi iteration on P = (I − J)/2 maps the period-2 branch of J near −1 to P's dominant
eigenvalues near 1, and the mass and slow viscous modes near +1 to about 0. At N = 16 it gives
the staggered eigenvalue of the dense spectrum to 10⁻¹² in |λ|. At N = 64, τ = 0.8 and Re = 5 it
gives a plain-CLI rate ln|λ| of +8.30·10⁻⁶ per step. A twin run perturbed by 10⁻⁹ and rescaled
each window gives +7.5·10⁻⁶, Bouzidi gives −4.2·10⁻³, and staircase walls and the periodic box
without walls give 10⁻¹¹. The rate hardly depends on Λ (7.0·10⁻⁶ to 7.9·10⁻⁶ by the twin run for
Λ from 1/12 to 1).

**Perturbation theory.** At rest, in the N = 16 annulus at τ = 0.8 (1,116 unknowns), the
eigenvalue −1 of plain CLI is double and semisimple. Its two modes are global staggered-momentum
fields, jx ∝ (−1)^x and jy ∝ (−1)^y, of uniform amplitude on every fluid cell, not wall modes.
With flow of strength s, J = J₀ + sJ₁ + s²J₂ + O(s³), and degenerate perturbation theory reduces
the problem to the 2 × 2 matrix −I + sM₁ + s²M₂, with M₁ = LJ₁R and M₂ = LJ₂R + LJ₁SJ₁R, where R
and L hold the right and left rest modes and S is the reduced resolvent on the rest of the
spectrum. J₁ and J₂ are fourth-order differences of Jacobians at s = 0, ±a, ±2a, with s measured in
Re. The annulus mirror makes the spectrum even in s, and here M₁ vanishes, to 1.5·10⁻¹² entrywise.
The eigenvalues of M₂, −1.264·10⁻⁵ ± 2.40·10⁻⁶ i per Re², predict a complex pair growing at a rate
∝ Re²:

| Re | 0.5 | 1 | 2 | 4 |
| --- | ---: | ---: | ---: | ---: |
| dense spectrum | 3.1569e-6 | 1.2597e-5 | 4.9931e-5 | 1.9400e-4 |
| M₂ | 3.1595e-6 | 1.2638e-5 | 5.0550e-5 | 2.0219e-4 |
| difference | 0.08% | 0.32% | 1.2% | 4.2% |

The difference grows about four times per doubling of Re, as an O(s⁴) remainder should. Most of
M₂ comes from the second-order coupling J₁SJ₁ through the rest of the spectrum, not from J₂.
Split by rows, the wall cells supply 91% of the real part of the M₂ eigenvalue, as the small
difference of two terms each about eight times larger: the wall-link rows contribute
+1.01·10⁻⁴ per Re² and the other rows of the same cells −1.13·10⁻⁴, against a total of
−1.26·10⁻⁵. So the mode is global but the wall drives it, and a model that kept
only the interpolated links would get even the sign wrong.

**Which walls drive it.** The same expansion in a straight channel of height 7.3, periodic over
16 cells, at τ = 0.8, predicts the dense rates to 0.2% at peak speed u = 0.01 and 1.1% at 0.04.

| lower wall | M₁ eigenvalues (per u) | M₂ eigenvalues (per u²) | dense rate, u = 0.02 |
| --- | --- | --- | ---: |
| flat | — | — | < 4e-12 |
| slope 5/16, point-symmetric | ±2.82e-3 | +2.9e-5, +1.39e-3 | +5.60e-5 |
| slope 1, point-symmetric | 0 (1e-10) | −0.163, +0.112 | +6.49e-5 |

Flow along a flat wall leaves |λ| = 1 to 4·10⁻¹² for Poiseuille flows up to u = 0.08. A straight
wall at slope 5/16 drives the mode at first order, with a real pair ±μ in M₁, although the
channel's point symmetry, which reverses the flow, makes its spectrum even in u. A diagonal wall, with the same cut fraction
q on every link, drives it at second order, with a coefficient (0.170 per peak u²) 7.8 times the
annulus one (0.0219 per u_max²). So curvature is not needed, nor variation of q along the wall:
the growth needs a wall that the lattice cuts obliquely. Whether it is first or second order in u
is a property of the geometry's symmetry, and the coefficient depends on the grid. On the annulus
at Re = 5 and τ = 0.8, Arnoldi gives rate/u_max² = 0.0203, 0.0092 and 0.0016 at N = 32, 64 and
128. Plain CLI still grows at N = 128, but by a smaller margin.

At rest the staggered mode of the closed box is exactly neutral for halfway bounce-back and
plain CLI at every point tested, as @Ginzburg2008 predict; Bouzidi damps it except at q = ½,
where it reduces to halfway bounce-back.

# 4. Stability limits of the lag

## 4.1 The free-streaming bound

As τ → ∞ the bulk becomes free streaming, and a wave on a wall link is reflected by (2) alone.
Write a(t) = f*_ī(x_f, t) for the population travelling to the wall and b(t) = f_i(x_f, t) for
the reflected one. In free streaming f*_ī(x_f + c_i, t) = a(t + 1) and f*_i(x_f, t) = b(t), so
(2) reads b(t+1) = (1 − β) a(t) + β a(t−1) + κ[a(t+1) − b(t)]. For a, b ∝ λ^t the reflection
coefficient is

R(λ) = [(1 − β) + β/λ + κλ] / (λ + κ).   (4)

R(1) = 1 for every β: mass is conserved at rest. On the unit circle, λ = e^{iω} with c = cos ω,
a short calculation gives

|N|² − |D|² = 2β (c − 1) [2κc + 1 + κ − β],

where N and D are the numerator and denominator of (4). Since c ≤ 1, |R| ≤ 1 at every frequency
exactly when the linear factor is non-negative at c = ±1, that is

0 ≤ β ≤ min(1 − κ, 1 + 3κ) = 4·min(q, 1 − q)/(1 + 2q).   (5)

For q < ½ the binding end is c = −1, the period-2 wave, where R(−1) = −1 + 2β/(1 − κ). Plain CLI
(β = 0) has R(−1) = −1: the neutral staggered invariant. Any β inside (5) damps it, and
β = 2q/(1 + 2q) is dead-beat. For q > ½, where κ < 0, the binding end is c = 1, and low
frequencies are the first to exceed |R| = 1: with β 2% above the bound, |R| peaks at
ω/π = 0.09, 0.037, 0.022 and 0.006 at q = 0.6, 0.8, 0.9 and 0.99.

**Check.** In a 12-cell flat channel with a fixed β, the smallest stable q found by bisection on
the exact spectrum rises with τ to the bound (5): at β = ¼ it is β/25.9 at τ = 2, β/5.80 at
τ = 4, β/3.67 at τ = 32 and 0.0713 at τ = 1000, against 0.0714 from (5). Nothing is unstable for
τ ≤ 1.7. So every fixed β > 0 is unstable at rest on links with small enough q once τ is large:
at τ = 2, q = 0.01, β = ¼ the mode grows at +0.031 per step. The cap 2q < 4q/(1 + 2q) of (3)
keeps every q < ½ inside (5), and the full ¼ is used only from q = ⅛, above the 1/14 that ¼
needs. Rest scans of flat, corner and four-sided boxes with this cap find no unstable case from
τ = 0.505 to 32, while a slope of 4 instead of 2 fails at q = 0.02–0.06 for τ ≥ 12, as (5)
predicts (`docs/verification.md` §8.5).

## 4.2 The viscous limit in narrow gaps

The bound (5) is the large-τ worst case. As τ → ½ the bulk loses its viscous damping of sound,
and on links with q > ½ a lag well inside (5) still makes the modes of a narrow gap grow. In a
flat channel at rest, τ = 0.505, the cap min(¼, 2q) alone gives growing modes for q ≥ 0.9 at
widths 4, 8 and 12 (+2.1·10⁻³ per step at width 4, q = 0.999). Their eigenvalues have
arg λ ≈ ±0.12π, ±0.065π and ±0.045π at widths 4, 8 and 12, a period of 2H/c_s: the round trip of
sound across the gap, not the staggered mode.

*Reduction.* For modes uniform along a flat wall, the D2Q9 TRT channel is exactly D1Q3 BGK at
the same τ, for every Λ. Summing over each value of the normal velocity gives the D1Q3 weights
⅔, ⅙, ⅙ with c_s² = ⅓. The only odd moment of D1Q3 is the conserved momentum, so Λ drops out.
All links of a flat wall share q, so rule (2) maps unchanged. The D1Q3 map, of dimension 3w + 2
for a w-cell gap, has its eigenvalues in the D2Q9 spectrum to 10⁻¹⁰.

The smallest fixed β that makes the channel grow, minimised over widths 2–24 (D1Q3 bisection,
confirmed in D2Q9 at 0.995 and 1.005 times each value checked):

| q | τ = 0.5001 | τ = 0.501 | τ = 0.505 | τ = 0.51 | τ = 0.52 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.6 | 0.385 | 0.455 | 0.595 | 0.699 | 0.845 |
| 0.7 | 0.0198 | 0.113 | 0.287 | 0.405 | 0.569 |
| 0.8 | 0.00403 | 0.0376 | 0.149 | 0.248 | 0.395 |
| 0.9 | 0.00215 | 0.0208 | 0.0935 | 0.169 | 0.290 |
| 0.99 | 0.00149 | 0.0146 | 0.0686 | 0.128 | 0.230 |

For q ≥ 0.8 the 3- or 4-cell gap sets every entry. C = β_c(2q − 1)/(τ − ½) is 11.2 or more for
q ≥ 0.7. For q < ½ the threshold is 0.84–0.98 at every τ tested, far above ¼.

*Why.* A gap mode uniform along the wall is a 1D sound wave between two walls. For a given λ the
D1Q3 bulk has two solutions v z^x. One wall fixes their amplitude ratio, a reflection
coefficient R_wall. A channel mode satisfies R_wall²(z_r/z_l)^H = 1 exactly, with
H = w − 1 + 2q. At low frequency ln|R_wall| = a(β, q, τ)ω² + O(ω⁴), and the bulk attenuates
the wave by (2ν/c_s³)ω² per cell of gap, there and back. For the fundamental, ω = πc_s/H, the ω² cancels, and the
threshold is

a(β_c, q, τ) = νH/c_s³.     (6)

As τ → ½, ∂a/∂β at β = 0 is (q − ⅔)(q + ½)/c_s. We have this to 10⁻⁶ at eleven q but have not
derived it. So for q > ⅔ the wide-gap threshold is β_c ≈ (τ − ½)H/((q − ⅔)(q + ½)), lowered
somewhat by the convexity of a in β. For q < ⅔ the lag damps the fundamental, which is why
q = 0.6 crosses through another mode. Solved with the full a(β), (6) predicts the exact threshold
to 1.3–1.8% at width 24, 0.3–0.5% at 48 and 0.1% at 96 (q = 0.9 and 0.99, τ = 0.501 and
0.505). These predictions were recorded before the runs. The threshold grows with the gap, so
the narrowest gaps set the limit. The last cap of (3), with coefficient 8, keeps the default at
least a factor 1.68 below every threshold of the table.

*Modes along the wall.* An exact D2Q9 map at wavenumber k along the wall shows one more branch,
a mode bound to a single wall near k = π/3. Its threshold is the same at widths 24, 48 and 96:
0.683 at q = 0.9, τ = 0.505. So the thresholds of wide gaps stop growing near there, still 13
times the default. At that q and τ the k = 0 fundamental crosses first up to width 48, and the
wall mode crosses first at width 96.

**Check.** With the default (3), every rest case is damped in the channel at widths 2, 3, 4,
6, 8, 12 and 24, τ = 0.5001–0.52 and q = 0.55–0.999, and in flat, corner and four-sided boxes and
the 8-cell channel at τ = 0.505–32 and q = 0.001–0.999. Over every k = πj/24 along the wall at
widths 2, 3, 4, 5, 6, 8, 12 and 24, τ = 0.5001–32 and q = 0.001–0.999, 2 of 52,000 cases grow. Both are in the 3-cell gap at
τ = 32, with q = 0.001 and 0.005, at λ ≈ ±i and k ≈ π/3. Plain CLI grows there too, at every Λ
(+3.9·10⁻³ per step at q = 0.001, τ = 100, Λ = 3/16; +5.3·10⁻³ with the lag), while Bouzidi and
MGLI are damped. The price of (3) is a weak lag near q = 1: the slowest period-2 decay is at
q = 0.999 in the 24-cell gap, 3 to 9 times slower than Bouzidi's at τ = 0.505–0.52. It is damped
where plain CLI is neutral.

# 5. Steady flow and porous media

**Accuracy.** On the annulus of §3 at τ = 0.8 and Re = 5 the damped rule converges at second
order, with L2 errors 4.37·10⁻², 2.01·10⁻², 3.20·10⁻³, 7.42·10⁻⁴ and 2.13·10⁻⁴ at N = 32 to 512
(order 1.95 over N = 128–512). It reaches a residual of 10⁻¹¹ in 20,480 steps at N = 128 and
converges at τ = 2, where plain CLI, with the same steady solution, diverges. At N = 128, sweeping
τ from 0.52 to 2 at fixed Re:

| Wall rule | L2 error over τ = 0.52–2 |
| --- | --- |
| Bouzidi, TRT | 1.49e-3 to 7.25e-3 |
| Bouzidi, regularized BGK [@Latt2006] | 2.24e-3 to 1.96e-2 |
| damped CLI, TRT | 3.14e-3 to 3.31e-3 |

The remaining CLI spread grows with u_max (0.075 at τ = 2): over τ = 0.51–0.8, where
u_max ≤ 0.015, it is 3.199·10⁻³ to 3.212·10⁻³. With the inner wall rotating (circular Couette
flow, exact solution u_θ = Ar + B/r, Re = 5), the damped rule's error at N = 128 stays within
3.30·10⁻⁴ to 3.70·10⁻⁴ from τ = 0.51 to 1, while Bouzidi's ranges from 2.97·10⁻⁴ to 8.55·10⁻⁴.

**A random disk bed.** A periodic bed of 16 random, non-overlapping disks at porosity φ = 0.5
(minimum gap r/4, diameter d = 25.5 cells on a 128² grid) is driven from rest by a ramped body
force at τ = 0.52. Re = u_s d/ν, with u_s the superficial speed. Two residuals are monitored: the
relative velocity change over 200 steps, R₂₀₀, which an even interval makes blind to a period-2
mode except through its growth, and the one-step change S. Arnoldi about the damped-CLI steady
state, which is CLI's, gives the plain-CLI growth rate σ:

| Re | 1.0 | 4.9 | 7.7 | 11.2 | 15.3 | 19.1 | 24.7 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Arnoldi σ | 2.5e-7 | 4.7e-6\* | 1.06e-5\* | 2.26e-5\* | 4.54e-5\* | 7.47e-5\* | 1.33e-4 |
| late growth of S | decays | 3.58e-6 | 9.07e-6 | 2.17e-5 | 4.53e-5 | 7.60e-5 | 1.33e-4 |
| S at the end | 1.0e-10 | 6.3e-8 | 6.9e-3 | 2.0 | 2.0 | 2.0 | 2.0 |
| outcome | converged | S fails | S fails | k ÷ 12 | k ÷ 25 | lost | diverges |

\* Log-log interpolated between Arnoldi points at Re = 1, 9.5, 24.7 and 31.2.

The late growth of S runs at 0.77–1.02 of σ, so the staggered mode is the whole failure. R₂₀₀
still reaches 10⁻¹⁰ up to Re = 19.1, after 58,000–80,000 steps; S does not from Re = 4.9 on, and
from Re = 11 the mode saturates within 2·10⁶ steps and the permeability comes out 12 to 25 times
too small. The rate alone does not predict where R₂₀₀ fails: that also depends on the amplitude
at which the mode is seeded, about 10⁻¹⁰ here by back-extrapolation, far below the transients of the ramp. At Re = 0.1,
plain CLI fails the one-step test at six of seven τ between 0.51 and 2 (φ = 0.5), and at τ = 0.8
it grows already at Re = 1 (σ = 8.9·10⁻⁶). The damped rule meets both tests at every point. So
the staggered mode is enough to explain the non-convergence that @Ginzburg2023 report at
intermediate Re, and it appears at Re of order 5, below that range.

**Permeability.** At Re = 0.1 and L = 128 the permeability k = νu_s/F varies over τ = 0.51–2 as
follows:

| φ | damped CLI | MGLI | Bouzidi |
| ---: | ---: | --- | ---: |
| 0.5 | 6.2e-5 | as damped CLI, every printed digit | 6.1e-2 |
| 0.7 | 3.3e-4 | as damped CLI | 2.1e-2 |

Where plain CLI converges its k equals damped CLI's to 3·10⁻⁹. At φ = 0.7 damped CLI's k falls
roughly as (τ − ½)², a discretisation error: at L = 256 the change from τ = 0.52 to 2 is 3.9 times
smaller. Over ten resolutions L = 128–512 at τ = 0.8, damped CLI's k is not monotone: it scatters
by about 0.15% (φ = 0.5) around its limit, so no order can be read from it, while Bouzidi's
approaches from above, 1.6% high at L = 128. Richardson extrapolation from L = 256 and 512 gives
3.5925·10⁻³d² and 3.5929·10⁻³d² for the two rules at φ = 0.5, and 3.7308·10⁻²d² for both at 0.7.

# 6. Unsteady flow

The lag changes unsteady solutions at order ∂f/∂t. The 2D-2 benchmark of @Schafer1996, the
periodic wake of a cylinder at Re = 100, measures how much. Runs use TRT in 32-bit floats,
60 convective times of warm-up and 30 measured. The "ripple" is half the second difference of
the lift between consecutive steps, which returns the peak-to-peak swing of a period-2
signal and hardly any of the shedding.

| D | Ū (τ) | walls | C_d,max | C_l,max | St | ripple rms | ripple max |
| ---: | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 20 | 0.06 (0.536) | Bouzidi | 3.3687 | 1.0137 | 0.3002 | 1.8e-5 | 6.2e-5 |
| 20 | 0.06 (0.536) | CLI | 3.3760 | 1.0211 | 0.3002 | 2.6e-5 | 9.2e-5 |
| 20 | 0.06 (0.536) | damped CLI | 3.3758 | 1.0212 | 0.3002 | 1.5e-5 | 4.7e-5 |
| 20 | 0.0075 (0.5045) | Bouzidi | 3.3250 | 0.9855 | 0.2995 | 2.3e-3 | 8.9e-3 |
| 20 | 0.0075 (0.5045) | CLI | 3.3341 | 1.0043 | 0.2995 | 1.8e-2 | 4.3e-2 |
| 20 | 0.0075 (0.5045) | damped CLI | 3.3302 | 0.9878 | 0.2995 | 1.2e-3 | 5.3e-3 |
| 80 | 0.015 (0.536) | Bouzidi | 3.2332 | 0.9853 | 0.3009 | 9.2e-5 | 4.2e-4 |
| 80 | 0.015 (0.536) | damped CLI | 3.2352 | 0.9855 | 0.3009 | 6.4e-5 | 2.9e-4 |

Down to τ = 0.509 damped and plain CLI agree to 0.03% in C_d,max and 0.1% in C_l,max. At
τ = 0.5045 plain CLI carries a period-2 lift ripple of up to 4% of the peak lift, and its rms
grows between the two halves of the record; damped CLI's is flat (1.19·10⁻³ and 1.20·10⁻³) and
below Bouzidi's. At D = 80 both rules are inside the reference band for C_d,max (3.22–3.24) and
St, and C_l,max agrees with the converged finite-element value 0.9859–0.9860 of the benchmark's
FEATFLOW series to 0.05% with damped CLI and 0.07% with Bouzidi.

The same cylinder turning at surface speed Ū (D = 20, τ = 0.518) drives plain CLI's staggered
mode to a lift ripple 700 times damped CLI's, while damped CLI's ripple is the same as for the
fixed cylinder. A
NACA 0012 at 20° incidence, with trailing-edge links at q near 0 and 1, gives damped CLI the
smallest ripple of the five rules tested, and its forces agree with plain CLI and MGLI to 0.01%.

# 7. Comparison with prior remedies

**The full delay** of @Ginzburg2008 [Eq. 5.30] is β = 1 in (2). It satisfies (5) only at q = ½.
In the box at rest over τ = 0.505–4 it has 61 of 144 configurations unstable, and on the annulus
at N = 128 it diverges within 2,048 steps for τ = 0.51–0.6 and settles on a wrong state at τ = 2
(L2 = 0.52); it converges at τ = 0.65–1.4.

**MGULI and MGDLI** [@Ginzburg2008; @Ginzburg2023] use the coefficients of the two Bouzidi
branches, with halfway weight α̂ = 2q and 1/(2q) respectively, and add a local correction
proportional to the non-equilibrium antisymmetric part at the boundary node [@Ginzburg2008,
Eq. 5.5], which needs that node's pre-collision populations. The correction vanishes
at a steady state, so they share CLI's solution; in our runs MGLI (MGULI for q < ½, MGDLI for
q ≥ ½) agrees with damped CLI to four or more digits on the annulus and to all printed digits on
Couette flow and in the disk bed. Their damping at rest is complementary. In a 12-cell channel
at τ = 0.8 the period-2 rate per step is:

| q | 0.1 | 0.3 | 0.5 | 0.7 | 0.9 |
| --- | ---: | ---: | ---: | ---: | ---: |
| MGULI | −3.52e-2 | −2.90e-2 | 0 | +0.125 | +0.279 |
| MGDLI | +1.51 | +0.325 | 0 | −2.23e-2 | −2.62e-2 |
| damped CLI | −2.74e-2 | −2.33e-2 | −2.09e-2 | −1.95e-2 | −1.03e-2 |

Each corrected branch is unstable on the wrong side of q = ½, so the switch is essential, and at
q = ½ both reduce to halfway bounce-back and leave the staggered mode exactly neutral at every τ
from 0.505 to 8. Damped CLI needs no switch and damps the mode at q = ½, where both
corrected rules leave it neutral; it is weakest near
q → 0 and q → 1, where (3) reduces the lag. With flow on the annulus MGLI, damped CLI and Bouzidi
all have negative Lyapunov exponents at N = 64 and 128, Re = 5 and 20, τ = 0.505 and 0.8. MGLI
stores the pre-collision populations of boundary nodes; damped CLI stores one value per wall
link. Both run within the run-to-run spread of plain CLI on 2D-2.

The LI+ neighbour lag of @Ginzburg2023, applied to CLI, damps the staggered mode for q > ½ but
makes it grow for q < ½ (+0.10 to +0.21 per step at q = 0.1) at every τ tried.

# 8. Limitations

The mechanism of §3 is a perturbation series, checked against exact spectra at N = 16 and in
one channel; it is not a closed form. What makes M₁ vanish in the annulus, beyond its mirror, is
not known, and the dependence of the coefficient on the grid's cut fractions is measured, not
modelled. The bound (5) is exact for a flat wall at rest; the viscous limit of §4.2 rests on
(6), whose slope ∂a/∂β is fitted, not derived, and the coefficient 8 is set from channel
thresholds at widths 2–24. With flow on curved walls both are checked by spectra at N ≤ 24, by
Arnoldi at N ≤ 128 and by Lyapunov exponents, of which only the sign is claimed. Near q = 1 the
lag is weak by construction, and a 3-cell gap with q ≲ 0.01 at τ ≥ 16 grows with or without it.
The onset Re of non-convergence in the disk bed depends on the seed amplitude as well as the
rate, and our prediction from the rate alone missed it. The bed is one realisation of 16 disks,
and its resolution error is a scatter of about 0.15% with no measurable order. All flows are
two-dimensional, D2Q9, TRT at Λ = 3/16 (with Λ-independence of the rate checked for 1/12 to 1).
In D3Q19 only rest states are checked: the flat channel reproduces the threshold of (5)
(q_c = 0.07134 at τ = 1000, β = ¼), and a narrow channel between oblique planes is damped with
the default (3) at τ = 0.505–32 and grows with β = ¼ at τ = 1000 only when a link has q < 1/14.
For prior partial lags of the halfway term we read @Ginzburg2008, @Ginzburg2008b, @Ginzburg2023,
@Silva2022 and the report version of @Ginzburg2003 in full, and ran keyword searches. Every halfway-term
delay in them is the full one, β = 1, and every partial blend of time levels acts on the
neighbour term. A search of the 547 works that OpenAlex lists as citing @Ginzburg2008, by title,
abstract and indexed full text, found no partial lag either. We have not read @Cornubert1991,
@dHumieres2009 or @Khirevich2015.

# 9. Reproducibility

The solver, the tests and every study above are in the `navier-stokes` repository: `src/lbm.rs`
for the wall rules; `src/mms.rs`, `src/spectrum.rs`, `src/arnoldi.rs` and `src/perturb.rs` for
§3; `src/stability.rs` and `src/gapmodes.rs` for §4; `src/porous.rs` and `examples/wp4_porous.rs`
for the disk bed; `src/benchmark.rs` for §6. An independent reference in `paper/reference/`,
Python standard library only and written from Eqs. (1)–(3), reproduces the threshold of §4.1
(0.07132 against 0.0713), the β_c of §4.2 at q = 0.9, τ = 0.505 (0.09350 against 0.0935), and
the four annulus rates of §3 to 0.2% or better. It also runs the D3Q19 rest checks of §8. The
spectra need the 64-bit build (`cargo build --release --no-default-features --features f64`).
Each table in `docs/verification.md` §8 ends with the commands that produce it, and
`paper/predictions.md` records which results were predicted before they were measured; for
example:

```bash
target/f64/release/nsim study mms --n 32,64,128,256 --walls cli-damped --collision trt --tau 0.8 --re 5 -o out/mms
target/f64/release/examples/wp1_shift 16 0.8 0.5
for w in 2 3 4 6 8 12 24; do target/f64/release/nsim study spectrum --walls cli-damped --collision trt --tau 0.5001,0.501,0.502,0.505,0.51,0.52 --q 0.55,0.6,0.7,0.8,0.9,0.95,0.99,0.999 --sides channel --box $w; done
NSIM_2D2_RIPPLE=1 nsim study cylinder-2d2 --d 20 --walls cli-damped --collision trt --u 0.0075 -o out/2d2
```

`NSIM_CLI_LAG`, `NSIM_CLI_LAG_SLOPE`, `NSIM_CLI_LAG_TOP` and `NSIM_CLI_LAG_VISC` override β and
the three caps of (3). The tests `damped_cli_gap_modes_stay_damped_near_half`,
`mgli_family_has_cli_steady_state` and `rotating_wall_couette_flow` check the main claims.

# Use of AI tools

Claude (Anthropic), used through Claude Code, assisted with writing the solver, the analysis
scripts, the tests, the literature search and the text of this paper.

# References
