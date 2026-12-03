# Research plan: from a working wall fix to a publishable result

Target: a methods paper in J. Comput. Phys., Computers & Fluids or Phys. Rev. E on the damped
CLI wall (`paper/paper.md`). The current draft is a fix plus measurements. A referee would stop
at two admissions in its §8: the prior art is unread, and the growth and the viscous cap are
measured, not explained. This plan closes those two gaps, adds one application that the CLI
community cares about, and makes the paper shorter, not longer.

**The claim the paper should be able to make:** with flow, the neutral staggered mode of CLI
grows at second order in u, through the variation of the cut fraction along the wall, at a rate
we predict. A partial lag on the halfway term removes it, within two stability limits we derive
(free streaming, and viscous damping of sound in a narrow gap). This makes CLI's τ-independent
steady solutions reachable in porous media where plain CLI does not converge.

Every work package below states its prediction **before** it is measured. Commit the prediction
to `paper/predictions.md` first, so the git timestamp shows it came first. A miss is a result,
not something to tune away (AGENTS.md: no loosened tolerances).

## WP0. Novelty gate (do first; everything else depends on it)

**Raw material.** Read in full, not the abstracts or Ginzburg 2023's summary of them:
- Ginzburg & d'Humières, PRE 68, 066614 (2003), the multireflection and CLI paper.
- Ginzburg, Verhaeghe & d'Humières, CiCP 3:427 (2008), every section, with §5.4 and Eq. 5.30
  (the full delay) read line by line, plus its companion CiCP 3:519.
- d'Humières & Ginzburg, Comput. Math. Appl. 58:823 (2009), on the magic parameter.
- `paper/refs/ginzburg2023.pdf` and `paper/refs/silva2022.pdf`, read for what they derive.
- Forward citations of the 2008 paper (Google Scholar "cited by"), searched for "delay",
  "time-lagged", "relaxed bounce-back" and "staggered".

The 2003 and 2008 papers are behind paywalls: you fetch them through your library access, and
they go in `paper/refs/`.

**Method.** For each source, write down every boundary rule that uses a previous time step, in
the notation of Eq. (2) of the draft, and whether it is a fixed blend 0 < β < 1 of the halfway
term.

**Decision.** If a partial halfway lag already appears, the paper's contribution becomes the
theory (WP1, WP2) explaining a known fix, and the title and abstract change. If not, the
novelty claim in §1 gets a sentence naming exactly what was checked.

## WP3. A spectrum tool that reaches N = 64–128 (needed by WP1 and WP4)

The current `spectrum::jacobian` builds a dense finite-difference Jacobian with one pair of
steps per unknown, which stops at N ≈ 24 (the 1,116 unknowns at N = 16 are already 1.2M
entries). The paper's large-N claims rest only on the sign of Lyapunov exponents.

**Method.** A matrix-free Arnoldi in a new `src/arnoldi.rs`. The product J·v is the central
difference (step(x + hv) − step(x − hv))/2h, exact to about 1e-12 because the step is at most
quadratic in f. To isolate the staggered branch, run Arnoldi on the filter P = (I − J)/2. It
maps λ ≈ −1 to ≈ 1, the mass and slow viscous modes near +1 to ≈ 0, and every |λ| < 1 inside
the unit disk, so the staggered mode is P's dominant eigenvalue. Use modified Gram–Schmidt and
a restart length of about 60, with the small Hessenberg eigenproblem solved by the existing
`linalg::eigenvalues`. Add inverse iteration on J + I in `linalg.rs` for left and right
eigenvectors at N ≤ 24, which WP1 needs. No new dependencies.

**Checks.** (a) At N = 16 it reproduces the dense spectrum's staggered eigenvalue to 1e-10.
(b) At N = 64, τ = 0.8, Re = 5 it gives a plain-CLI rate of +5.7e-6 per step, the Lyapunov
exponent already measured by a different method. A mismatch beyond 10% means one of the two
is wrong.

## WP1. Why the mode grows with flow

**Raw material.** The Jacobian and its left and right eigenvectors at rest and at three flow
amplitudes on the N = 16 annulus, from WP3.

**Method.** Because the step is quadratic in f and the base state is analytic in the amplitude
A, J(A) = J₀ + A J₁ + A² J₂ + O(A³). Fit J₁ and J₂ from Jacobians at A = 0, ±a, ±2a. For −a,
reverse the prescribed field. Its forcing is a different but equally exact manufactured
problem, since only the viscous part of F changes sign.
- First check the multiplicity of λ = −1 in J₀, both algebraic and geometric (the rank of
  J₀ + I by pivoted LU). If m > 1, use degenerate perturbation theory: the shifts are the
  eigenvalues of the m × m matrix L(J₂ + J₁ S J₁)R, where S is the reduced resolvent on the
  complement and R, L hold the right and left basis vectors.
- If simple, λ₂ = ⟨l|J₂|r⟩ + Σ_k ⟨l|J₁|r_k⟩⟨l_k|J₁|r⟩/(−1 − λ_k), truncated where the
  remainder is below 1% (monitor the partial sums).
- Show the first-order shift ⟨l|J₁|r⟩ vanishes, and name the symmetry that kills it (expected:
  the staggered mode is odd under the combined time reversal and u → −u).
- Split λ₂ into contributions from individual wall links, then regress them on the local cut
  fraction q and its change dq along the boundary.

**Predictions** (commit before measuring):
1. ⟨l|J₁|r⟩ = 0 to roundoff.
2. λ₂·u² matches the measured rates 3.16e-6, 1.26e-5, 4.99e-5 and 1.94e-4 at Re = 0.5–4 within
   5%.
3. The growth comes from the variation of q along the wall, not from curvature. Test this
   with a flat wall at an irrational slope, where q varies but the wall is straight. The
   hypothesis predicts growth. A circle with q held constant cannot be built, so the tilted
   flat wall is the discriminating case. The existing flat channel (constant q, no growth) is
   the control.

If prediction 3 fails and the tilted flat wall stays neutral, the mechanism is curvature, and
the paper says that instead.

## WP2. Deriving the viscous cap

(Superseded by the WP2 results in predictions.md: the fresh minimum is 11.2 for q ≥ 0.7, and
the default sits at least a factor 1.68 below every threshold.) The draft's cap
8(τ − ½)/(2q − 1) is set a factor 1.45 below a measured minimum of 11.6 over
widths 2–24. If the true coefficient falls with the gap width, the default fails on wide gaps,
and the paper does not yet know whether it does.

**Method.** Normal-mode (Godunov–Ryabenkii / GKS) analysis of the channel `spectrum::channel_lbm`
builds: TRT D2Q9 between two flat walls at cut fraction q, uniform along the wall (k = 0).
For a given λ, the bulk admits solutions zˣ, with z the roots of det(λI − T(z)) = 0 for the
one-step transfer T. Write the general solution as a combination of these, and impose
Eq. (2) at both walls, including the β/λ lag term. The modes are the zeros of the resulting
boundary determinant D(λ; τ, q, β, H). Solve D = 0 by Newton iteration from the exact
channel spectra, in a new `src/gapmodes.rs` in f64. Then expand for ε = τ − ½ → 0 and q → 1,
for the sound mode with arg λ ≈ ±π c_s/H, to get β_c = C(H)·ε/(2q − 1) in closed form.

**Checks and predictions.**
- Internal: D = 0 reproduces the dense-spectrum eigenvalues at widths 2–24 to 1e-10.
- The derived C(H) reproduces the measured table in §4.2 of the draft, including its minimum
  of 11.6.
- **Prediction that can break the default:** C(H) at widths 48 and 96, and its limit as
  H → ∞, written down before running the WP3 tool on those channels. If inf C(H) < 8, the
  default (3) is wrong for wide gaps, and the paper replaces 8 with the derived bound.

## WP4. The application: porous media at moderate Reynolds number

CLI is used because its permeability does not depend on τ at fixed Λ. Ginzburg et al. (2023)
note that CLI "may not converge" at intermediate Reynolds numbers. Show that this is the
staggered mode, and that damped CLI fixes it.

**Method.** A new study, `nsim study porous` in `src/study.rs`: a periodic box of seeded random,
non-overlapping disks at porosity 0.5 and 0.7, driven by a body force that ramps up from rest.
Permeability k = ν⟨u⟩/F. Pore Reynolds number from 0.1 to the onset of unsteadiness, with
lattice speed ≤ 0.1. For plain CLI, damped CLI, MGLI and Bouzidi, report:
- whether the residual reaches 1e-10;
- the spread of k over τ = 0.51–2 at Λ = 3/16;
- observed order and a Richardson-extrapolated k over three resolutions;
- the WP3 staggered rate, with the predicted onset Re where it overtakes the decay of the
  slowest steady-flow transient.

**Prediction.** Plain CLI stops converging above a pore Re that the WP1 rate predicts within
a factor of 2, and damped CLI's k spread over τ is at least 10× smaller than Bouzidi's.
**Kill criterion:** if plain CLI converges at every practical pore Re, this becomes one
paragraph and the paper is a stability paper.

## WP5. An independent check, and the 3D answer

A short reference code in Python (NumPy, SciPy, SymPy, mpmath), written from the paper's
equations, not from `lbm.rs`, in `paper/reference/`. It implements D2Q9 and D3Q19 TRT channels
with CLI and damped CLI walls, and must reproduce:
- the bound (5) at τ = 1000;
- one β_c point from §4.2;
- the u² growth rate on the N = 16 annulus in D2Q9.

The D3Q19 runs (a flat channel and a plane wall cutting the lattice obliquely, at rest)
check that bound (5), which is a per-link argument, holds in 3D. They replace the "2D only"
limitation with a tested statement, without building a 3D solver.

Python here has none of these packages. Installing them in a project venv
(`python3 -m venv paper/reference/.venv`) downloads from PyPI, so it needs your OK.

## WP6. Rewrite the paper around the result

New order: 1 introduction and novelty (WP0); 2 scheme; 3 mechanism (WP1, with the Arnoldi
check); 4 stability limits (free streaming as now, viscous derived in WP2); 5 porous media
(WP4); 6 unsteady flow, cut to the 2D-2 table; 7 comparison, cut to one MGULI/MGDLI/damped
table; 8 limitations; 9 reproducibility. About 12 pages. The JOSS paper stays separate.

## Leave out

The race car, ground effect, studio, audio, palette and GPU. The drag error model (a possible
second paper). The rotating cylinder and aerofoil (one sentence each in §6). The case counts of
the box scans (one summary sentence plus the repository table). The LI+ neighbour lag (one
sentence). Full 3D flows.

## What decides whether it is right

- The predictions in `paper/predictions.md`, each marked hit or miss against the run that
  tested it, with the miss explained or the claim withdrawn.
- WP5's reference code agreeing with `nsim` on the four quantities above.
- Peer review. Before submitting, you could email Irina Ginzburg to ask whether the lag is
  known, and post an arXiv preprint. Both are your call.

## Order and risk

WP0, then WP3, then WP1, WP2 and WP4 in parallel (they touch different files), then WP5, then
WP6. The weakest links, in order:
1. WP0 finds the lag already published.
2. WP1 gives only a mode sum, not a closed form.
3. WP2's asymptotics need more terms than expected near q = 1.
4. WP4's kill criterion triggers.

None of these is fatal on its own. WP0 together with WP4 failing would leave a short note,
not a paper.
