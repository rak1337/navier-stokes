# Reference code for WP5

This is an independent check of the paper's three main numerical claims, written from the
paper's Eqs. (1)–(3), not ported from `src/lbm.rs`. It uses the Python 3 standard library only,
so it installs nothing.

| File | What it is |
| --- | --- |
| `eig.py` | Eigenvalues of a dense complex matrix: Householder to Hessenberg, then shifted QR. `python3 eig.py` self-tests it. |
| `lbm.py` | D2Q9 and D3Q19 TRT with Guo forcing (2D). Wall links use CLI with an optional lag β on the halfway term, Eq. (2). Domains are flat or oblique channels with Bloch wavenumbers along the walls. |
| `checks.py` | The rest-state checks: `bound`, `bound3d`, `betac`, `oblique`. |
| `annulus.py` | The staggered mode of plain CLI about the steady annulus flow of §3, by Arnoldi on (I − J)/2. |

Only the problem definitions were taken from the solver: the geometry, Re, the forcing, link
fractions found by bisection between cell centres, the fallback to halfway bounce-back when
x_f + c_i is solid, and a mass correction every 8 steps.

Run from this directory. The times are from an Apple M4 Mac mini; the 3D checks take
minutes.

```bash
python3 checks.py bound      # W5.1, 7 s
python3 checks.py betac      # W5.2, 5 s
python3 annulus.py 16 0.8 0.5 1 2 4   # W5.3, 15 s per Re
python3 checks.py bound3d    # W5.4
python3 checks.py oblique    # W5.5
```

Output from the scored runs is in `out/wp5/` (generated, not source).

The predictions these runs were scored against are in `paper/predictions.md`, under WP5.
