"""WP5 checks at rest. python3 -I checks.py <check>

bound    W5.1: smallest stable q, D2Q9 12-cell flat channel, tau = 1000, fixed beta = 1/4
bound3d  W5.4: the same in D3Q19
betac    W5.2: smallest growing fixed beta, q = 0.9, tau = 0.505, modes uniform along the wall
oblique  W5.5: D3Q19 channel between oblique planes, default lag and fixed beta = 1/4
"""

import math
import sys

import lbm

GROW = 1e-9  # |lambda| - 1 above this counts as growth


def rate(dom):
    return abs(lbm.lead(lbm.spectrum(dom))) - 1


def grows_flat(lat, width, q, tau, lag, ks):
    """Largest |lambda| - 1 over the Bloch wavenumbers ks along the wall (and kz = 0, pi in 3D)."""
    worst = -1.0
    kzs = (0.0, math.pi) if lat.dim == 3 else (0.0,)
    for k in ks:
        for kz in kzs:
            d = lbm.flat_channel(lat, width, q, tau, k=k, lag=lag, kz=kz)
            e = lbm.spectrum(d)
            worst = max(worst, abs(lbm.lead(e, drop_mass=(k == 0 and kz == 0))) - 1)
    return worst


def bisect(f, lo, hi, tol):
    """f(lo) and f(hi) differ in sign; returns the bracket."""
    flo = f(lo) > GROW
    while hi - lo > tol:
        m = 0.5 * (lo + hi)
        if (f(m) > GROW) == flo:
            lo = m
        else:
            hi = m
    return lo, hi


def bound(lat):
    ks = (0.0, 2 * math.pi / 3)
    f = lambda q: grows_flat(lat, 12, q, 1000.0, lbm.fixed_lag(0.25), ks)
    for q in (0.05, 0.0712, 0.0714, 0.1, 0.3):
        print(f"  q = {q}: max |lambda| - 1 = {f(q):+.3e}", flush=True)
    lo, hi = bisect(f, 0.06, 0.08, 2e-6)
    print(f"  smallest stable q in [{lo:.6f}, {hi:.6f}]; bound (5): {bound5(0.25):.6f}")


def bound5(beta):
    # beta = 4q/(1 + 2q)  =>  q = beta/(4 - 2 beta)
    return beta / (4 - 2 * beta)


def betac():
    lat = lbm.d2q9()
    q, tau = 0.9, 0.505
    best = None
    for width in (2, 3, 4, 5, 6, 8):
        f = lambda b: grows_flat(lat, width, q, tau, lbm.fixed_lag(b), (0.0,))
        if f(1.0) <= GROW:
            print(f"  width {width}: no growth up to beta = 1")
            continue
        lo, hi = bisect(f, 0.0, 1.0, 1e-6)
        print(f"  width {width}: beta_c in [{lo:.6f}, {hi:.6f}]", flush=True)
        if best is None or hi < best[1]:
            best = (width, hi)
    print(f"  minimum over widths 2-8: {best[1]:.5f} at width {best[0]}")
    b = best[1]
    for width in (12, 16, 24):
        r = grows_flat(lat, width, q, tau, lbm.fixed_lag(b * 1.005), (0.0,))
        print(f"  width {width} at 1.005 x that beta: max |lambda| - 1 = {r:+.3e}", flush=True)


def oblique():
    lat = lbm.d3q19()
    cases = [(0.03, 5.0), (0.2, 5.0), (0.45, 5.0), (0.7, 5.25)]
    for off, h in cases:
        d = lbm.oblique_channel(lat, off, h, 1.0)
        qs = sorted(l[2] for l in d.links)
        print(f"  offset {off}, height {h}: {d.n} cells, {len(d.links)} links, q from {qs[0]:.4f} to {qs[-1]:.4f}", flush=True)
        for tau in (0.505, 0.8, 2.0, 32.0):
            worst = -1.0
            for kz in (0.0, math.pi):
                for kt in (0.0, math.pi):
                    dd = lbm.oblique_channel(lat, off, h, tau, kz=kz, kt=kt, lag=lbm.default_lag)
                    worst = max(worst, abs(lbm.lead(lbm.spectrum(dd), drop_mass=(kz == 0 and kt == 0))) - 1)
            print(f"    default lag, tau = {tau}: max |lambda| - 1 = {worst:+.3e}", flush=True)
        worst = -1.0
        for kz in (0.0, math.pi):
            for kt in (0.0, math.pi):
                dd = lbm.oblique_channel(lat, off, h, 1000.0, kz=kz, kt=kt, lag=lbm.fixed_lag(0.25))
                worst = max(worst, abs(lbm.lead(lbm.spectrum(dd), drop_mass=(kz == 0 and kt == 0))) - 1)
        print(f"    fixed beta = 1/4, tau = 1000: max |lambda| - 1 = {worst:+.3e}", flush=True)


if __name__ == "__main__":
    which = sys.argv[1]
    print(which, flush=True)
    if which == "bound":
        bound(lbm.d2q9())
    elif which == "bound3d":
        bound(lbm.d3q19())
    elif which == "betac":
        betac()
    elif which == "oblique":
        oblique()
