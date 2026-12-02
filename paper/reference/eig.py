"""Eigenvalues of a dense complex matrix: Householder reduction to Hessenberg form, then the
shifted QR algorithm with Givens rotations, Wilkinson shifts and deflation. Standard library
only. Eigenvalues only, so each QR sweep works on the active diagonal block alone."""

import cmath
import math

EPS = 2.220446049250313e-16


def hessenberg(a):
    """Reduce the square matrix `a` (list of lists, complex) to upper Hessenberg form in place."""
    n = len(a)
    for k in range(n - 2):
        x = [a[i][k] for i in range(k + 1, n)]
        alpha = math.sqrt(sum(abs(z) ** 2 for z in x))
        if alpha == 0.0:
            continue
        x0 = x[0]
        phase = x0 / abs(x0) if x0 != 0 else 1.0
        v = x[:]
        v[0] += phase * alpha
        vn2 = sum(abs(z) ** 2 for z in v)
        if vn2 == 0.0:
            continue
        s = 2.0 / vn2
        vc = [z.conjugate() for z in v]
        # rows k+1..n-1: A <- A - s v (v* A)
        for j in range(k, n):
            t = 0j
            for i in range(len(v)):
                t += vc[i] * a[k + 1 + i][j]
            if t != 0:
                t *= s
                for i in range(len(v)):
                    a[k + 1 + i][j] -= v[i] * t
        # columns k+1..n-1: A <- A - s (A v) v*
        for r in range(n):
            row = a[r]
            t = 0j
            for i in range(len(v)):
                t += row[k + 1 + i] * v[i]
            if t != 0:
                t *= s
                for i in range(len(v)):
                    row[k + 1 + i] -= t * vc[i]
        for i in range(k + 2, n):
            a[i][k] = 0j
    return a


def _shift(h, hi, it):
    a, b = h[hi - 1][hi - 1], h[hi - 1][hi]
    c, d = h[hi][hi - 1], h[hi][hi]
    if it % 11 == 10:  # exceptional shift
        return d + 0.75 * abs(c) + 0.3j * abs(c)
    disc = cmath.sqrt(0.25 * (a - d) ** 2 + b * c)
    m1, m2 = 0.5 * (a + d) + disc, 0.5 * (a + d) - disc
    return m1 if abs(m1 - d) < abs(m2 - d) else m2


def hqr(h):
    """Eigenvalues of an upper Hessenberg matrix (modified in place)."""
    n = len(h)
    out = []
    hi = n - 1
    it = 0
    # Absolute floor for deflation: entries at round-off of the whole matrix count as zero, so
    # clusters of eigenvalues at 0 (where the relative test never fires) deflate too.
    floor = EPS * max((abs(z) for row in h for z in row), default=0.0)
    while hi >= 0:
        if hi == 0:
            out.append(h[0][0])
            break
        lo = hi
        while lo > 0:
            s = abs(h[lo][lo]) + abs(h[lo - 1][lo - 1])
            if s == 0.0:
                s = 1.0
            if abs(h[lo][lo - 1]) <= max(EPS * s, floor):
                h[lo][lo - 1] = 0j
                break
            lo -= 1
        if lo == hi:
            out.append(h[hi][hi])
            hi -= 1
            it = 0
            continue
        it += 1
        if it > 60 * n:
            raise RuntimeError("QR did not converge")
        mu = _shift(h, hi, it)
        for i in range(lo, hi + 1):
            h[i][i] -= mu
        rots = []
        for k in range(lo, hi):
            a, b = h[k][k], h[k + 1][k]
            r = math.sqrt(abs(a) ** 2 + abs(b) ** 2)
            if r == 0.0:
                c, s = 1.0 + 0j, 0j
            else:
                c, s = a / r, b / r
            cc, sc = c.conjugate(), s.conjugate()
            rk, rk1 = h[k], h[k + 1]
            for j in range(k, hi + 1):
                x, y = rk[j], rk1[j]
                rk[j] = cc * x + sc * y
                rk1[j] = -s * x + c * y
            rots.append((c, s))
        for idx, k in enumerate(range(lo, hi)):
            c, s = rots[idx]
            cc, sc = c.conjugate(), s.conjugate()
            for r in range(lo, min(k + 2, hi) + 1):
                row = h[r]
                x, y = row[k], row[k + 1]
                row[k] = x * c + y * s
                row[k + 1] = -x * sc + y * cc
        for i in range(lo, hi + 1):
            h[i][i] += mu
    return out


def eigvals(a):
    """Eigenvalues of a square matrix given as a list of lists. The input is copied."""
    m = [[complex(z) for z in row] for row in a]
    return hqr(hessenberg(m))


if __name__ == "__main__":
    import random

    random.seed(3)
    # Known spectrum: A = S D S^-1 is awkward without a solver, so check trace, determinant-free
    # invariants and a companion matrix instead.
    roots = [complex(random.uniform(-1, 1), random.uniform(-1, 1)) for _ in range(12)]
    coef = [1 + 0j]
    for r in roots:
        coef = [c - r * p for c, p in zip(coef + [0j], [0j] + coef)]
    n = len(roots)
    comp = [[0j] * n for _ in range(n)]
    for i in range(1, n):
        comp[i][i - 1] = 1 + 0j
    for i in range(n):
        comp[i][n - 1] = -coef[n - i]
    e = eigvals(comp)
    err = max(min(abs(x - r) for x in e) for r in roots)
    print(f"companion of 12 random roots: max root error {err:.2e}")
    b = [[random.gauss(0, 1) for _ in range(40)] for _ in range(40)]
    e = eigvals(b)
    tr = sum(b[i][i] for i in range(40))
    print(f"40x40 random: |sum(eig) - trace| = {abs(sum(e) - tr):.2e}, count {len(e)}")
