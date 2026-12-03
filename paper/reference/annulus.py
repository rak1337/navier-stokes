"""W5.3: the staggered mode of plain CLI about a steady flow in the annulus of paper section 3.

python3 annulus.py <N> <tau> <Re> [<Re> ...]

The annulus r1 = 0.17N <= r <= r2 = 0.43N is centred in an N x N periodic box. The flow is
psi = A s^2 (1 - s)^2 (1 + cos(2 theta)/2 + 0.3 sin(theta)), s = (r - r1)/(r2 - r1), with
u = d psi/dy, v = -d psi/dx, and the body force F = (u.grad)u - nu lap u (rho = 1) makes it exact.
Re = u_max (r2 - r1)/nu, with u_max the peak speed of the continuous field.

The base state is the steady state of the damped rule (default lag, Eq. 3), with the initial
mass restored every 8 steps. Damped CLI and plain CLI share it. The step of plain CLI is then
linearised by central differences, J v = (S(x + hv) - S(x - hv))/2h, and Arnoldi on
P = (I - J)/2 finds its eigenvalue nearest 1, which is the period-2 branch of J."""

import cmath
import math
import random
import sys
import time

import eig
import lbm

R1, R2 = 0.17, 0.43
CORRECT = 8


# ------------------------------------------------------------ the manufactured field


def make_field(n):
    c = 0.5 * n
    g = (R2 - R1) * n
    a1 = R1 * n / g

    def psi(x, y):  # scaled coordinates, xi = (x - c)/g
        r = math.hypot(x, y)
        s = r - a1
        th = math.atan2(y, x)
        return s * s * (1 - s) ** 2 * (1 + 0.5 * math.cos(2 * th) + 0.3 * math.sin(th))

    h = 1e-3

    def d6(f, x):  # sixth-order central first derivative
        return (-f(x - 3 * h) + 9 * f(x - 2 * h) - 45 * f(x - h) + 45 * f(x + h) - 9 * f(x + 2 * h) + f(x + 3 * h)) / (60 * h)

    def vel(x, y):
        return (d6(lambda t: psi(x, t), y), -d6(lambda t: psi(t, y), x))

    hh = 5e-3

    def dd(f, x):  # fourth-order first and second derivatives of a velocity component
        fm2, fm1, f0, fp1, fp2 = f(x - 2 * hh), f(x - hh), f(x), f(x + hh), f(x + 2 * hh)
        d1 = (fm2 - 8 * fm1 + 8 * fp1 - fp2) / (12 * hh)
        d2 = (-fm2 + 16 * fm1 - 30 * f0 + 16 * fp1 - fp2) / (12 * hh * hh)
        return d1, d2

    def adv_lap(x, y):
        u = vel(x, y)
        adv, lap = [0.0, 0.0], [0.0, 0.0]
        for k in range(2):
            ux, uxx = dd(lambda t: vel(t, y)[k], x)
            uy, uyy = dd(lambda t: vel(x, t)[k], y)
            adv[k] = u[0] * ux + u[1] * uy
            lap[k] = uxx + uyy
        return u, adv, lap

    # peak speed of the unit-amplitude field: coarse polar sample, then local refinement
    best = (0.0, 0.0, 0.0)
    for i in range(720):
        th = 2 * math.pi * i / 720
        for j in range(101):
            r = a1 + j / 100
            v = math.hypot(*vel(r * math.cos(th), r * math.sin(th)))
            if v > best[0]:
                best = (v, r, th)
    _, r0, t0 = best
    dr, dt = 0.01, 2 * math.pi / 720
    for _ in range(30):
        cand = []
        for a in (-1, 0, 1):
            for b in (-1, 0, 1):
                r, th = min(max(r0 + a * dr, a1), a1 + 1), t0 + b * dt
                cand.append((math.hypot(*vel(r * math.cos(th), r * math.sin(th))), r, th))
        vbest, r0, t0 = max(cand)
        dr *= 0.6
        dt *= 0.6
    return c, g, vel, adv_lap, vbest


def setup(n, tau, re):
    c, g, vel, adv_lap, vmax = make_field(n)
    nu = (tau - 0.5) / 3
    u_max = re * nu / g
    amp = u_max / vmax
    r1, r2 = R1 * n, R2 * n

    def inside(p):
        r = math.hypot(p[0] - c, p[1] - c)
        return r < r1 or r > r2

    def canon(p):
        return (p[0] % n, p[1] % n), 1.0

    cells = [(x, y) for y in range(n) for x in range(n) if not inside((x + 0.5, y + 0.5))]
    dom = lbm.Domain(lbm.d2q9(), cells, canon, inside, tau, lag=lbm.default_lag)
    exact, force = [], []
    for (x, y) in cells:
        xs, ys = (x + 0.5 - c) / g, (y + 0.5 - c) / g
        u, adv, lap = adv_lap(xs, ys)
        exact.append((amp * u[0], amp * u[1]))
        force.append([amp * amp / g * adv[k] - nu * amp / (g * g) * lap[k] for k in range(2)])
    return dom, exact, force, u_max


def init(dom, exact):
    lat = dom.lat
    s = []
    for (ux, uy) in exact:
        for i in range(lat.q):
            cu = 3 * (lat.c[i][0] * ux + lat.c[i][1] * uy)
            s.append(lat.w[i] * (1 + cu + 0.5 * cu * cu - 1.5 * (ux * ux + uy * uy)))
    for (k, i, *_rest) in dom.links:
        s.append(s[k * lat.q + lat.opp[i]])
    return s


def mass(dom, s):
    return sum(s[: dom.lat.q * dom.n])


def add_mass(dom, s, dm):
    d = dm / dom.n
    Q = dom.lat.q
    for k in range(dom.n):
        for i in range(Q):
            s[k * Q + i] += dom.lat.w[i] * d


def converge(dom, s, force, tol, max_steps, every=200):
    m0 = mass(dom, s)
    prev = dom.velocity(s, force)
    steps = 0
    res = float("inf")
    while steps < max_steps:
        for k in range(every):
            s = dom.step(s, force)
            if (k + 1) % CORRECT == 0:
                add_mass(dom, s, m0 - mass(dom, s))
        steps += every
        cur = dom.velocity(s, force)
        num = sum((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 for a, b in zip(cur, prev))
        den = sum(a[0] ** 2 + a[1] ** 2 for a in cur)
        res = math.sqrt(num / den)
        prev = cur
        if res < tol:
            break
    return s, steps, res, cur


# ------------------------------------------------------------ Arnoldi on P = (I - J)/2


def dot(a, b):
    return sum(x.conjugate() * y for x, y in zip(a, b))


def norm(a):
    return math.sqrt(sum(abs(x) ** 2 for x in a))


def solve(a, b):
    """Complex Gaussian elimination with partial pivoting."""
    n = len(a)
    m = [row[:] + [b[i]] for i, row in enumerate(a)]
    for k in range(n):
        p = max(range(k, n), key=lambda i: abs(m[i][k]))
        m[k], m[p] = m[p], m[k]
        piv = m[k][k]
        if piv == 0:
            piv = m[k][k] = 1e-300
        for i in range(k + 1, n):
            f = m[i][k] / piv
            if f:
                for j in range(k, n + 1):
                    m[i][j] -= f * m[k][j]
    x = [0j] * n
    for i in reversed(range(n)):
        x[i] = (m[i][n] - sum(m[i][j] * x[j] for j in range(i + 1, n))) / m[i][i]
    return x


def ritz_vector(h, theta):
    n = len(h)
    a = [[h[i][j] - (theta if i == j else 0) for j in range(n)] for i in range(n)]
    y = [1.0 + 0j] * n
    for _ in range(3):
        y = solve(a, y)
        nn = norm(y)
        y = [v / nn for v in y]
    return y


def staggered(dom, base, force, m=200, h=1e-5, restarts=3):
    """Arnoldi on P = (I - J)/2. Returns the period-2 eigenvalue of J of largest modulus, its
    Ritz residual, and the number of P products. The start vector of each restart is the real
    part of the sum of the two leading Ritz vectors, which keeps a near-degenerate conjugate
    pair together."""

    def jv(v):
        sp = dom.step([b + h * x for b, x in zip(base, v)], force)
        sm = dom.step([b - h * x for b, x in zip(base, v)], force)
        return [(a - b) / (2 * h) for a, b in zip(sp, sm)]

    def pv(v):
        return [(x - y) / 2 for x, y in zip(v, jv(v))]

    random.seed(7)
    v = [complex(random.gauss(0, 1)) for _ in base]
    matvecs = 0
    for cycle in range(restarts + 1):
        nv = norm(v)
        V = [[x / nv for x in v]]
        H = [[0j] * m for _ in range(m + 1)]
        for j in range(m):
            w = pv(V[j])
            matvecs += 1
            for _ in range(2):
                for i in range(j + 1):
                    c = dot(V[i], w)
                    H[i][j] += c
                    w = [a - c * b for a, b in zip(w, V[i])]
            H[j + 1][j] = complex(norm(w))
            V.append([x / H[j + 1][j] for x in w])
        hm = [row[:m] for row in H[:m]]
        thetas = sorted(eig.eigvals(hm), key=lambda z: -abs(1 - 2 * z) if abs(z) > 0.5 else 0)
        top = []
        for theta in thetas[:3]:
            y = ritz_vector(hm, theta)
            top.append((1 - 2 * theta, abs(H[m][m - 1]) * abs(y[m - 1]), y))
        for lam, res, _ in top:
            print(f"    cycle {cycle}: lambda = {lam.real:.12f}{lam.imag:+.3e}i, |lambda| - 1 = {abs(lam) - 1:+.6e}, residual {res:.2e}", flush=True)
        lam, resid, _ = top[0]
        if max(t[1] for t in top[:2]) < 1e-11:
            break
        y = [a + b for a, b in zip(top[0][2], top[1][2])]
        v = [complex(sum(y[j] * V[j][i] for j in range(m)).real) for i in range(len(base))]
    return lam, resid, matvecs


def main():
    n, tau = int(sys.argv[1]), float(sys.argv[2])
    for re in [float(a) for a in sys.argv[3:]]:
        t0 = time.time()
        dom, exact, force, u_max = setup(n, tau, re)
        s = init(dom, exact)
        s, steps, res, vel = converge(dom, s, force, 1e-13, 400_000)
        num = sum((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 for a, b in zip(vel, exact))
        den = sum(b[0] ** 2 + b[1] ** 2 for b in exact)
        print(f"N={n} tau={tau} Re={re}: {dom.n} fluid cells, {len(dom.links)} links, u_max={u_max:.6f}, "
              f"base {steps} steps, residual {res:.1e}, L2 error {math.sqrt(num / den):.4e}", flush=True)
        dom.links = [(k, i, q, kap, 0.0, nb, nph) for (k, i, q, kap, _b, nb, nph) in dom.links]
        lam, resid, mv = staggered(dom, s, force)
        rate = math.log(abs(lam))
        print(f"RESULT N={n} tau={tau} Re={re} u_max={u_max:.6f} rate={rate:.5e} rate/u_max^2={rate / u_max ** 2:.5f} "
              f"arg/pi={cmath.phase(lam) / math.pi:.8f} residual={resid:.1e} matvecs={mv} seconds={time.time() - t0:.0f}", flush=True)


if __name__ == "__main__":
    main()
