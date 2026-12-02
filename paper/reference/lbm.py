"""A small lattice Boltzmann reference, written from Eqs. (1)-(3) of paper/paper.md.

D2Q9 or D3Q19, TRT at magic parameter Lambda, Guo forcing (2D only), and wall links handled by
central linear interpolation (CLI) with an optional lag beta on the halfway term:

    f_i(x_f, t+1) = (1 - b) f*_ib(x_f, t) + b f*_ib(x_f, t-1)
                    + kappa [f*_ib(x_f + c_i, t) - f*_i(x_f, t)],  kappa = (1-2q)/(1+2q),

where ib is the direction opposite to i and q is the fraction of the link from x_f towards the
solid neighbour x_f - c_i at which the wall lies. When x_f + c_i is solid the rule falls back to
halfway bounce-back, f_i = f*_ib(x_f, t), without the lag.

The state is the post-collision populations f* on the fluid cells plus, on every wall link, the
previous step's halfway value f*_ib(x_f, t-1). A domain is given by a canonical-cell map, so
periodic and Bloch-periodic (wavenumber k) directions, and skewed periods, are all allowed:
a population at an unwrapped point equals the one stored at its canonical cell times a phase.
Standard library only."""

import cmath
import math

# ---------------------------------------------------------------- lattices


class Lattice:
    def __init__(self, c, w):
        self.c = c
        self.w = w
        self.q = len(c)
        self.dim = len(c[0])
        self.opp = [c.index(tuple(-x for x in ci)) for ci in c]


def d2q9():
    c = [(0, 0), (1, 0), (0, 1), (-1, 0), (0, -1), (1, 1), (-1, 1), (-1, -1), (1, -1)]
    w = [4 / 9] + [1 / 9] * 4 + [1 / 36] * 4
    return Lattice(c, w)


def d3q19():
    c = [(0, 0, 0)]
    for a in range(3):
        for s in (1, -1):
            v = [0, 0, 0]
            v[a] = s
            c.append(tuple(v))
    for a in range(3):
        for b in range(a + 1, 3):
            for sa in (1, -1):
                for sb in (1, -1):
                    v = [0, 0, 0]
                    v[a], v[b] = sa, sb
                    c.append(tuple(v))
    w = [1 / 3] + [1 / 18] * 6 + [1 / 36] * 12
    return Lattice(c, w)


# ---------------------------------------------------------------- lag rules


def default_lag(q, tau):
    """Eq. (3): beta = min(1/4, 2q, 1 - q), and for q > 1/2 also <= 8(tau - 1/2)/(2q - 1)."""
    b = min(0.25, 2 * q, 1 - q)
    if q > 0.5:
        b = min(b, 8 * (tau - 0.5) / (2 * q - 1))
    return b


def fixed_lag(beta):
    return lambda q, tau: beta


def no_lag(q, tau):
    return 0.0


# ---------------------------------------------------------------- domain


class Domain:
    """Fluid cells and the pull map of one step.

    cells:  list of canonical integer coordinates of fluid cells
    canon:  p -> (canonical p, phase) for any integer point p
    inside: point (tuple of floats, cell centres at integer + 0.5) -> True if solid
    """

    def __init__(self, lat, cells, canon, inside, tau, magic=3 / 16, lag=no_lag, scheme="cli"):
        self.lat, self.cells, self.canon, self.inside = lat, cells, canon, inside
        self.tau, self.magic, self.scheme = tau, magic, scheme
        self.index = {p: k for k, p in enumerate(cells)}
        self.n = len(cells)
        Q = lat.q
        self.src = []  # per cell, per direction: ("s", cell, phase) or ("w", link)
        self.links = []  # (cell, i, q, kappa, beta, nb_cell or None, nb_phase)
        for k, p in enumerate(cells):
            row = []
            for i in range(Q):
                ci = lat.c[i]
                up = tuple(a - b for a, b in zip(p, ci))
                if not self.solid(up):
                    cp, ph = canon(up)
                    row.append(("s", self.index[cp], ph))
                    continue
                q = self.wall_fraction(p, ci)
                dn = tuple(a + b for a, b in zip(p, ci))
                if self.solid(dn):
                    nb, nph = None, 0
                else:
                    cp, nph = canon(dn)
                    nb = self.index[cp]
                kappa = (1 - 2 * q) / (1 + 2 * q)
                self.links.append((k, i, q, kappa, lag(q, tau), nb, nph))
                row.append(("w", len(self.links) - 1))
            self.src.append(row)
        self.size = Q * self.n + len(self.links)

    def solid(self, p):
        return self.inside(tuple(a + 0.5 for a in p))

    def wall_fraction(self, p, ci):
        x0 = [a + 0.5 for a in p]
        lo, hi = 0.0, 1.0
        for _ in range(60):
            m = 0.5 * (lo + hi)
            if self.inside(tuple(x - m * c for x, c in zip(x0, ci))):
                hi = m
            else:
                lo = m
        return 0.5 * (lo + hi)

    # ------------------------------------------------------------ one step

    def step(self, state, force=None, linear=False):
        """One stream-and-collide step. `state` is a flat list: Q populations per cell, then one
        history value per wall link. With `linear`, the equilibrium is the rest-state
        linearisation w_i (rho + c_i.j / cs2); then the step is a linear map of the deviation
        from rest (and of the state itself, since rest is a fixed point)."""
        lat = self.lat
        Q, n, opp, cs = lat.q, self.n, lat.opp, lat.c
        w = lat.w
        dim = lat.dim
        base = Q * n
        out = [0.0] * len(state)
        tau = self.tau
        om = 1.0 / tau
        omm = 1.0 / (0.5 + self.magic / (tau - 0.5))
        pp, pm = 1 - 0.5 * om, 1 - 0.5 * omm
        for k in range(n):
            fin = [0.0] * Q
            for i in range(Q):
                s = self.src[k][i]
                if s[0] == "s":
                    fin[i] = state[s[1] * Q + i] * s[2]
                else:
                    li = s[1]
                    _, _, q, kap, beta, nb, nph = self.links[li]
                    own = state[k * Q + opp[i]]
                    if nb is None or self.scheme == "bb":
                        v = own
                    else:
                        v = own + kap * (state[nb * Q + opp[i]] * nph - state[k * Q + i])
                        if beta:
                            v += beta * (state[base + li] - own)
                    fin[i] = v
                    out[base + li] = own
            rho = sum(fin)
            j = [sum(cs[i][a] * fin[i] for i in range(Q)) for a in range(dim)]
            F = force[k] if force is not None else None
            if linear:
                fe = [w[i] * (rho + 3.0 * sum(cs[i][a] * j[a] for a in range(dim))) for i in range(Q)]
                u = None
            else:
                u = [(j[a] + (0.5 * F[a] if F else 0.0)) / rho for a in range(dim)]
                uu = sum(x * x for x in u)
                fe = []
                for i in range(Q):
                    cu = 3.0 * sum(cs[i][a] * u[a] for a in range(dim))
                    fe.append(w[i] * rho * (1 + cu + 0.5 * cu * cu - 1.5 * uu))
            for i in range(Q):
                o = opp[i]
                sp, sm = 0.5 * (fin[i] + fin[o]), 0.5 * (fin[i] - fin[o])
                ep, em = 0.5 * (fe[i] + fe[o]), 0.5 * (fe[i] - fe[o])
                v = fin[i] - om * (sp - ep) - omm * (sm - em)
                if F and not linear:
                    cf = sum(cs[i][a] * F[a] for a in range(dim))
                    cu = sum(cs[i][a] * u[a] for a in range(dim))
                    uf = sum(u[a] * F[a] for a in range(dim))
                    v += w[i] * (pp * (9 * cu * cf - 3 * uf) + pm * 3 * cf)
                out[k * Q + i] = v
        return out

    def velocity(self, state, force=None):
        """Velocity (with the half-force shift) of the populations that a step would collide."""
        lat = self.lat
        Q, dim, cs, opp = lat.q, lat.dim, lat.c, lat.opp
        res = []
        base = Q * self.n
        for k in range(self.n):
            fin = []
            for i in range(Q):
                s = self.src[k][i]
                if s[0] == "s":
                    fin.append(state[s[1] * Q + i] * s[2])
                else:
                    li = s[1]
                    _, _, q, kap, beta, nb, nph = self.links[li]
                    own = state[k * Q + opp[i]]
                    v = own
                    if nb is not None and self.scheme != "bb":
                        v = own + kap * (state[nb * Q + opp[i]] * nph - state[k * Q + i])
                        if beta:
                            v += beta * (state[base + li] - own)
                    fin.append(v)
            rho = sum(fin)
            F = force[k] if force is not None else [0.0] * dim
            res.append([(sum(cs[i][a] * fin[i] for i in range(Q)) + 0.5 * F[a]) / rho for a in range(dim)])
        return res

    def rest_state(self, rho=1.0):
        Q = self.lat.q
        s = []
        for _ in range(self.n):
            s.extend(self.lat.w[i] * rho for i in range(Q))
        s.extend(self.lat.w[self.lat.opp[l[1]]] * rho for l in self.links)
        return s

    def matrix(self):
        """The step at rest as a dense matrix (columns = images of unit vectors)."""
        N = self.size
        cols = []
        for m in range(N):
            e = [0.0] * N
            e[m] = 1.0
            cols.append(self.step(e, linear=True))
        return [[cols[c][r] for c in range(N)] for r in range(N)]


# ---------------------------------------------------------------- geometries


def flat_channel(lat, width, q, tau, k=0.0, lag=no_lag, magic=3 / 16, kz=0.0):
    """Fluid cells x = 0..width-1 between flat walls normal to x at wall distance q, one cell
    along y (and z), Bloch wavenumber k along y (kz along z)."""
    x_lo, x_hi = 0.5 - q, width - 0.5 + q

    def inside(p):
        return not (x_lo < p[0] < x_hi)

    def canon(p):
        ph = cmath.exp(1j * k * p[1]) if k else 1.0
        if lat.dim == 3:
            if kz:
                ph = ph * cmath.exp(1j * kz * p[2])
            return (p[0], 0, 0), ph
        return (p[0], 0), ph

    cells = [(x, 0, 0) if lat.dim == 3 else (x, 0) for x in range(width)]
    return Domain(lat, cells, canon, inside, tau, magic, lag)


def oblique_channel(lat, offset, height, tau, kz=0.0, kt=0.0, lag=no_lag, magic=3 / 16):
    """D3Q19 channel between the planes y - x/2 = offset and y - x/2 = offset + height (normal
    (-1/2, 1, 0) up to scale), periodic under the lattice translation (2, 1, 0) with Bloch phase
    kt, and one cell along z with Bloch wavenumber kz."""

    def inside(p):
        s = p[1] - 0.5 * p[0]
        return not (offset < s < offset + height)

    def canon(p):
        m = p[0] // 2  # (x, y) ~ (x - 2m, y - m)
        x, y = p[0] - 2 * m, p[1] - m
        ph = 1.0
        if kt:
            ph *= cmath.exp(1j * kt * m)
        if kz:
            ph *= cmath.exp(1j * kz * p[2])
        return (x, y, 0), ph

    cells = []
    for x in range(2):
        for y in range(-50, 50):
            if not inside((x + 0.5, y + 0.5, 0.5)):
                cells.append((x, y, 0))
    return Domain(lat, cells, canon, inside, tau, magic, lag)


# ---------------------------------------------------------------- spectra


def spectrum(dom):
    from eig import eigvals

    return eigvals(dom.matrix())


def lead(e, drop_mass=True):
    """Largest |lambda| after removing the mass mode (the eigenvalue nearest 1, if within 1e-6)."""
    e = list(e)
    if drop_mass:
        m = min(range(len(e)), key=lambda i: abs(e[i] - 1))
        if abs(e[m] - 1) < 1e-6:
            e.pop(m)
    return max(e, key=abs)
