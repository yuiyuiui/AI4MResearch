"""Finite checks for the manuscript. Use python -B and single-thread BLAS."""

import argparse
import math
import sys

import flint
import numpy as np
from flint import arb as R, arb_mat as Mat, ctx


if not __debug__:
    raise RuntimeError("The certificate requires assertions")


def matrix(a):
    return Mat(a.tolist())


def as_array(a):
    return np.array(a.tolist(), dtype=object)


def solve(a, b):
    return as_array(matrix(a).solve(matrix(b)))


def monomials(degree):
    return [(k, j - k) for j in range(degree + 1) for k in range(j + 1)]


def power_gram(degree):
    # Lebesgue area on the upper triangle. The other half uses the same table.
    tab = {(i, j): R(2) * math.factorial(i) * math.factorial(j)
           / math.factorial(i + j + 2) if i % 2 == 0 else R(0)
           for i, j in monomials(2 * degree)}
    basis = monomials(degree)
    return Mat([[tab[i + k, j + l] for i, j in basis] for k, l in basis])


def trig_gram(degree, order):
    """Gram matrix on powers, U, Ux, Uy, integral(U), V+, V+x, V+y, V-, V-x, V-y."""
    pi = R.pi()
    assert order in (46, 50)
    phase = 3 * pi / 2
    error = 5 * (phase ** (order + 1) / math.factorial(order + 1)
                 + pi ** order / math.factorial(order))
    radius = R("1e-25" if order == 46 else "1e-29")
    assert error * (10 + error) < radius
    pad = R(0, radius)
    powers = monomials(order)
    idx = {k: i for i, k in enumerate(powers)}

    def trig(u, v, parity):
        # Total-degree Taylor polynomial of cos or sin of u*x + v*y.
        return np.array([
            (-1) ** ((i + j) // 2) * u ** i * v ** j
            / math.factorial(i) / math.factorial(j)
            if (i + j) % 2 == parity else R(0)
            for i, j in powers], dtype=object)

    cx, sx = trig(pi, R(0), 0), trig(pi, R(0), 1)
    cy, sy = trig(R(0), pi, 0), trig(R(0), pi, 1)
    xcy = np.array([cy[idx[0, j]] if i == 1 else R(0)
                    for i, j in powers], dtype=object)
    h = 1 / R(2).sqrt()
    cols = [(cx + cy) * h, -sx * (pi * h), -sy * (pi * h), (sx / pi + xcy) * h]
    for sign in (1, -1):
        g = trig(3 * pi / 2, sign * pi / 2, 0)
        r = trig(pi / 2, 3 * sign * pi / 2, 0)
        cols.extend([(trig(3 * pi / 2, sign * pi / 2, 1)
                      + trig(pi / 2, 3 * sign * pi / 2, 1)) * h,
                     (3 * g + r) * (h * pi / 2),
                     (g + 3 * r) * (sign * h * pi / 2)])
    p = matrix(np.array(cols, dtype=object))
    gram = power_gram(order)
    q = p * gram
    g = q * p.transpose()
    n = len(monomials(degree))

    def entry(i, j):
        if i < n and j < n:
            return gram[i, j]
        if i < n:
            return q[j - n, i] + pad
        if j < n:
            return q[i - n, j] + pad
        return g[i - n, j - n] + pad

    return Mat([[entry(i, j) for j in range(n + 10)] for i in range(n + 10)])


class Space:
    """One common table for both trial functions and rotated gradients."""

    def __init__(self, degree, stream_degree, trig_order=None):
        self.degree = degree
        self.stream_degree = stream_degree
        high = max(degree + 1, stream_degree - 1)
        self.index = {k: i for i, k in enumerate(monomials(high))}
        self.gram = (power_gram(high) if trig_order is None
                     else trig_gram(high, trig_order))
        self.n = self.gram.ncols()
        self.triangles = {ep: self.build(ep) for ep in (1, -1)}

    def build(self, ep):
        def table(stream):
            rows = []
            degree = self.stream_degree if stream else self.degree - 2
            for i, j in monomials(degree):
                if stream and i + j == 0:
                    continue
                # Pure x powers are shared across the interface.
                for side in ([0] if j == 0 else [1, -1]):
                    f, fx, fy, integral = np.full((4, self.n), R(0), dtype=object)
                    if side == 0 or side == ep:
                        terms = ([(i, j, 1)] if stream else
                                 [(i, j, 1), (i, j + 1, -2),
                                  (i, j + 2, 1), (i + 2, j, -1)])
                        for a, b, c in terms:
                            if not stream:
                                f[self.index[a, b]] += c
                                integral[self.index[a + 1, b]] += R(c) / (a + 1)
                            if a:
                                fx[self.index[a - 1, b]] += a * c
                            if b:
                                fy[self.index[a, b - 1]] += b * c
                    rows.append((fx, fy, f, integral))
            return tuple(np.array(v, dtype=object) for v in zip(*rows))

        x, y, f, integral = table(False)
        sx, sy, _, _ = table(True)
        return x, y, f, integral, sx, sy

    def exact_modes(self, ep):
        basis = np.array([[R(int(i == j)) for i in range(self.n)]
                          for j in range(self.n)], dtype=object)
        c = len(self.index)
        assert self.n == c + 10
        left, right = (c + 4, c + 7) if ep == 1 else (c + 7, c + 4)
        rows = np.array([c, left, right])
        return basis[rows], basis[rows + 1], basis[rows + 2], basis[c + 3]

    def gram_pair(self, x, y):
        return as_array(matrix(x) * self.gram * matrix(y).transpose())

    def inner(self, x, y):
        # Product of fields with polynomial dependence on the four parameters.
        pairs = self.gram_pair(np.array(list(x.values()), dtype=object),
                               np.array(list(y.values()), dtype=object))
        out = {}
        for i, k in enumerate(x):
            for j, l in enumerate(y):
                key = power_sum(k, l)
                out[key] = out.get(key, 0) + pairs[i, j]
        return Poly(out)


ZERO = (0, 0, 0, 0)
LINEAR = [tuple(int(i == j) for j in range(4)) for i in range(4)]


def power_sum(k, l):
    return tuple(x + y for x, y in zip(k, l))


class Poly(dict):
    """Sparse parameter polynomials with scalar or field coefficients."""

    def __init__(self, value):
        super().__init__(value if isinstance(value, dict) else {ZERO: value})

    def __add__(self, other):
        out = self.copy()
        for key, value in Poly(other).items():
            out[key] = out.get(key, 0) + value
        return Poly(out)

    def __mul__(self, other):
        out = {}
        for k, x in Poly(other).items():
            for j, y in self.items():
                key = power_sum(k, j)
                out[key] = out.get(key, 0) + x * y
        return Poly(out)

    def __neg__(self):
        return Poly({k: -x for k, x in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    __radd__ = __add__
    __rmul__ = __mul__


u, v, s, t = [Poly({key: R(1)}) for key in LINEAR]
delta = 1 - u*u
det = 1 - s*s - t*t


def affine(constant, slopes):
    return Poly(constant) + Poly(dict(zip(LINEAR, slopes)))


def metric(ep):
    """Entries of Delta * A, followed by the unscaled density."""
    mu = 1 + ep*u
    factor = 1 - ep*u
    aa = ((1 + s)*mu*mu - 2*ep*t*v*mu + (1 - s)*v*v)*factor
    ab = (ep*t*mu - v*(1 - s))*factor
    bb = (1 - s)*factor
    return aa, ab, bb, mu


def bernstein(h, bounds, *, triangular=False, vanish=False, degrees=None):
    # bounds specify oriented (start,increment) pairs. In the triangular case
    # replace (u,v) by (rho*v,v) first.
    def key(k):
        i, j, a, b = k
        return (i, i + j, a, b) if triangular else k

    deg = tuple(max(row) for row in zip(*(key(k) for k in h)))
    if degrees is not None:
        assert len(degrees) == len(deg) and all(x <= y for x, y in zip(deg, degrees))
        deg = degrees
    vals = np.full(tuple(n + 1 for n in deg), R(0), dtype=object)
    for k, a in h.items():
        vals[key(k)] = a
    for axis, (n, (z, width)) in enumerate(zip(deg, bounds)):
        # The starting endpoint can be a ball straddling zero. Use integer
        # powers by multiplication, including the constant power exactly.
        zp = [R(1)]
        for _ in range(n):
            zp.append(zp[-1]*z)
        sub = Mat([[math.comb(j, i)*zp[max(0, j-i)]*width**i for j in range(n+1)]
                   for i in range(n+1)])
        to_bern = Mat([[R(math.comb(i, j))/math.comb(n, j) for j in range(n+1)]
                       for i in range(n+1)])
        q = np.moveaxis(vals, axis, 0)
        a = to_bern * sub * matrix(q.reshape((n + 1, -1)))
        vals = np.moveaxis(as_array(a).reshape(q.shape), 0, axis)
    if vanish:
        # Only the exact zeros proved in the symmetry argument of the manuscript.
        assert triangular
        _, i, j, k = np.indices(vals.shape)
        active = (i >= 2) | (j >= 2) | (k >= 2)
        assert all(x.contains(0) for x in vals[~active])
        vals = vals[active]
    return deg, vals.flatten()


def verify_rows(label, tests, domains, triangular):
    print(label)
    for name, h, vanish, threshold in tests:
        sup = []
        for box in domains:
            deg, vals = bernstein(h, box, triangular=triangular, vanish=vanish)
            # The comparisons use balls. Floats are for the printed log only.
            assert all(x < R(threshold) for x in vals), (name, box)
            sup.append(max(float(x.upper()) for x in vals))
        print(name, deg, "strict upper", threshold, "diagnostic",
              " ".join("%.8g" % x for x in sup))

def square_corrections(space):
    """Constrained first-order corrections at the square and their flux."""
    a = R.pi()**2
    ip = space.gram_pair
    k = m = h = g = 0
    for ep, (x, y, f, _, sx, sy) in space.triangles.items():
        w, _, _, _ = space.exact_modes(ep)
        k += ip(x, x) + ip(y, y)
        m += ip(f, f)
        h += ip(sx, sx) + ip(sy, sy)
        g += ip(f, w)

    coeffs = []
    for j in range(3):
        lam = a if j == 0 else 5*a/2
        n = 1 if j == 0 else 3
        mat = np.block([[k - m*lam, g[:, :n]],
                        [g[:, :n].T, np.full((n, n), R(0), dtype=object)]])
        rhs = 0
        for ep, (x, y, f, _, _, _) in space.triangles.items():
            w, dx, dy, _ = space.exact_modes(ep)
            diag = ip(x, dx)[:, j] - ip(y, dy)[:, j]
            off = ip(x, dy)[:, j] + ip(y, dx)[:, j]
            mu = ip(f, w)[:, j]
            rhs += np.stack([ep*(diag - mu*lam), -off, diag, ep*off], axis=1)
        full = np.vstack([-rhs, np.full((n, 4), R(0), dtype=object)])
        coeffs.append(solve(mat, full)[:-n, :].T)

    b = 0
    for ep, (x, y, f, primitive, sx, sy) in space.triangles.items():
        _, dx, dy, q = space.exact_modes(ep)
        # A' grad U + grad h_0 - F[a*(mu' U + h_0)].
        xx, yy = dx[0], dy[0]
        cx = np.array([ep*xx, -yy, xx, ep*yy]) + coeffs[0] @ x
        cy = np.array([-ep*yy, -xx, -yy, ep*xx]) + coeffs[0] @ y
        cx += (coeffs[0] @ primitive)*a
        cx[0] += q*(ep*a)
        b += ep*(ip(sy, cx) - ip(sx, cy))
    stream = solve(h, b).T
    return coeffs, stream


def square_tests(order):
    space = Space(6, 7, order)
    corrections, stream = square_corrections(space)
    a = R.pi()**2
    ratio = 1 + (u*u + v*v)*R(".1")
    ratio -= s*s*R(".45") + t*t*R(".2")
    lam = ratio*a
    ip = space.inner
    entries = [[Poly(0) for _ in range(3)] for _ in range(3)]
    phi = mass = 0
    for ep, (x, y, f, primitive, sx, sy) in space.triangles.items():
        w, dx, dy, q = space.exact_modes(ep)
        aa, ab, bb, mu = metric(ep)

        def product(p, r, z, l):
            return aa*ip(p, z) + ab*(ip(p, l) + ip(r, z)) + bb*ip(r, l)

        trials = [affine(w[i], corrections[i] @ f) for i in range(3)]
        xx = [affine(dx[i], corrections[i] @ x) for i in range(3)]
        yy = [affine(dy[i], corrections[i] @ y) for i in range(3)]
        for i in range(3):
            for j in range(i, 3):
                entries[i][j] += product(xx[i], yy[i], xx[j], yy[j])
                entries[i][j] -= R(5)/2*lam*delta*mu*ip(trials[i], trials[j])
        mass += mu*ip(trials[0], trials[0])

        # This field has negative divergence Lambda * mu * w.
        px = (affine(dx[0], ep*stream @ sy) + q*a
              - lam*mu*affine(q, corrections[0] @ primitive))
        py = affine(dy[0], -ep*stream @ sx)
        phi += det*product(xx[0], yy[0], xx[0], yy[0])
        phi -= R(7)/2*lam*det*delta*mu*ip(trials[0], trials[0])
        phi += R(5)/2*product(py, -px, py, -px)

    def schur(i, j):
        value = entries[0][i]*entries[0][j] - entries[0][0]*entries[i][j]
        return value*(R(2)/(3*a*a))

    z11, z22, z12 = schur(1, 1), schur(2, 2), schur(1, 2)
    test = (z11 + z22)*R(".5") - t*(z11 - z22) - 2*s*z12
    pivot = entries[0][0]*(1/a)
    return [
        ("quadratic", phi*(1/a), True, "-.000070"),
        ("schur", test, True, "-.000041"),
        ("pivot", pivot, False, "-1.446"),
        ("trial", pivot + delta*(R(5)/2*ratio - R("1.2"))*mass, False, "-.185"),
    ]


def check_square(order):
    sides = (1, -1)
    domains = [[(R(0), R(1)), (R(0), R(".2")),
                (R(0), R(i)/5), (R(0), R(j)/5)] for i in sides for j in sides]
    verify_rows("square", square_tests(order), domains, triangular=True)

class OuterTrial:
    """Finite primal and equilibrated-flux forms for a box away from the origin."""

    def __init__(self):
        self.space = Space(8, 10)
        ip = self.space.gram_pair
        self.ref = {}
        for ep, (x, y, f, integral, sx, sy) in self.space.triangles.items():
            def forms(p, q):
                return (ip(p, p), ip(p, q) + ip(q, p), ip(q, q))

            self.ref[ep] = (forms(x, y), ip(f, f), forms(sx, sy),
                            (ip(sx, integral), ip(sy, integral)),
                            ip(integral, integral))

    def system(self, point):
        """The four matrices needed to construct the trial at its center."""
        u0, v0, s0, t0 = point
        k = m = h = b = 0
        for ep, (km, mm, hm, bm, _) in self.ref.items():
            mu = 1 + ep*u0
            aa = (1 + s0)*mu - 2*ep*t0*v0 + (1 - s0)*v0*v0/mu
            ab = ep*t0 - (1 - s0)*v0/mu
            bb = (1 - s0)/mu

            def form(z):
                return z[0]*aa + z[1]*ab + z[2]*bb

            k += form(km)
            m += mm*mu
            h += form(hm)
            b += (bm[0]*ab + bm[1]*bb)*(ep*mu)
        return tuple(matrix(x) for x in (k, m, h, b))

    def construct(self, point):
        k, m, h, b = self.system(point)
        z = [Mat(k.nrows(), 1) for _ in range(3)]
        # b, x*b and Y*b in the coefficient ordering of Space.build.
        z[0][0, 0] = 1
        z[1][3, 0] = 1
        z[2][1, 0], z[2][2, 0] = 1, -1
        for _ in range(6):
            for j in range(3):
                col = (k - m*(10 if j == 0 else 24)).solve(m*z[j])
                for prev in z[:j]:
                    col -= prev*(prev.transpose()*m*col)[0, 0]
                col /= (col.transpose()*m*col)[0, 0].sqrt()
                z[j] = col
        stream = h.solve(b*z[0])
        return Mat([col.entries() for col in z]), stream.transpose()

    def tests(self, point, c):
        z, psi = self.construct(point)
        z0 = Mat([z.tolist()[0]])
        kin = [[Poly(0) for _ in range(3)] for _ in range(3)]
        mas = [[Poly(0) for _ in range(3)] for _ in range(3)]
        flux = Poly(0)
        for ep, (km, mm, hm, bm, ff) in self.ref.items():
            aa, ab, bb, mu = metric(ep)
            zz = [z*matrix(row)*z.transpose() for row in km]
            mass = z*matrix(mm)*z.transpose()
            for i in range(3):
                for j in range(i, 3):
                    kin[i][j] += aa*zz[0][i, j] + ab*zz[1][i, j] + bb*zz[2][i, j]
                    mas[i][j] += mu*mass[i, j]

            def one(row, left=psi, right=psi):
                return (left*matrix(row)*right.transpose())[0, 0]

            # sigma = F(mu*w) + C psi. Use adj(Delta*A) in the dual form.
            flux += aa*one(hm[0]) + ab*one(hm[1]) + bb*one(hm[2])
            flux -= 2*ep*mu*(ab*one(bm[0], psi, z0) + bb*one(bm[1], psi, z0))
            flux += mu*mu*bb*one(ff, z0, z0)

        m, e = mas[0][0], kin[0][0]
        phi = (1 - R("3.5")*c)*det*delta*delta*m*m + R("2.5")*c*c*e*flux
        entries = [[kin[i][j]*m - R("2.5")*c*e*mas[i][j]
                    for j in range(3)] for i in range(3)]
        a, b, h = entries[0]
        trace = b*b + h*h - a*(entries[1][1] + entries[2][2])
        return [
            ("quadratic", phi, False, "-.000407"),
            ("schur", trace, False, "-.9517"),
            ("pivot", a, False, "-14.834"),
            ("trial", e - R("1.1")*R.pi()**2*delta*m, False, "-.9119"),
        ]


def check_outer():
    point = [R(0), R(".21"), R(".0085"), R(0)]
    width = R(".015")
    box = [(x - width, 2*width) for x in point]
    verify_rows("outer", OuterTrial().tests(point, R(".998")), [box], triangular=False)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--refined", action="store_true")
    opts = p.parse_args()
    ctx.threads = 1
    ctx.prec, order = (224, 50) if opts.refined else (192, 46)
    assert R("2.4048")**2 * R(".92").sqrt() > R("1.75") * R.pi()
    print("Python", sys.version.split()[0], "numpy", np.__version__,
          "python-flint", flint.__version__, "bits", ctx.prec,
          "threads", ctx.threads, "order", order)
    check_square(order)
    check_outer()
    print("PASS for the two regions of the manuscript only")


if __name__ == "__main__":
    main()
