"""Floating-point nomination of trial coefficients for the exterior boxes."""

import math
import sys

import numpy as np
import scipy
from scipy import linalg, special
from scipy.stats import qmc


def basis(p, ep):
    """Polynomial tables with square roots of the Duffy quadrature weights."""
    z, w = np.polynomial.legendre.leggauss(p + 4)
    t, y = np.meshgrid(z, (z + 1)/2)
    wt = np.sqrt((w[:, None] * w[None, :] * (1 - y)/2)).ravel()
    t, y = t.ravel(), y.ravel()
    h = 1 - y

    def table(n, primal):
        columns = []
        for j in range(n + 1):
            leg = np.polynomial.legendre.Legendre.basis(j)
            f, df = leg(t), leg.deriv()(t)
            # P_j(t)*(1-t^2) for the primal, P_j(t) for the stream.
            if primal:
                b = f*(1 - t*t)
                bx = df*(1 - t*t) - 2*t*f
                q = leg * np.polynomial.legendre.Legendre([2/3, 0, -2/3])
                integral = q.integ(lbnd=0)(t)
                power = j + 2
            else:
                b, bx, integral, power = f, df, f, j
            for k in range(n - j + 1):
                if k == 0:
                    if j == 0 and not primal:
                        continue
                    factors = [(np.ones_like(y), 0)]
                else:
                    jac = special.eval_jacobi(k-1, 2*j+1, 2, 2*y-1)
                    der = 0 if k == 1 else (k + 2*j + 3)*special.eval_jacobi(
                        k-2, 2*j+2, 3, 2*y-1)
                    factors = [(y*jac, jac+y*der) if ep == sign else
                               (np.zeros_like(y), 0) for sign in [1, -1]]
                for g, dg in factors:
                    x1 = bx*h**(power-1)*g
                    y1 = (t*bx-power*b)*h**(power-1)*g + b*h**power*dg
                    columns.append((wt*x1, wt*y1, wt*b*h**power*g,
                                    wt*integral*h**(power+1)*g))
        return [np.column_stack(v) for v in zip(*columns)]

    x, y1, f, integral = table(p-2, True)
    sx, sy, _, _ = table(p+2, False)
    return x, y1, f, integral, sx, sy


def forms(x, y):
    return np.array([x.T @ x, x.T @ y + y.T @ x, y.T @ y])


def metric(point, sign):
    u, v, s, t = point
    mu = 1 + sign*u
    return np.array([(1+s)*mu - 2*sign*t*v + (1-s)*v*v/mu,
                     sign*t - v*(1-s)/mu, (1-s)/mu])


def sum_form(z, forms):
    return np.einsum("k,kij->ij", z, forms)


def anchor(center, width):
    """Lower bound for lambda_1 over the box before numerical rounding."""
    u, v, s, t = center
    a, b, c, f = width
    region = np.array([[-1., 0.], [v, 1+u], [1., 0.], [v, u-1]])
    normals = (region - np.roll(region, 1, axis=0))[:, ::-1]*[1, -1]
    nx, ny = normals.T
    nmax = region @ normals.T
    error = np.array([0, 1, 0, 1])[:, None]*(a*abs(ny)+b*abs(nx))
    span = np.max(nmax + error, axis=0) - np.min(nmax - error, axis=0)
    prod = nx*nx*(1+s) + ny*ny*(1-s) + 2*nx*ny*t
    prod -= c*abs(nx*nx - ny*ny) + 2*f*abs(nx*ny)
    det = 1 - (abs(s)+c)**2 - (abs(t)+f)**2
    return max(np.pi*2.4048**2/2*np.sqrt(max(0, det)),
               np.pi**2*np.max(prod/(span*span)))


def powers(degree):
    # Coefficients mapping a monomial to the Bernstein control grid.
    return np.array([[math.comb(i, j)/math.comb(degree, j)
                      for j in range(degree+1)] for i in range(degree+1)])


UCON, VCON = powers(5), powers(2)


def axis_controls(T, x, width):
    n = T.shape[0]
    B = [[math.comb(j, i)*(x-width)**max(0, j-i)*(2*width)**i
          for j in range(n)] for i in range(n)]
    return (T @ B).T


def control_rows(center, half, moments):
    """Control coefficients at tensor degree (5,2,1,1). All values are floats."""
    u, v, s, t = center
    a, b, c, f = half
    uc = axis_controls(UCON, u, a)
    vc = axis_controls(VCON, v, b)
    # u,v stay independent. The metric is affine in s,t.
    j, k, l, r = np.indices((6, 3, 2, 2)).reshape(4, -1)
    up = uc[:, j]
    _, v1, v2 = vc[:, k]
    sh, th = s + (2*l-1)*c, t + (2*r-1)*f
    md = moments
    m0, m1 = md[0] + md[1], md[0] - md[1]
    uc0 = up[:4]
    uc1 = up[1:5]
    um = m0*uc0 + m1*uc1
    um2 = m0*um + m1*(m0*uc1 + m1*up[2:6])

    def axes(power):
        q0, q1, q2, q3 = power
        delta = q0 - q2
        terms = []
        for ep in [1, -1]:
            z = q0 - ep*q1
            terms.extend([(1+sh)*(delta + ep*(q1 - q3)) - 2*ep*th*v1*delta
                          + (1-sh)*v2*z, ep*th*delta - (1-sh)*v1*z, (1-sh)*z])
        return np.array(terms).T

    fixed = axes(uc0)
    lin = axes(uc1)
    return (fixed, lin, axes(um), axes(um2),
            np.array([uc0[0]-uc0[2], uc1[0]-uc1[2]]).T,
            um[0]-um[2])


# Frozen positive matrices of trace one. One must work at every control.
ANGLES = np.arange(16) * 2*np.pi/16
SIEVE = np.vstack(([0., 0.], np.array([np.cos(ANGLES), np.sin(ANGLES)]).T))


def schur_ok(rows):
    a, b, c = rows[:, 0, :].T
    if max(a) >= 0:
        return False
    x = rows[:, 1, 1] - b*b/a
    y = rows[:, 2, 2] - c*c/a
    z = rows[:, 1, 2] - b*c/a
    tr = (x+y)/2
    if max(tr) < 0:
        return True
    delta = np.column_stack(((x-y)/2, z))
    if np.any(tr >= np.sqrt(np.sum(delta*delta, axis=1))):
        return False
    # The direction opposite the mean improves angular resolution.
    g = -np.mean(delta, axis=0)
    norm = np.linalg.norm(g)
    if norm and max(tr + delta @ (g/norm)) < 0:
        return True
    return np.any(np.max(tr[:, None] + delta @ SIEVE.T, axis=0) < 0)


class Tables:
    def __init__(self, p):
        self.ref = {}
        for ep in (1, -1):
            x, y, m, integral, sx, sy = basis(p, ep)
            self.ref[ep] = (forms(x, y), m.T @ m, forms(sx, sy),
                            x, y, integral, sx, sy)


class Witness:
    def __init__(self, table, point):
        self.point = point
        u, v, s, t = point
        k = m = h = 0
        for ep, (a, b, c, *_) in table.ref.items():
            terms = metric(point, ep)
            k += sum_form(terms, a)
            m += (1+ep*u)*b
            h += sum_form(terms, c)
        self.eigs, z = linalg.eigh(k, m, subset_by_index=(0, 2))
        self.trial_columns = z
        self.q = self.eigs[0]
        self.ratio = self.eigs[1]/self.q
        self.k = np.concatenate([z.T @ a @ z for a, *_ in table.ref.values()])
        self.m = np.array([z.T @ a[1] @ z for a in table.ref.values()])
        self.qk = self.k[:, 0, 0]
        self.qm = self.m[:, 0, 0]
        self.mass = np.array([self.m[0]+self.m[1], self.m[0]-self.m[1]])
        # Project all eight residual columns onto stream gradients at the center.
        self.flux = []
        mem = []
        rhs = 0
        for i, (ep, (_, _, _, x, y, integral, sx, sy)) in enumerate(table.ref.items()):
            wx, wy, primitive = [b @ z[:, 0] for b in (x, y, integral)]
            dx = np.zeros((len(wx), 8))
            dy = np.zeros_like(dx)
            dx[:, 3*i] = wx
            dx[:, 3*i+1] = wy
            dy[:, 3*i+1] = wx
            dy[:, 3*i+2] = wy
            dx[:, 6+i] = primitive
            aa, ab, bb = metric(point, ep)
            rhs += ep*(sy.T @ (bb*dx-ab*dy) + sx.T @ (ab*dx-aa*dy))
            mem.append((ep, sx, sy, dx, dy))
        psi = linalg.solve(h, rhs, assume_a="pos")
        self.stream_columns = psi
        for ep, sx, sy, dx, dy in mem:
            self.flux.append(forms(dx-ep*sy @ psi, dy+ep*sx @ psi))

    def error(self, g, b, den):
        """Evaluate the joint-convexity test on each row."""
        cost = 0
        for i, gram in enumerate(self.flux):
            aa, ab, bb = g[:, 3*i:3*i+3].T
            det = aa*bb - ab*ab
            if min(aa) <= 0 or min(det) <= 0 or min(den) <= 0:
                return np.inf
            xx, xy, yy = np.einsum("li,kij,lj->kl", b, gram, b)
            cost += (bb*xx - ab*xy + aa*yy)/det
        return max(cost/den)

    def point_test(self):
        g = np.array([np.concatenate([metric(self.point, sign) for sign in (1, -1)])])
        mu = np.array([1 + self.point[0], 1 - self.point[0]])
        b = np.column_stack([g, self.q*mu[None, :]])
        eta = self.error(g, b, np.array([self.q]))
        q, h = self.ratio, anchor(self.point, np.zeros(4))/self.q

        def margin(x):
            return 3.5*x - 1 - 2.5*x*x*(1+eta)

        return max(2.5*h-q, min(margin(h), margin(.4*q))), eta

    def test(self, half):
        if abs(self.point[0]) + half[0] >= 1:
            return False
        g, lin, mg, m2g, dm, mm = control_rows(self.point, half, self.qm)
        low = anchor(self.point, half)

        def restrict(x, co):
            return np.einsum("ik,kpq->ipq", x, co)

        if schur_ok(restrict(g, self.k) - 2.5*low*restrict(dm, self.mass)):
            return True
        e, eu = g @ self.qk, lin @ self.qk
        if min(e) <= 0 or min(mm) <= 0:
            return False
        b = np.column_stack([mg, e+eu, e-eu])
        eta = self.error(g, b, m2g @ self.qk)
        if eta <= -1e-8 or eta >= .225:
            return False
        discr = np.sqrt(2.25-10*eta)
        c_lo = (3.5 - discr)/(5*(1+eta))
        c_hi = (3.5 + discr)/(5*(1+eta)) - 1e-9
        if low <= c_lo*max(e/mm) or c_hi <= c_lo:
            return False
        d = restrict(mg, self.k) - 2.5*c_hi*restrict(np.column_stack([e, eu]), self.mass)
        return schur_ok(d)


def shape_scale(point):
    # Relative first variation of each energy matrix and of its mass.
    u, v, s, t = point
    det = 1-s*s-t*t
    cost = np.ones(4)
    for ep in [1, -1]:
        mu = 1+ep*u
        aa, ab, bb = metric(point, ep)
        dx = np.array([[ep*((1+s)-(1-s)*v*v/(mu*mu)), ep*(1-s)*v/(mu*mu),
                        -ep*(1-s)/(mu*mu)], [-2*ab, -bb, 0],
                       [mu-v*v/mu, v/mu, -1/mu], [-2*ep*v, ep, 0]])
        x, y, z = dx.T
        trace = (x*bb-2*y*ab+z*aa)/det
        disc = np.maximum(0, trace**2-4*(x*z-y*y)/det)
        cost = np.maximum(cost, (np.abs(trace) + np.sqrt(disc))/2)
        cost[0] = max(cost[0], 1/mu)
    return np.maximum(.025, 1/cost)


def expand(witness, scale):
    left, right = 0., .45
    for _ in range(10):
        mid = (left+right)/2
        if witness.test(mid*scale):
            left = mid
        else:
            right = mid
    return left*scale


def sample(tables):
    # Recreate the earlier, deliberately nonuniform, pointwise screen.
    points = qmc.Sobol(4, scramble=False).random_base2(11)
    data = []
    for i, (a, b, r, y) in enumerate(points):
        v = .933*a
        u = v*b
        theta = 2*np.pi*y
        r = r if i % 3 == 1 else 1 - (1-r)**4 if i % 3 == 2 else r*r
        s, t = r*np.cos(theta), r*np.sin(theta)
        if max(v, abs(s), abs(t)) <= .2 or 1-r*r <= 1e-7:
            continue
        witness = Witness(tables, np.array([u, v, s, t]))
        margin, err = witness.point_test()
        data.append([margin, u, v, s, t, err])
    data = np.array(sorted(data))
    print("point screen", len(data), "failed", int(np.sum(data[:, 0] <= 0)))
    print("smallest margin, point and residual", np.round(data[0], 8))


def estimate(tables):
    # Stratify near the doublet at small affine distortion and near the disk
    # boundary of the affine metric. Each stratum uses its own volume.
    intervals = [(0., .04), (.04, .2), (.2, .8), (.8, .95), (.95, .995)]
    samples = qmc.Sobol(4, scramble=False).random_base2(6)
    widths, counts, n = [], [], 0
    print("v band, metric radius band, outer sample count, volume/density estimate")
    for v0, v1 in [(0, .2), (.2, .4), (.4, .933)]:
        for r0, r1 in intervals:
            if r1 <= .2 and v1 <= .2:
                continue
            volume = (v1*v1-v0*v0)/2*np.pi*(r1*r1-r0*r0)
            density = []
            for q in samples:
                a, w, z, y = (q + 1/(2*len(samples))) % 1
                v = np.sqrt(v0*v0 + a*(v1*v1-v0*v0))
                u = v*w
                rad = np.sqrt(r0*r0 + z*(r1*r1-r0*r0))
                s, t = rad*np.cos(2*np.pi*y), rad*np.sin(2*np.pi*y)
                if max(v, abs(s), abs(t)) <= .2:
                    density.append(0.)
                    continue
                center = np.array([u, v, s, t])
                trial = Witness(tables, center)
                options = [expand(trial, scale)
                           for scale in (np.ones(4), shape_scale(center))]
                width = max(options, key=np.prod)
                widths.append(width)
                n += 1
                density.append(1/np.prod(2*width) if min(width) > 0 else np.inf)
            integral = volume*np.array(density)
            counts.append(integral)
            print((v0, v1), (r0, r1), np.count_nonzero(density), round(np.mean(integral), 1))
    values = np.sum(counts, axis=0)
    print("nonlocal centers", n)
    print("median widths across sampled strata", np.round(np.median(widths, axis=0), 5))
    print("inverse-volume estimate", np.round(np.mean(values), 1))
    print("split-sample estimates",
          np.round([np.mean(q) for q in np.array_split(values, 2)], 1))


def leaf_probe(tables):
    # Volume-weighted sample of leaves in a deterministic binary subdivision.
    # Empty and local leaves cost no outer certificate. The visited leaves do
    # not cover the domain and their average is a planning estimate only.
    points = qmc.Sobol(4, scramble=False).random_base2(9)
    start = np.array([0., 0., -.995, -.995])
    end = np.array([.933, .933, .995, .995])
    decided = {}
    scale0 = np.ones(4)

    def branch(k, low, high):
        if k in decided:
            return decided[k]
        c = (low+high)/2
        widths = (high-low)/2
        radial_min = np.sum(np.maximum(0., abs(c[2:])-widths[2:])**2)
        if (low[0] > high[1] or radial_min > .995**2 or
                (max(high[:2]) <= .2 and max(abs(c[2:])+widths[2:]) <= .2)):
            return -2
        z = c.copy()
        z[2:] *= min(1., .99 / max(1e-12, np.linalg.norm(c[2:])))
        if max(widths) <= .26:
            trial = Witness(tables, z)
            trial.point = c  # cover the geometric box with this trial
            if trial.test(widths):
                decided[k] = -1
                return -1
        weights = scale0 if max(widths) > .26 else np.sqrt(shape_scale(z))
        direction = int(np.argmax(widths/weights))
        decided[k] = direction
        return direction

    estimates, levels = [], []
    for q in points:
        low = start.copy()
        high = end.copy()
        point = start + ((q + .5/len(points)) % 1)*(end-start)
        k = 1
        for depth in range(33):
            axis = branch(k, low, high)
            if axis < 0:
                estimates.append(0 if axis == -2 else 2**depth)
                levels.append(depth)
                break
            mid = (low[axis]+high[axis])/2
            k *= 2
            if point[axis] >= mid:
                low[axis] = mid
                k += 1
            else:
                high[axis] = mid
        else:
            estimates.append(np.inf)
            levels.append(33)
    print("dyadic sampled paths", len(points), "max depth", max(levels),
          "nonempty sample count", np.count_nonzero(estimates))
    print("estimated outer leaves", np.round(np.mean(estimates), 1))
    print("split-sample estimates",
          np.round([np.mean(q) for q in np.array_split(estimates, 2)], 1))
    print("largest single observation / n", np.round(max(estimates)/len(points), 1))


def main():
    print("NUMERICAL EVIDENCE only. No interval or coverage conclusion.")
    print("Python", sys.version.split()[0], "numpy", np.__version__,
          "scipy", scipy.__version__)
    tables = Tables(8)
    sample(tables)
    for p in [(0, .21, .0085, 0), (.3, .6, .044, .0495), (.9, .93, 0, .43),
              (.1, .3, .45, .2), (.9, .93, -.8, .2)]:
        trial = Witness(tables, np.array(p))
        print("example", p, "isotropic half-width",
              round(expand(trial, np.ones(4))[0], 5))
    estimate(tables)
    leaf_probe(tables)


if __name__ == "__main__":
    main()
