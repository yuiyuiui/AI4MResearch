"""Posterior box check on the actual quadrilateral. See the corresponding derivation in the paper."""

import argparse
import sys

import flint
from flint import arb as R, arb_mat as Mat, ctx

from affine4_check import OuterTrial, bernstein, delta, matrix, metric


DEGREES = (5, 2, 1, 1)


def entries_at(center, ep):
    u, v, s, t = center
    mu = 1 + ep*u
    return ((1+s)*mu - 2*ep*t*v + (1-s)*v*v/mu, ep*t - (1-s)*v/mu, (1-s)/mu)


def restrict(outer, z):
    k, m = [], []
    for ep in (1, -1):
        ref = outer.ref[ep]
        k.extend(z*matrix(row)*z.transpose() for row in ref[0])
        m.append(z*matrix(ref[1])*z.transpose())
    return k, m


def corrected_grams(outer, z, center, supplied=None):
    """Apply one stream projection to all eight columns at once."""
    w = Mat([z.tolist()[0]])
    gram = outer.space.gram
    rhs = None
    info = []
    for i, ep in enumerate((1, -1)):
        x, y, _, primitive, sx, sy = map(matrix, outer.space.triangles[ep])
        dx = Mat(8, x.ncols())
        dy = Mat(8, x.ncols())
        wx, wy, integral = w*x, w*y, w*primitive
        for j in range(x.ncols()):
            dx[3*i, j] = wx[0, j]
            dx[3*i+1, j] = wy[0, j]
            dy[3*i+1, j] = wx[0, j]
            dy[3*i+2, j] = wy[0, j]
            dx[6+i, j] = integral[0, j]
        if supplied is None:
            aa, ab, bb = entries_at(center, ep)
            term = (sy*gram*(dx*bb-dy*ab).transpose()
                    + sx*gram*(dx*ab-dy*aa).transpose())*ep
            rhs = term if rhs is None else rhs + term
        info.append((ep, dx, dy, sx, sy))

    if supplied is None:
        psi = outer.system(center)[2].solve(rhs).transpose()
    else:
        psi = supplied
    result = []
    for ep, dx, dy, sx, sy in info:
        rx = dx - psi*sy*ep
        ry = dy + psi*sx*ep
        cross = rx*gram*ry.transpose()
        result.append((rx*gram*rx.transpose(), cross + cross.transpose(),
                       ry*gram*ry.transpose()))
    return result


def projected_cost(rows, hvals, grams):
    cost = R(0)
    r = Mat([list(rows)])
    for i, (xx, xy, yy) in enumerate(grams):
        aa, ab, bb = hvals[3*i:3*i+3]
        det = aa*bb - ab*ab
        assert aa > 0 and det > 0
        cost += ((r*xx*r.transpose())[0, 0]*bb - (r*xy*r.transpose())[0, 0]*ab
                 + (r*yy*r.transpose())[0, 0]*aa)/det
    return cost


def trial_form(rows, kin, mas, c):
    d = Mat(3, 3)
    for a, col in zip(rows[:6], kin):
        d += col*a
    for a, col in zip(rows[6:], mas):
        d -= col*(a*c*R("2.5"))
    assert d[0, 0] < 0
    return d[0, 0], d[1, 1] + d[2, 2] - (d[0, 1]**2 + d[0, 2]**2)/d[0, 0]


def coefficients(box, kin, mas):
    data = [metric(ep) for ep in (1, -1)]
    g = [entry for row in data for entry in row[:3]]
    mu = [row[3] for row in data]
    m = sum(q*b[0, 0] for q, b in zip(mu, mas))
    e = sum(q*b[0, 0] for q, b in zip(g, kin))
    powers = g + [m*x for x in g] + [e*x for x in mu] + [m*m*e, e, delta*m]
    return zip(*(bernstein(h, box, degrees=DEGREES)[1] for h in powers))


def run():
    center = [R(0), R(".21"), R(".0085"), R(0)]
    half = R(".035")
    box = [(x - half, 2*half) for x in center]
    c = R(".9984")
    eta = R(".0009")
    assert 1 - R("3.5")*c + R("2.5")*c*c*(1+eta) < 0
    assert R("2.4048")**2 * R(".92").sqrt() > R("1.75") * R.pi()
    assert sum((abs(x)+half)**2 for x in center[2:]) < R(".08")
    outer = OuterTrial()
    z, _ = outer.construct(center)
    kin, mas = restrict(outer, z)
    grams = corrected_grams(outer, z, center)
    diagnostics = []
    for row in coefficients(box, kin, mas):
        raw, scaled = row[:6], row[6:14]
        m2e, e, dm = row[14:]
        assert m2e > 0 and dm > 0 and e > 0
        assert e < R("1.1")*R.pi()**2*dm
        cost = projected_cost(scaled, raw, grams)
        assert cost < eta*m2e
        pivot, trace = trial_form(scaled, kin, mas, c)
        assert trace < R("-.01")
        diagnostics.append((cost/m2e, e/dm, pivot, trace))
    assert len(diagnostics) == 72
    print("degree", DEGREES, "rows", len(diagnostics),
          "center (0,.21,.0085,0) half .035 c .9984")
    print("strict bounds: eta < .0009, Q < 1.1*pi^2, pivot < 0, trace < -.01")
    print("diagnostic upper endpoints", *(("%.9g" % max(float(x.upper()) for x in col))
          for col in zip(*diagnostics)))
    print("PASS for the enlarged box of the manuscript only")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refined", action="store_true")
    args = parser.parse_args()
    ctx.threads = 1
    ctx.prec = 224 if args.refined else 192
    print("Python", sys.version.split()[0], "python-flint", flint.__version__,
          "bits", ctx.prec, "threads", ctx.threads)
    run()
