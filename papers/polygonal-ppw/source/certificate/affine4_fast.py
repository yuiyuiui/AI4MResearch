"""Trial construction for five posterior checks. See the corresponding derivation in the paper."""

import argparse
import math
import sys

import flint
import numpy as np
from flint import arb as R, arb_mat as Mat, ctx

from affine4_check import OuterTrial, monomials
from affine4_control import coefficients, corrected_grams, projected_cost, restrict
from affine4_probe import Tables, Witness


# center, common half-width, eta, c, Schur weight
EXAMPLES = [
    (("0", ".21", ".0085", "0"), ".035", ".0009", ".9984", "trace"),
    ((".3", ".6", ".044", ".0495"), ".08", ".008", ".986", "trace"),
    ((".9", ".93", "0", ".43"), ".03", ".01", ".982", "trace"),
    ((".1", ".3", ".45", ".2"), ".1", ".008", ".986", "first"),
    ((".9", ".93", "-.8", ".2"), ".015", ".004", ".993", "trace"),
]


def conversion(degree, stream):
    """Approximate basis change used only to nominate real trial coefficients."""
    # Row basis of affine4_check.Space.
    rows = [(i, j, side) for i, j in monomials(degree) if not (stream and i+j == 0)
            for side in ((1, -1) if j else (0,))]
    where = {v: i for i, v in enumerate(rows)}
    conv = np.zeros((len(rows), len(rows)))
    col = 0
    for j in range(degree+1):
        leg = np.polynomial.legendre.leg2poly(np.eye(j+1)[j])
        for k in range(degree+1-j):
            if stream and not j+k:
                continue
            for side in ((1, -1) if k else (0,)):
                for exponent, value in enumerate(leg):
                    # h^j * P_j(x/h), h=1-y. For k>0 multiply by
                    # y*P_(k-1)^(2j+1,2)(2y-1) from the finite Jacobi sum.
                    for r in range(max(k, 1)):
                        factor, power, shift = value, j-exponent, 0
                        if k:
                            n = k-1
                            factor *= (math.comb(n+2*j+1, r)*math.comb(n+2, n-r)
                                       * (-1)**(n-r))
                            power += n-r
                            shift = r+1
                        for l in range(power+1):
                            if stream and not exponent+l+shift:
                                continue
                            for ep in ((1, -1) if not side and l else (side,)):
                                row = where[exponent, l+shift, ep]
                                conv[row, col] += factor*math.comb(power, l)*(-1)**l
                col += 1
    assert col == len(rows) and np.all(np.isfinite(conv))
    return conv


def candidates(tables, maps, point):
    zmap, pmap = maps
    w = Witness(tables, np.array([float(x) for x in point]))
    z = (zmap @ w.trial_columns).T
    psi = (pmap @ w.stream_columns).T
    assert np.all(np.isfinite(z)) and np.all(np.isfinite(psi))
    # Every finite binary float is an admissible coefficient. No accuracy,
    # eigenvalue ordering or continuous bound is inferred from this solve.
    return Mat(z.tolist()), Mat(psi.tolist())


def verify(outer, z, psi, data):
    center, width, eta, c, weight = data
    center = list(map(R, center))
    half, eta, c = map(R, (width, eta, c))
    assert all(abs(x)+half < 1 for x in center[:2])
    dlow = 1 - sum((abs(x)+half)**2 for x in center[2:])
    assert dlow > 0
    fk = R.pi()*R("2.4048")**2*dlow.sqrt()/2
    assert R(".5") < c < 1
    for h in (R(".5"), c):
        assert 1 - R("3.5")*h + R("2.5")*(1+eta)*h*h < 0
    box = [(x-half, 2*half) for x in center]
    kin, mas = restrict(outer, z)
    grams = corrected_grams(outer, z, center, supplied=psi)
    diagnostic = []
    for row in coefficients(box, kin, mas):
        raw, scaled = row[:6], row[6:14]
        m2e, e, dm = row[14:]
        assert m2e > 0 and e > 0 and dm > 0
        assert e < 2*fk*dm
        cost = projected_cost(scaled, raw, grams)
        assert cost < eta*m2e
        d = Mat(3, 3)
        for term, k in zip(scaled[:6], kin):
            d += k*term
        for term, m in zip(scaled[6:], mas):
            d -= m*(term*R("2.5")*c)
        assert d[0, 0] < 0
        assert weight in ("first", "trace")
        test = d[1, 1] - d[0, 1]**2/d[0, 0]
        if weight == "trace":
            test += d[2, 2] - d[0, 2]**2/d[0, 0]
        assert test < 0
        diagnostic.append((cost/m2e, e/dm, d[0, 0], test))
    assert len(diagnostic) == 72
    return [max(float(value.upper()) for value in col) for col in zip(*diagnostic)]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--refined", action="store_true")
    opts = p.parse_args()
    ctx.threads = 1
    ctx.prec = 224 if opts.refined else 192
    print("Python", sys.version.split()[0], "python-flint", flint.__version__,
          "bits", ctx.prec, "threads", ctx.threads)
    print("diagnostic upper endpoints for eta, Q, pivot and signed Schur test")
    tables = Tables(8)
    maps = conversion(6, False), conversion(10, True)
    outer = OuterTrial()
    for i, data in enumerate(EXAMPLES):
        z, psi = candidates(tables, maps, data[0])
        diagnostic = verify(outer, z, psi, data)
        print(i+1, data[0], data[1], " ".join("%.8g" % x for x in diagnostic))
    print("PASS for the five listed boxes of the manuscript only")


if __name__ == "__main__":
    main()
