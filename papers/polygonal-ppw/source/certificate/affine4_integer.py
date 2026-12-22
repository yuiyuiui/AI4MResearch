"""Exact integer posterior test of the exterior leaves in affine4_tree.txt.

Independent partition, geometry, integration, interpolation and sign calculations.
Reuses only the floating proposal machinery. The square region is checked apart.
"""

import os

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
             "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[name] = "1"

import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, isqrt, lcm, prod
from pathlib import Path
import sys
import time

import flint
from flint import ctx, fmpz_mat as Z
import numpy as np

from affine4_probe import Tables, Witness
from affine4_fast import conversion
from affine4_cover import nominate


if not __debug__:
    raise RuntimeError("Keep assertions enabled")
ctx.threads = 1
W = 2**32
P = 2**46
J = factorial(20)
LX = lcm(*range(1, 10))
PI = F("3.141592653589793")
ZERO = F("2.4048")
STEPS = (5, 2, 1, 1)
KN = list(product(*(range(n+1) for n in STEPS)))
PAIR = [(i, j) for i in range(3) for j in range(i, 3)]
BOUND = F(933, 1000)
RAD = F(199, 200)
ROOT = ((F(0), BOUND), (F(0), BOUND), (-RAD, RAD), (-RAD, RAD))


def constants():
    def atan(n, terms):
        return sum(F((-1)**i, (2*i+1)*n**(2*i+1)) for i in range(terms))

    # Machin's identity and alternating partial sums.
    assert PI < 16*atan(5, 14) - 4*atan(239, 5)
    assert 16*atan(5, 15) - 4*atan(239, 6) < F(22, 7)
    # J_1(x) > 0 up to ZERO from its first two terms. J_0 decreases.
    assert ZERO**2 < 8
    a = ZERO**2/4
    assert sum((-a)**i/factorial(i)**2 for i in range(10)) > 0
    assert ZERO**4*F(92, 100) > (F(7, 4)*F(22, 7))**2
    assert F(28, 3)/(1+BOUND)**2 < F(5, 2)
    assert F(16, 9) + 256*(1-RAD)/(1+RAD) < F(5, 2)


def partition():
    source = Path(__file__).with_name("affine4_tree.txt").read_text("ascii").strip()
    stack = [(ROOT, 0)]
    counts = Counter()
    volume = F(0)
    exterior = []
    deepest = crossed = 0
    min_det = F(1)
    for token in source:
        box, depth = stack.pop()
        deepest = max(deepest, depth)
        assert all(a < b for a, b in box)
        if token in "0123":
            j = int(token)
            a, b = box[j]
            c = (a+b)/2
            for cut in ((c, b), (a, c)):
                stack.append((box[:j]+(cut,)+box[j+1:], depth+1))
            continue
        volume += F(1, 2**depth)
        counts[token] += 1
        if token == "X":
            assert box[0][0] > box[1][1]
        elif token == "R":
            assert sum(0 if a <= 0 <= b else min(a*a, b*b)
                       for a, b in box[2:]) >= RAD**2
        elif token == "S":
            assert box[1][1] <= F(1, 5)
            assert all(-F(1, 5) <= a < b <= F(1, 5) for a, b in box[2:])
        else:
            assert token in ("A", "D")
            det = 1 - sum(max(a*a, b*b) for a, b in box[2:])
            if token == "A":
                assert det > 0
                min_det = min(det, min_det)
            elif det <= 0:
                crossed += 1
            exterior.append((box, token))
    assert not stack and volume == 1
    assert len(source) == 2*sum(counts.values())-1
    print("prefix length", len(source), "max depth", deepest, "total volume", volume)
    print("leaf counts", dict(sorted(counts.items())))
    print("min A determinant", min_det, "D boxes reaching d <= 0", crossed)
    return exterior


def knots(box):
    # A common denominator for all rational interpolation knots.
    den = lcm(*(v.denominator*n for n, pair in zip(STEPS, box) for v in pair))
    corners = []
    for (a, b), n in zip(box, STEPS):
        left, step = a*den, (b-a)*den/n
        assert left.denominator == step.denominator == 1
        corners.append([int(left + i*step) for i in range(n+1)])
    return den, corners


def anchor(den, ends):
    # Floor lower bounds to units of 1/W. All operations use integers.
    u, v, s, t = [(a[0], a[-1]) for a in ends]
    det = den*den - max(map(abs, s))**2 - max(map(abs, t))**2
    lower = 0
    if det > 0:
        a = W*PI*ZERO**2/(2*den)
        lower = isqrt(det*a.numerator**2)//a.denominator
    m, n = sum(u), sum(v)
    for dx, dy in product((-1, 1), repeat=2):
        x, y = m+2*dx*den, 2*dy*den-n
        support = [x*den, -x*den]
        for i, j, ep in product(u, v, (-1, 1)):
            support.append(x*j + y*(i+ep*den))
        span = max(support) - min(support)
        assert span > 0
        energy = min(x*x*(den+i) + 2*x*y*j + y*y*(den-i)
                     for i, j in product(s, t))
        lower = max(lower, W*PI**2*den*energy//(span*span))
    assert lower > 0 and isinstance(lower, int)
    return lower


def inverse_grid():
    # Sample at i/n on all axes. Invert the exact integer collocation matrix.
    scale = prod(n**n for n in STEPS)
    coll = Z([[prod(comb(n, j)*i**j*(n-i)**(n-j)
                   for n, i, j in zip(STEPS, a, b)) for b in KN] for a in KN])
    q, denom = coll.inv().numer_denom()
    eye = Z([[int(a == b) for b in KN] for a in KN])
    assert denom > 0 and q*coll == eye*denom
    return q*scale


# A different polynomial ordering from the candidate coefficient array.
M9 = [(i, j) for i in range(10) for j in range(10-i)]


def moment(i, j):
    if i % 2:
        return 0
    return 2*factorial(i)*factorial(j)*(J//factorial(i+j+2))


G = Z([[moment(i+a, j+b) for a, b in M9] for i, j in M9])


def read_modes(data, primal):
    # Input is a list of rows, one per candidate polynomial. Decode the
    # coupled trace in the prescribed order and snap coefficients to 1/P.
    rows = {}
    limit = 6 if primal else 10
    for ep in (1, -1):
        table = []
        for source in data:
            raw = iter(source)
            terms = Counter()
            for total in range(int(not primal), limit+1):
                for x in range(total+1):
                    y = total-x
                    pair = [next(raw)] if y == 0 else [next(raw), next(raw)]
                    value = round(P*float(pair[0 if ep > 0 else -1]))
                    if primal:
                        terms[x, y] += value
                        terms[x, y+1] -= 2*value
                        terms[x, y+2] += value
                        terms[x+2, y] -= value
                    else:
                        terms[x, y] = value
            assert next(raw, None) is None
            table.append(terms)
        rows[ep] = table
    for a, b in zip(rows[1], rows[-1]):
        assert all(a[i, 0] == b[i, 0] for i in range(limit+1))
    return rows


def powers(table, x, y):
    return [[f[i+x, j+y]*(i+1)**x*(j+1)**y for i, j in M9] for f in table]


def matrices(trial, stream):
    # All primal integrals are in units of 1/(J P^2).
    modes = read_modes(trial, True)
    psi = read_modes(stream, False) if stream is not None else None
    ks, ms, flux = [], [], []
    for h, ep in enumerate((1, -1)):
        table = modes[ep]
        f = Z(powers(table, 0, 0))
        dx, dy = powers(table, 1, 0), powers(table, 0, 1)
        p = Z(dx+dy)
        mass = f*G*f.transpose()
        deriv = p*G*p.transpose()
        ms.append([int(mass[i, j]) for i, j in PAIR])
        ks.append([int(deriv[i, j]) for i, j in PAIR])
        ks.append([int(deriv[i, j+3]+deriv[i+3, j]) for i, j in PAIR])
        ks.append([int(deriv[i+3, j+3]) for i, j in PAIR])
        if psi is None:
            continue
        # Scale field coefficients by the extra LX to clear the primitive.
        rx = [[-ep*v*LX for v in row] for row in powers(psi[ep], 0, 1)]
        ry = [[ep*v*LX for v in row] for row in powers(psi[ep], 1, 0)]
        for k, (i, j) in enumerate(M9):
            rx[3*h][k] += LX*dx[0][k]
            rx[3*h+1][k] += LX*dy[0][k]
            ry[3*h+1][k] += LX*dx[0][k]
            ry[3*h+2][k] += LX*dy[0][k]
            if i:
                rx[6+h][k] += (LX//i)*table[0][i-1, j]
        block = Z(rx+ry)
        q = block*G*block.transpose()
        xx = Z([[q[i, j] for j in range(8)] for i in range(8)])
        xy = Z([[q[i+8, j]+q[i, j+8] for j in range(8)] for i in range(8)])
        yy = Z([[q[i+8, j+8] for j in range(8)] for i in range(8)])
        flux.append((xx, xy, yy))
    return ks, ms, flux


def controls(den, samples, ks, ms, transform, residual):
    # Evaluate at all 72 knots. Each column contains a fixed common positive
    # scale across all knots. Interpolate only AFTER multiplying polynomials.
    values = []
    for u, v, s, t in product(*samples):
        delta = den*den - u*u
        mus = [den+u, den-u]
        raw = []
        for ep in (1, -1):
            factor = den-ep*u
            aa = ((den+s)*(den+ep*u)-2*ep*t*v)*delta + (den-s)*v*v*factor
            ab = (ep*t*delta - (den-s)*v*factor)*den
            bb = (den-s)*factor*den*den
            raw += [aa, ab, bb]
        if not residual:
            values.append(raw + [delta*mu*den for mu in mus])
            continue
        m = sum(mu*z[0] for mu, z in zip(mus, ms))
        e = sum(a*z[0] for a, z in zip(raw, ks))
        row = [a*den**2 for a in raw]
        row += [a*m*den for a in raw]
        row += [mu*e*den for mu in mus]
        row += [m*m*e, e*den**2, delta*m*den**3]
        values.append(row)
    return (transform*Z(values)).tolist()


def diagonal(values, gram):
    # diag(X G X^T) using an exact integer product and rowwise inner products.
    x = Z(values)
    return [sum(a*b for a, b in zip(r, h)) for r, h in zip(values, (x*gram).tolist())]


def residual_checks(rows, flux, lower, proposal):
    eta, z, c = proposal
    assert all(type(v) is int for v in (eta, z, c, lower))
    assert 0 < z < c < W and eta >= 0
    for r in (z, c):
        y = F(r, W)
        assert 1-F(7, 2)*y+F(5, 2)*(1+F(eta, W))*y*y < 0
    vals = [row[6:14] for row in rows]
    terms = []
    for j, trio in zip((0, 3), flux):
        costs = []
        for row, xx, xy, yy in zip(rows, *(diagonal(vals, g) for g in trio)):
            a, b, h = row[j:j+3]
            det = a*h-b*b
            num = h*xx-b*xy+a*yy
            assert a > 0 and h > 0 and det > 0 and num >= 0
            costs.append((num, det))
        terms.append(costs)
    assert len(terms) == 2 and all(len(t) == len(KN) for t in terms)
    for row, (a, b), (x, y) in zip(rows, *terms):
        m2e, e, dm = row[14:]
        assert m2e > 0 and e > 0 and dm > 0
        assert lower*dm > z*e
        assert W*(a*y+b*x) < eta*m2e*LX*LX*b*y
    return vals, c


def schur(vals, ks, ms, level, weight):
    x, y = weight
    assert all(type(v) is int for v in (x, y, level))
    assert x*x+y*y <= W*W
    matrix = Z([[2*W*v for v in row] for row in ks]
               + [[-5*level*v for v in row] for row in ms])
    rows = Z(vals)*matrix
    assert rows.nrows() == 72 and rows.ncols() == 6
    for a, b, c, d, h, e in rows.tolist():
        assert a < 0
        assert (W+x)*(b*b-a*d) + 2*y*(b*c-a*h) + (W-x)*(c*c-a*e) < 0


def run():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--pilot", action="store_true")
    args.add_argument("--seconds", type=int, default=420)
    opt = args.parse_args()
    end = time.monotonic()+opt.seconds
    print("Python", sys.version.split()[0], "python-flint", flint.__version__,
          "threads", ctx.threads, "coefficient denominator", P)
    constants()
    exterior = partition()
    transform = inverse_grid()
    tables = Tables(8)
    trial_map, stream_map = conversion(6, False), conversion(10, True)
    count = Counter()
    for i, (box, kind) in enumerate(exterior, 1):
        if time.monotonic() >= end:
            raise RuntimeError(("incomplete", i, box, count))
        if opt.pilot and i % 64 and i > 2:
            continue
        den, samples = knots(box)
        lower = anchor(den, samples)
        # Only trial and scalar proposals use the floating libraries.
        center = np.array([float((a+b)/2) for a, b in box])
        half = np.array([float((b-a)/2) for a, b in box])
        point = center.copy()
        point[2:] *= min(1., .99/max(1e-12, np.linalg.norm(point[2:])))
        w = Witness(tables, point)
        nom = nominate(w, center, half, lower/W)
        assert nom is not None and nom[0] == kind, (i, box, kind, nom)
        _, weight, param = nom
        trial = (trial_map @ w.trial_columns).T
        stream = (stream_map @ w.stream_columns).T if kind == "A" else None
        ks, ms, flux = matrices(trial, stream)
        rows = controls(den, samples, ks, ms, transform, kind == "A")
        assert len(rows) == len(KN)
        if kind == "A":
            vals, level = residual_checks(rows, flux, lower, param)
        else:
            assert kind == "D"
            vals, level = rows, lower
        schur(vals, ks, ms, level, weight)
        count[kind] += 1
        if i % 2048 == 0:
            print("exterior position", i, dict(sorted(count.items())), flush=True)
    print("verified", dict(sorted(count.items())))
    if opt.pilot:
        print("PASS integer sample only")
    else:
        assert sum(count.values()) == len(exterior)
        print("PASS integer exterior and rational partition. Square checked separately.")


if __name__ == "__main__":
    run()
