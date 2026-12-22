"""Square-region check with fixed rational coefficients and Fourier moments.

No interval linear solves and no candidate generator are needed for this check.
The Bernstein transforms after upward rounding use integer arithmetic.
"""

from functools import cache
from itertools import product
from math import comb, lcm
from pathlib import Path
import sys

import flint
from flint import arb as R, acb as C, arb_mat as Mat, ctx

if not __debug__:
    raise RuntimeError("Keep assertions enabled")
ctx.prec = 192
ctx.threads = 1
PI = R.pi()
H = PI/2
I = C(0, 1)
UNIT = (C(1), I, C(-1), -I)
DEN = 1 << 24
ROUND = 1 << 50
A0 = PI*PI
ZERO = (0, 0, 0, 0)
LIN = [tuple(int(i == j) for i in range(4)) for j in range(4)]
POSITIONS = [(i, j) for i in range(8) for j in range(8-i)]
NM = len(POSITIONS)
TOTAL = NM + 10


@cache
def line(p, k):
    """Integral over [0,1] of x^p exp(i*k*pi*x/2)."""
    if not k:
        return C(1)/(p+1)
    return (UNIT[k % 4] - (p*line(p-1, k) if p else C(1)))/(I*k*H)


@cache
def edge(p, q, k):
    return sum((-1)**j*comb(p, j)*line(q+j, k) for j in range(p+1))


@cache
def moment(p, q, k, l):
    """Integral over T of x^p y^q exp(i*pi*(k*x+l*y)/2)."""
    if not k:
        return C(0) if p % 2 else 2*edge(p+1, q, l)/(p+1)
    f = UNIT[k % 4]*edge(p, q, l-k) - (-1)**p*UNIT[-k % 4]*edge(p, q, l+k)
    if p:
        f -= p*moment(p-1, q, k, l)
    return f/(I*k*H)


def add(*polys):
    result = {}
    for poly in polys:
        for key, x in poly.items():
            result[key] = result[key]+x if key in result else x
    return result


def scale(p, n):
    return {q: x*n for q, x in p.items()}


def plus(k, l):
    return tuple(i+j for i, j in zip(k, l))


def multiply(p, q):
    result = {}
    for k, x in p.items():
        for l, y in q.items():
            r = plus(k, l)
            result[r] = result[r]+x*y if r in result else x*y
    return result


def wave(k, l, sine=False):
    coeff = -I/2 if sine else C(1)/2
    return {(0, 0, k, l): coeff, (0, 0, -k, -l): -coeff if sine else coeff}


def eigenfunctions():
    h = R(2).sqrt()
    cols = [{(i, j, 0, 0): C(1)} for i, j in POSITIONS]

    def add_triple(f):
        cols.append(f)
        for axis in (2, 3):
            cols.append({k: v*I*H*k[axis] for k, v in f.items()})

    add_triple(scale(add(wave(2, 0), wave(0, 2)), 1/h))
    x = {(1, 0, 0, 0): C(1)}
    cols.append(scale(add(scale(wave(2, 0, True), 1/PI), multiply(x, wave(0, 2))), 1/h))
    for sign in (1, -1):
        add_triple(scale(multiply(wave(2, 2*sign, True), wave(1, -sign)), h))
    assert len(cols) == TOTAL
    return cols


def grams():
    def scalar(a, b):
        ab = multiply(a, b)
        value = sum(v*moment(*key) for key, v in ab.items())
        assert value.imag.contains(0) and value.real.rad() < R("1e-40")
        return value.real

    cols = eigenfunctions()
    return Mat([[scalar(a, b) for b in cols] for a in cols])


def corrections():
    data = Path(__file__).with_name("affine4_square_coeff.txt").read_text("ascii")
    lines = [[int(x) for x in line.split()] for line in data.splitlines()]
    assert len(lines) == 16
    assert all(len(x) == (25 if i < 12 else 63) for i, x in enumerate(lines))
    rows = {}
    for ep in (1, -1):
        for i, row in enumerate(lines):
            seq = iter(row)
            block, slot = divmod(i, 4)
            stream = block == 3
            table = {}
            for d in range(int(stream), 8 if stream else 5):
                for p in range(d+1):
                    q = d-p
                    a = next(seq)
                    if q:
                        b = next(seq)
                        if ep < 0:
                            a = b
                    table[p, q] = a
            assert next(seq, None) is None
            rows[ep, block, slot] = table
    for (ep, i, j), table in rows.items():
        sign_c = (1, -1, -1, 1)[i]*(-1, -1, 1, 1)[j]
        sign_x = (1, -1, -1, -1)[i]*(1, -1, 1, -1)[j]
        for (p, q), n in table.items():
            assert (-1)**p*n == sign_c*rows[-ep, i, j][p, q]
            assert (-1)**p*n == sign_x*rows[ep, (0, 2, 1, 3)[i], j][p, q]
            if q == 0:
                assert n == rows[-ep, i, j][p, q]
    return rows


def vector(trig):
    return Mat([[int(i == NM+trig) for i in range(TOTAL)]])


def corrected(table, form):
    d = {}
    for (x, y), c in table.items():
        factor = [(0, 0, 1)] if form[:1] == "s" else (
            (0, 0, 1), (0, 1, -2), (0, 2, 1), (2, 0, -1))
        for a, b, m in factor:
            i, j = x+a, y+b
            v = R(c*m)/DEN
            if form in ("x", "sx"):
                v, i = v*i, i-1
            elif form in ("y", "sy"):
                v, j = v*j, j-1
            elif form == "int":
                v, i = v/(i+1), i+1
            else:
                assert form == "f"
            if i >= 0 and j >= 0:
                assert (i, j) in POSITIONS
                d[i, j] = d.get((i, j), 0)+v
    return Mat([[d.get(key, 0) for key in POSITIONS]+[0]*10])


def product_table(p, q, gram):
    left = Mat([v.entries() for v in p.values()])
    right = Mat([v.entries() for v in q.values()])
    cross = left*gram*right.transpose()
    out = {}
    for i, k in enumerate(p):
        for j, h in enumerate(q):
            s = plus(k, h)
            out[s] = out.get(s, 0)+cross[i, j]
    return out


def expressions():
    gram, corr = grams(), corrections()
    one = {ZERO: R(1)}
    u, v, s, t = [{key: R(1)} for key in LIN]
    mul = multiply
    neg = lambda x: scale(x, -1)
    sq = lambda x: mul(x, x)
    delta = add(one, neg(sq(u)))
    det = add(one, neg(sq(s)), neg(sq(t)))
    lam = scale(add(one, scale(add(sq(u), sq(v)), R(1)/10),
                    scale(sq(s), -R(9)/20), scale(sq(t), -R(1)/5)), A0)
    E = {(i, j): {} for i in range(3) for j in range(i, 3)}
    cost, e, m = {}, {}, {}
    for ep in (1, -1):
        mu, other = add(one, scale(u, ep)), add(one, scale(u, -ep))
        a = add(mul(mul(add(one, s), mu), delta),
                scale(mul(mul(t, v), delta), -2*ep),
                mul(mul(add(one, neg(s)), sq(v)), other))
        h = mul(add(one, neg(s)), other)
        b = add(scale(mul(t, delta), ep), neg(mul(v, h)))
        base = [0, 4, 7] if ep == 1 else [0, 7, 4]

        def fixed(i, tag, index):
            fields = {key: corrected(corr[ep, i, j], tag) for j, key in enumerate(LIN)}
            if index is not None:
                fields[ZERO] = vector(index)
            return fields

        f = [fixed(i, "f", k) for i, k in enumerate(base)]
        x = [fixed(i, "x", k+1) for i, k in enumerate(base)]
        y = [fixed(i, "y", k+2) for i, k in enumerate(base)]

        def inner(p, q):
            return product_table(p, q, gram)

        for i, j in E:
            stiff = add(mul(a, inner(x[i], x[j])), mul(h, inner(y[i], y[j])),
                        mul(b, add(inner(x[i], y[j]), inner(y[i], x[j]))))
            mass = mul(mu, inner(f[i], f[j]))
            E[i, j] = add(E[i, j], stiff, scale(mul(mul(lam, delta), mass), -R(5)/2))
            if i == j == 0:
                e, m = add(e, stiff), add(m, mass)
        xx = add({ZERO: vector(1)+vector(3)*A0},
                 scale(fixed(3, "sy", None), ep),
                 neg(mul(mul(lam, mu), fixed(0, "int", 3))))
        yy = add({ZERO: vector(2)}, scale(fixed(3, "sx", None), -ep))
        cost = add(cost, mul(h, inner(xx, xx)), scale(mul(b, inner(xx, yy)), -2),
                   mul(a, inner(yy, yy)))

    def entry(i, j):
        return scale(add(mul(E[0, i], E[0, j]), neg(mul(E[0, 0], E[i, j]))),
                     R(2)/(3*A0*A0))

    pivot = scale(E[0, 0], 1/A0)
    low = add(scale(e, 1/A0), scale(mul(delta, m), -R(6)/5))
    scalar = add(mul(det, e), scale(mul(mul(mul(det, delta), lam), m), -R(7)/2),
                 scale(cost, R(5)/2))
    polar = add(mul(add(scale(one, R(1)/2), neg(t)), entry(1, 1)),
                mul(add(scale(one, R(1)/2), t), entry(2, 2)),
                scale(mul(s, entry(1, 2)), -2))
    return [
        ("quadratic", scale(scalar, 1/A0), True, -70),
        ("schur", polar, True, -41),
        ("pivot", pivot, False, -1446000),
        ("trial", low, False, -185000)
    ]


def controls(p, deg, ls, lt, vanish, threshold):
    # Substitute u=rho*v, v=V/5, s=ls*S/5, t=lt*T/5.
    # Round each power coefficient upwards, then use only nonnegative
    # conversion weights and exact integer arithmetic.
    vals = {}
    for (i, j, k, m), v in p.items():
        key = (i, i+j, k, m)
        assert key not in vals
        r = v*(ls**k)*(lt**m)*ROUND/5**(i+j+k+m)
        if vanish and max(key[1:]) <= 1:
            assert r.contains(0)
            continue
        upper = int(r.upper().ceil().unique_fmpz())+1
        assert r < upper
        vals[key] = upper
    denominator = ROUND
    for axis, n in enumerate(deg):
        scale = lcm(*(comb(n, j) for j in range(n+1)))
        denominator *= scale
        new = {}
        for key, val in vals.items():
            j = key[axis]
            a = val*(scale//comb(n, j))
            for i in range(j, n+1):
                target = key[:axis]+(i,)+key[axis+1:]
                new[target] = new.get(target, 0)+a*comb(i, j)
        vals = new
    largest = None
    for key in product(*(range(n+1) for n in deg)):
        z = vals.get(key, 0)
        if vanish and max(key[1:]) <= 1:
            assert z == 0
        else:
            assert 10**6*z < threshold*denominator, (deg, key, z, denominator)
            if largest is None or z > largest:
                largest = z
    return largest/denominator


def run():
    print("Python", sys.version.split()[0], "python-flint", flint.__version__,
          "bits", ctx.prec, "threads", ctx.threads)
    print("fixed coefficient denominator", DEN, "upward denominator", ROUND)
    for name, p, vanish, threshold in expressions():
        deg = tuple(map(max, zip(*((i, i+j, k, m) for i, j, k, m in p))))
        values = [controls(p, deg, a, b, vanish, threshold)
                  for a, b in product((1, -1), repeat=2)]
        print(name, deg, "strict upper", threshold, "e-6",
              "diagnostic", *("%.10g" % v for v in values))
    print("PASS rational trials with Fourier moments on the local region")


if __name__ == "__main__":
    run()
