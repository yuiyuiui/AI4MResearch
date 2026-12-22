"""Enclose the finite real Schwarz-Christoffel edge integrals and derivatives."""
from functools import lru_cache

from flint import arb, arb_mat, ctx
from mpmath import mp

from geom import n, check

ctx.prec = 240
ctx.threads = 1
mp.dps = 85
M = 42
R = arb('3.5')
tau = arb('1e-52')
tail = arb('1e-37')
check(8**7 * (tau + 8 * R**(-2*M)) / (1 - 1/R) < tail)
noise = arb(0, tail.upper())
check(noise.contains(tail) and noise.contains(-tail))

half = arb(1) / 2
u = arb(4).atan() / arb.pi()
beta = [-half]*3 + [arb(0)]*12 + [-u, 2*u, half-u]
beta += beta[::-1]
corners = [j for j in range(n) if not beta[j].is_zero()]
check(sum(abs(t) for t in beta) < 6)
check(all(-1 < b < 1 for b in beta))


def dyadic(a):
    return arb(str(a)).mid()


@lru_cache(None)
def rule(i, j):
    """Weight (1+t)^a (1-t)^b. Index -1 denotes no endpoint weight."""
    a = beta[i] if i >= 0 else arb(0)
    b = beta[j] if j >= 0 else arb(0)
    # Only a proposal. All moments used in the proof are checked below.
    x, w = mp.gauss_quadrature(M, 'jacobi', mp.mpf(b.str(78, radius=False)),
                              mp.mpf(a.str(78, radius=False)))
    x, w = list(map(dyadic, x)), list(map(dyadic, w))
    check(len(x) == len(w) == M)
    check(all(-1 < t < 1 for t in x) and all(t > 0 for t in w))
    old = arb(0)
    cur = arb(2)**(1+a+b) * (1+a).gamma() * (1+b).gamma() / (2+a+b).gamma()
    check(cur + sum(w) < 8)
    v = w
    for k in range(2*M):
        check(abs(sum(v) - cur) < tau)
        old, cur = cur, ((a-b)*cur + k*old) / (k+a+b+2)
        v = [s*t for s, t in zip(x, v)]
    return tuple(zip(x, w))


def edge(x, i):
    """Integrate on [x_i,x_(i+1)]. Outside-knot derivatives share the nodes."""
    length = arb(0)
    grad = [arb(0)] * n
    work = [(x[i], x[i+1], i, i+1, 0)]
    while work:
        left, right, a, b, depth = work.pop()
        check(depth < 30)
        mid, h = (right+left)/2, (right-left)/2
        check(h > 0)
        if any(not (4*h < abs(mid-x[j])) for j in corners if j != a and j != b):
            work.extend([(left, mid, a, -1, depth+1), (mid, right, -1, b, depth+1)])
            continue

        # Factor each smooth distance as |d| (1 + (h/d)t).
        terms = []
        scale = h
        for j in corners:
            if j == a or j == b:
                scale *= h**beta[j]
            else:
                d = mid - x[j]
                scale *= abs(d)**beta[j]
                terms.append((h/d, beta[j], j, d))
        extras = [k for k, (_, _, j, _) in enumerate(terms) if j not in (i, i+1)]
        sums = [arb(0)] * len(terms)
        total = arb(0)
        for t, weight in rule(a, b):
            factors = [1+r*t for r, _, _, _ in terms]
            value = weight
            for f, (_, p, _, _) in zip(factors, terms):
                value = value * f**p
            total += value
            for k in extras:
                sums[k] += value / factors[k]
        length += scale * (total + noise)
        for k in extras:
            _, p, j, d = terms[k]
            grad[j] -= scale * p * (sums[k] + noise) / d

    check(length > 0)
    # Translation invariance and homogeneity of degree -1.
    moment = sum((x[j] - x[i])*grad[j] for j in corners)
    grad[i+1] = (-length - moment) / (x[i+1] - x[i])
    grad[i] = -sum(grad)
    return length, grad


def lengths(x):
    data = [edge(x, i) for i in range(n-1)]
    return [v for v, g in data], arb_mat([g for v, g in data])
