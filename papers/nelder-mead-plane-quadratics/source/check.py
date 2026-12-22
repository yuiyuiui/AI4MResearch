"""Exact enumeration for the finite return lemma. Run with Python 3.10+."""
from collections import Counter
from math import gcd


# A vertex stores six integers and a mask of the tight inequalities in
# the full space. Dividing the first five entries by the sixth (z > 0)
# gives (U, V, W, a, b)/(A*Phi_start), where A is twice the current area
# and Phi_start is the starting quotient. The initial sum is 1.
def primitive(x):
    g = gcd(*x)
    return tuple(t // g for t in x)


def cut(poly, values, bit):
    """Intersect with a closed halfspace. values are signed numerators."""
    if min(values) >= 0:
        return poly
    keep, pos, neg = [], [], []
    for (x, mask), v in zip(poly, values, strict=True):
        if v == 0:
            keep.append((x, mask | bit))
        elif v > 0:
            keep.append((x, mask))
            pos.append((x, mask, v))
        else:
            neg.append((x, mask, v))
    for x, mx, vx in pos:
        for y, my, vy in neg:
            common = mx & my
            # Exactly two vertices on the smallest common face means an edge.
            if sum((m & common) == common for _, m in poly) == 2:
                point = primitive(tuple(vx*t - vy*s for s, t in zip(x, y)))
                keep.append((point, common | bit))
    return keep


def relax(poly, bit):
    """Add fresh gaps with nonnegative entries and sum at most a+b."""
    lifted = []
    for (u, v, w, a, b, z), mask in poly:
        total = a + b
        if min(a, b) < 0:
            raise ArithmeticError("negative gap")
        if total == 0:
            lifted.append(((u, v, w, 0, 0, z), mask | (7*bit)))
        else:
            for s, t, flags in [(total, 0, 6), (0, total, 5), (0, 0, 3)]:
                lifted.append(((u, v, w, s, t, z), mask | (flags*bit)))
    return lifted


def comparisons(x):
    """All comparison quantities have the common denominator 16*z."""
    u, v, w, a, b, z = x
    r = 16*(v + w - u - b)
    e = 48*(v + w) - 36*u - 8*a - 32*b
    second, worst = 16*a, 16*(a+b)
    base = 4*a - u - 2*(v+w)
    inside = base + worst//2
    outside = base + r//2
    return second, worst, r, e, inside, outside


def guards(x, move, rank):
    a, w, r, e, inside, outside = comparisons(x)
    if move == "E":
        return (-r, r-e)
    if move == "R":
        return (-r, e-r)
    if move == "T":                   # reflection inserted first on a tie
        return (-r, r, r-e)
    if move == "r":
        return (r, a-r)
    h = inside if move == "I" else outside
    result = (r-a, r-w if move == "I" else w-r)
    return result + ((-h,), (h, a-h), (h-a,))[rank-1]


def update(x, move, rank):
    u, v, w, a, b, z = x
    second, worst, r, e, inside, outside = comparisons(x)
    j, h = {"E": (-4, e), "R": (-2, r), "T": (-2, r), "r": (-2, r),
            "I": (1, inside), "O": (-1, outside)}[move]
    # j is twice the signed median multiplier. The numerator scale is 16.
    left = (4-j*j)*u + 2*j*j*(v+w) + 4*j*(v-w)
    right = (4-j*j)*u + 2*j*j*(v+w) - 4*j*(v-w)
    rows = [(left, right, 16*u, -h, second),
            (left, 16*u, right, h, second-h),
            (16*u, left, right, second, h-second)]
    return primitive(rows[rank-1] + (8*abs(j)*z,))


MOVES = (("E", 1), ("R", 1), ("T", 1), ("r", 2)) + tuple(
    (move, rank) for move in "IO" for rank in (1, 2, 3))
counts = Counter()


def visit(poly, bit, depth, run=0):
    """run counts the first six R/T steps, then bounds those still to come."""
    if depth >= 51:
        raise ArithmeticError("unexcluded prefix at depth 51")
    counts[depth] += 1
    for move, rank in MOVES:
        first = move in ("R", "T")
        if isinstance(run, tuple):
            lo, hi = run
            if (first and hi == 0) or (not first and lo > 0):
                continue
        p, fresh = poly, bit
        for i in range(len(guards(p[0][0], move, rank))):
            p = cut(p, [guards(x, move, rank)[i] for x, _ in p], fresh)
            fresh <<= 1
            if not p:
                break
        if not p:
            continue
        p = [(update(x, move, rank), mask) for x, mask in p]
        excess = [sum(x[:5])-x[5] for x, _ in p]
        if max(excess) <= 0:
            continue
        p = cut(p, excess, fresh)
        fresh <<= 1
        if not first:
            visit(p, fresh, depth+1)
        elif run == 5:
            # Sixth initial first-rank reflection. A short run has at most
            # five more. A long run keeps six or seven after the relaxation.
            visit(p, fresh, depth+1, (0, 5))
            visit(relax(p, fresh), fresh << 3, depth+1, (6, 7))
        elif isinstance(run, tuple):
            visit(p, fresh, depth+1, (max(lo-1, 0), hi-1))
        else:
            visit(p, fresh, depth+1, run+1)


def initial_cuts(x, k, i):
    u, v, w = (x[(k+j) % 3] for j in range(3))

    def tangent(j):
        return 24*((24-j)*v + j*w) - j*(24-j)*u

    l, h = tangent(i), tangent(i+1)
    secant = 2*24**2*u - 10**7*(l+h-u)
    return u-v, u-w, l, h, secant


def main():
    for k in range(3):
        for i in range(24):
            p = [(tuple(int(j == s) for s in range(5)) + (1,), 31 ^ (1 << j))
                 for j in range(5)]
            bit = 32
            for t in range(5):
                p = cut(p, [initial_cuts(x, k, i)[t] for x, _ in p], bit)
                bit <<= 1
            visit(p, bit, 0)
    print("Counts by depth:", [counts[d] for d in range(52)])
    print("Total:", sum(counts.values()))


if __name__ == "__main__":
    main()
