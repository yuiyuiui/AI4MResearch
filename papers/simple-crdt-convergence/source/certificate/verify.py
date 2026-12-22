"""Verify the finite inequalities in the counterexample to simple CRDT convergence."""
from mapping import mapping, target, check, arb, d


def maximum(bounds):
    check(all(t.is_finite() and t.is_exact() for t in bounds))
    return max(bounds)


def norm_bound(A):
    """Induced infinity norm, with the absolute values taken after multiplication."""
    check(A.nrows() == A.ncols() == d)
    return maximum([sum(x.abs_upper() for x in row).upper() for row in A.tolist()])


def gap(x, y):
    check(len(x) == len(y) == d)
    return maximum([(a-b).abs_upper() for a, b in zip(x, y)])


def verify():
    s = [t.mid() for t in target]
    eps = arb('1e-30')
    check(gap(s, target) < eps)
    print("block, max subproduct bound, full product bound, center displacement")
    for block in range(19):
        start = s
        products = []
        peak = arb(0)
        for j in range(24):
            v, A = mapping(s)
            s = [t.mid() for t in v]
            check(gap(v, s) < eps)
            if j == 0:
                check(any(abs(x-y) > 4 for x, y in zip(s, start)))
            if j == 1 and block == 18:
                two = gap(s, start)
                check(two < arb('1e-23'))

            # All consecutive products ending at the current step, longest first.
            products = [A*P for P in products] + [A]
            for P in products:
                bound = norm_bound(P)
                check(bound < 8)
                peak = max(peak, bound)
        full = norm_bound(products[0])
        check(full < arb('0.4'))
        diff = gap(s, start)
        print(block, peak.str(6), full.str(6), diff.str(6), flush=True)
    check(diff < arb('1e-23'))
    print("Final two-step center displacement", two.str(6))
    print("PASS")


if __name__ == "__main__":
    verify()
