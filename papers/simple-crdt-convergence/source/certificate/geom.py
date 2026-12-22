"""Exact planar data for the counterexample. Vertex numbers start at zero."""


def check(test):
    if not test:
        raise ArithmeticError("unverified inequality")


def area(a, b, c):
    """Twice the signed area."""
    return ((b[0] - a[0]) * (c[1] - a[1])
            - (b[1] - a[1]) * (c[0] - a[0]))


def norm2(a, b):
    return (a[0] - b[0])**2 + (a[1] - b[1])**2


# Multiply all coordinates by D, so H represents h = 1/10000.
D = 20000 * 729
H = D // 10000
lip = [(D // 3**j * t, -H // 2) for j in range(1, 7) for t in (3, 2)]
lower_vertices = ([(-D, -D), (D, -D)] + lip
                  + [(D // 729, -H // 2), (0, -H // 2),
                     (-H, -9 * H // 2), (-2 * H, -H // 2)])
z = lower_vertices + [(x, -y) for x, y in reversed(lower_vertices)]
n = len(z)
check(n == 36)
check(3**10 * 306 < 10000**2 < 3**12 * 306)

lower = ([(1, j, j + 1) for j in range(2, 9)] + [(1, 9, 16)]
         + [(j, j + 1, 16) for j in range(9, 15)] + [(0, 1, 16), (0, 16, 17)])
upper = [tuple(n - 1 - i for i in reversed(t)) for t in lower]
triangles = lower + upper + [(0, 17, 35), (17, 18, 35)]


def geometry():
    adj = {}
    for tri in triangles:
        check(area(*(z[i] for i in tri)) > 0)
        for j in range(3):
            a, b, c = tri[j-2], tri[j-1], tri[j]
            check((a, b) not in adj)
            adj[a, b] = c
    check(len(triangles) == n-2)
    boundary = {e for e in adj if e[::-1] not in adj}
    check(boundary == {(i, (i+1) % n) for i in range(n)})

    result, ties = [], []
    for a, c in sorted(adj):
        if a < c and (c, a) in adj:
            b, d = adj[c, a], adj[a, c]
            check(a < b < c and (d < a or c < d))
            p, q, r, s = (z[i] for i in (a, b, c, d))
            # Incircle determinant for the CCW triangle p,q,r against s.
            det = (norm2(p, s) * area(s, q, r) - norm2(q, s) * area(s, p, r)
                   + norm2(r, s) * area(s, p, q))
            check(det <= 0)
            if det == 0:
                ties.append((a, c))
            result.append((a, b, c, d))
    check(len(result) == n-3 and ties == [(17, 35)])
    return result


Q = geometry()
