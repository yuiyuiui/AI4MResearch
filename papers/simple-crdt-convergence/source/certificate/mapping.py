"""One step of simple CRDT in logarithmic cross-ratios."""
from geom import z, n, norm2, Q, check
from integrals import arb, arb_mat, lengths

d = n - 3
free = [i for i in range(n) if i not in (0, 17, 35)]
identity = arb_mat([[int(i == j) for i in range(d)] for j in range(d)])


def edges(q):
    a, b, c, e = q
    return [(a, e, 1), (b, c, 1), (c, e, -1), (a, b, -1)]


target = [sum(s*arb(norm2(z[i], z[j])).log() for i, j, s in edges(q))/2 for q in Q]
unit = []
for p, q in zip(z, z[1:]):
    r = arb(norm2(p, q)).sqrt()
    unit.append(((q[0]-p[0])/r, (q[1]-p[1])/r))


def chart(sigma):
    """Return the 36 real knots and the derivative of sigma in the 33 free knots."""
    x = [None] * n
    x[0], x[17], x[35] = arb(0), arb(1)/2, arb(1)
    for _ in range(d):
        for s, (i, j, k, l) in zip(sigma, Q):
            if x[j] is None and all(x[t] is not None for t in (i, k, l)):
                t = 1 / (1 + s.exp()*abs(x[k]-x[l])/abs(x[i]-x[l]))
                x[j] = x[i] + t*(x[k]-x[i])
                break
        else:
            raise ArithmeticError("unfilled chart")
    check(all(a < b for a, b in zip(x, x[1:])))
    A = []
    for q in Q:
        row = [arb(0)] * n
        for i, j, s in edges(q):
            v = s / (x[i]-x[j])
            row[i] += v
            row[j] -= v
        A.append([row[j] for j in free])
    return x, arb_mat(A)


def mapping(sigma):
    """Enclose T and DT. Reject any needed chord with unverified length ratio."""
    x, A = chart(sigma)
    L, G = lengths(x)
    chords = {}
    for q in Q:
        for i, j, s in edges(q):
            if i > j:
                i, j = j, i
            if (i, j) not in chords:
                X, Y = [sum(unit[k][m]*L[k] for k in range(i, j)) for m in range(2)]
                r = X*X + Y*Y
                check(r > 0 and sum(L[i:j]) < 5*r.sqrt())
                grad = [(X*u+Y*v)/r for u, v in unit[i:j]]
                chords[i, j] = (r.log()/2, grad)

    # B differentiates the image log-cross-ratios with respect to edge lengths.
    image, B = [], []
    for q in Q:
        h = arb(0)
        row = [arb(0)] * (n-1)
        for i, j, s in edges(q):
            if i > j:
                i, j = j, i
            a, grad = chords[i, j]
            h += s*a
            for k, t in enumerate(grad, i):
                row[k] += s*t
        image.append(h)
        B.append(row)
    R = arb_mat(B)*G
    jacobian = identity - arb_mat([[R[i, j] for j in free] for i in range(d)]) * A.inv()
    return [s+a-v for s, a, v in zip(sigma, target, image)], jacobian
