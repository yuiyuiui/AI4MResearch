"""Five-gon reciprocal trace checks on reflection lines."""
from affine5_points import *


def coefficients(fan, h, mass, vals, vecs, which):
    r = mirror(fan.primal)
    if which == 0:
        x = vecs[:, 0]
        w = x+x[r]
        index = 0
    else:
        x = vecs[:, 1:3]
        z = x+which*x[r]
        index = np.argmax(np.sum(z*z, axis=0))+1
        w = z[:, index-1]
    w = w/np.sqrt(w @ (mass @ w))
    assert np.array_equal(w, (-1 if which < 0 else 1)*w[r])
    return Trial(fan, h, w, vals[index], odd=which < 0)


def interval(tr, z, lower, upper=None):
    E, M, cost = tr.values(z)
    tau = M[0][0]/E[0][0]
    hi, eta = ground_upper(E, M, cost, lower)
    lo = tau
    if upper is not None:
        assert upper > tau
        lo -= tau*tau*eta/(upper-tau)
    return lo.union(hi), eta


def ratio(fan, coords, detail=False):
    point = [u for v in coords for u in (v, R(0))]
    assert sum(abs(x) for x in point) < R('.003')
    h, K, M, eig, vec = fan.solve([float(x) for x in point])
    z = geometry(point)
    out = []
    for i in (0, -1, 1):
        tr = coefficients(fan, h, M, eig, vec, i)
        mu, eta = interval(tr, z, R(1)/24 if i else R('.070'),
                           R('.11') if i == 1 else None)
        if detail:
            print(i, mu.str(17), eta.str(5))
        if all(x.is_zero() for x in point):
            if i:
                assert R('.0497') < mu < R('.0498')
            else:
                assert R('.1256') < mu < R('.1258')
        out.append(mu)
    return (out[1]+out[2])/(2*out[0])
