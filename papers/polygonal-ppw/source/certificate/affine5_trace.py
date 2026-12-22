"""Small directional check of the actual three-mode reciprocal trace.
All spectral tests use exact polynomial integration followed by Arb enclosures.
"""
from affine5_local import *
from flint import fmpq, fmpq_mat
from itertools import product
from functools import reduce
from operator import mul
import time


def reference(fan):
    c = [R(0)]*6
    g = geometry(c)
    h, K, M, eig, vec = fan.solve([0.0]*6)
    ratio_at_zero = ratio(fan, [R(0)]*3, True)
    x = vec[:, 3]
    v = x-x[mirror(fan.primal)]
    v /= np.sqrt(v @ (M @ v))
    z = Trial(fan, h, v, eig[3], odd=True)
    fourth, eta = interval(z, g, R(1)/36, R('.0497'))
    assert fourth < R('.028047') < R(1)/30
    print('odd second', fourth.str(14), 'eta', eta.str(6))
    print('regular reciprocal', ratio_at_zero.str(16))
    return ratio_at_zero


def value(fan, c):
    assert sum(abs(x) for x in c) < R('.010')
    g = geometry(c)
    h, K, M, eig, vec = fan.solve([float(x) for x in c])
    z = Trial(fan, h, vec[:, 0], eig[0])
    ground, _ = interval(z, g, R('.052'))
    vals, errs = [], []
    for i in (1, 2):
        z = Trial(fan, h, vec[:, i], eig[i], v=vec[:, 2] if i == 1 else None)
        A, B, T = z.values(g)
        e, m = A[0][0], B[0][0]
        assert e > 0
        tau = m/e
        assert R('.048') < tau < R('.052')
        if i == 1:
            assert A[1][1] > 0
            overlap = abs(A[0][1])/(e*A[1][1]).sqrt()
            assert overlap < 1
        vals.append(tau)
        errs.append(T/e-tau*tau)
        assert errs[-1] > 0
    err = 102*sum(errs)+R('.004')*overlap
    return (sum(vals)+R(0, err.upper()))/(2*ground)


def multiply(xs):
    return reduce(mul, xs, 1)


def direction(fan, v, origin, k=3):
    coeff = [R(y) for x in v for y in (int(x.real), int(x.imag))]
    norm = sum(y*y for y in coeff).sqrt()
    vec = [y/norm for y in coeff]
    h, radius, bound = R('.00048'), R('.024'), R('.16')
    s = [(h*i)**2 for i in range(1, k+1)]
    ev, od = [], []
    for i in range(1, k+1):
        a = h*i
        plus = value(fan, [a*x for x in vec])
        minus = value(fan, [-a*x for x in vec])
        ev.append((plus+minus-2*origin)/(2*a*a))
        od.append((plus-minus)/(2*a*a*a))
    t2 = t3 = t4 = R(0)
    for j in range(k):
        w = multiply(s[l]/(s[l]-s[j]) for l in range(k) if l != j)
        w1 = -w*sum(1/s[l] for l in range(k) if l != j)
        t2 += w*ev[j]
        t3 += w*od[j]
        t4 += w1*ev[j]
    err = bound*multiply(x/(radius**2-x) for x in s)
    return [(v+R(0, (err*factor/radius**degree).upper()))*norm**degree
            for degree, v, factor in ((2,t2,1),(3,t3,1),(4,t4,1+sum(radius**2/x for x in s)))]


def basis_indices(degree):
    for p in product(range(degree+1), repeat=6):
        if sum(p) != degree:
            continue
        if (p[0]-p[1]+2*(p[2]-p[3])-2*(p[4]-p[5])) % 5:
            continue
        if p[::2] < p[1::2]:
            continue
        yield p


def matrix_row(v, inds):
    def term(p):
        t = multiply((z**j)*(z.conjugate()**k) for z, j, k in zip(v,p[::2],p[1::2]))
        assert t.real == int(t.real)
        return int(t.real)
    return [term(p) for p in inds]


DIRECTIONS = ((1,0,0), (0,1,0), (0,0,1),
              (1,1,0), (1,-1,0), (2,1,0),
              (1,0,1), (1,0,-1), (2,0,1),
              (0,1,1), (0,1,-1), (0,2,1),
              (1,1,1), (1,-1,1), (1,1,-1), (0,1,1j))


def matrix(degree):
    inds = list(basis_indices(degree))
    A = fmpq_mat([matrix_row(v, inds) for v in DIRECTIONS])
    L = (A.transpose()*A).inv()*A.transpose()
    U = L*A
    for i in range(len(inds)):
        for j in range(len(inds)):
            assert U[i,j] == int(i == j)
    return inds, L


def estimates(values):
    bounds = []
    for d in range(2, 5):
        inds, L = matrix(d)
        q = {}
        for j, p in enumerate(inds):
            x = sum(R(L[j,i])*y[d-2] for i,y in enumerate(values))
            q[p] = x
            print('coefficient', p, x.str(7))
        if d == 2:
            assert len(q) == 4
            b = abs(q[0,0,1,0,1,0])/2
            lo = min(q[1,1,0,0,0,0].lower(),(q[0,0,1,1,0,0]-b).lower(),
                     (q[0,0,0,0,1,1]-b).lower())
            bounds.append(lo)
        else:
            bounds.append(sum(abs(y) for y in q.values()).upper())
    return bounds


def check():
    for d in (2, 3, 4):
        print('degree', d, 'basis', matrix(d)[0])
    f = Fan(13,13)
    origin = reference(f)
    t0 = time.monotonic()
    vals = []
    for v in DIRECTIONS:
        result = direction(f, v, origin)
        vals.append(result)
        print('direction', v, *(x.str(7) for x in result), flush=True)
    lo, c, d = estimates(vals)
    assert lo > R('.0432789') and c < R('1.596') and d < R('766')
    r = R('.001')
    R0 = R('.024')
    margin = lo-c*r-d*r**2-R('.16')*r**3/(R0**5*(1-r/R0))
    print('quadratic lower', lo.str(8), 'cubic upper', c.str(8), 'quartic upper', d.str(8))
    print('radius', r.str(5), 'margin', margin.str(9))
    print('elapsed', round(time.monotonic()-t0, 3), 's')
    assert margin > R(".0199")
    assert (R('.0432789')-R('1.596')*r-766*r**2
            -R('.16')*r**3/(R0**5*(1-r/R0))) > R('.0199')
    print('PASS')


if __name__ == '__main__':
    check()
