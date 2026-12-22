"""Exact integration of corner trial coefficients for a few pentagons.
The floating solves only nominate functions. The tested inequalities use integers and Arb.
"""
from affine5_fan import Fan, CELLS, shape, np
from flint import fmpz_mat as I, arb as R, ctx
from math import comb, lcm
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Keep assertions enabled")
ctx.prec = 192
ctx.threads = 1
DEN = 1 << 60
TARGET = R("2.526838729")
PI = R.pi()


@lru_cache(None)
def jac(j, a, b, degree):
    z = [0]*(degree+1)
    for m in range(j+1):
        c = comb(j+a, m)*comb(j+b, j-m)
        for k in range(j-m+1):
            z[k+m] += c*comb(j-m, k)*(-1)**(j-m-k)
    return z


@lru_cache(None)
def basis(p, q, stream):
    radial = [[1]+[0]*p]
    angular = []
    def lift(a):
        assert not a[-1]
        return [0]+a[:-1]
    def cut(a):
        return [x-y for x, y in zip(a, lift(a))]
    for j in range(1, p+1):
        radial.append(cut(jac(j-1, 2, 9, p)))
    for k in range(q+1):
        u = lift(jac(k-1, 0 if stream else 2, 2, q+int(not stream))) if k else (
            [1]+[0]*(q+int(not stream)))
        angular.append(u if stream else cut(u))
    return I(radial).transpose(), I(angular)


class Integrals:
    def __init__(self, fan):
        self.a = max(fan.primal.p+6, fan.dual.p)+1
        self.b = max(fan.primal.q+2, fan.dual.q)+1
        self.scale = lcm(*range(1, self.b+1))
        assert self.scale % 3 == 0
        x = lcm(*range(10, 10+2*self.a))
        y = lcm(*range(1, 2*self.b+1))
        self.ds = I([[3*x//(10+j+k) for k in range(self.a)] for j in range(self.a)])
        self.dt = I([[y//(1+j+k) for k in range(self.b)] for j in range(self.b)])
        self.normal = R(x*y*(self.scale*DEN)**2)

    def block(self, space, vec, idx):
        radial, angular = basis(space.p, space.q, space.stream)
        inds = space.maps[idx]
        z = I(space.p+1, space.q+1, [int(vec[j]) for j in inds])
        terms = (radial*z*angular).tolist()
        dx, dy, mass, flux = [I(self.a, self.b) for _ in range(4)]
        for i, row in enumerate(terms):
            for j, v in enumerate(row):
                dx[i,j] = v*(self.scale//3)*(5+i-3*j)
                if j:
                    dy[i,j-1] = v*self.scale*j
                if not space.stream:
                    mass[i+3,j] = v*self.scale
                    flux[i+6,j+1] = v*(self.scale//(j+1))
        return (dx, dy) if space.stream else (dx, dy, mass, flux)

    def gram(self, vec):
        n = len(vec)
        f = I(n, self.a*self.b, [v for x in vec for v in x.entries()])
        h = I(n, self.a*self.b, [v for x in vec for v in (self.ds*x*self.dt).entries()])
        out = f*h.transpose()
        assert out == out.transpose()
        return [[R(out[i,j])/self.normal for j in range(n)] for i in range(n)]


def quantize(vec):
    return [round(float(y)*DEN) for y in vec]


class Trial:
    def __init__(self, fan, coeff, w, lam, v=None, odd=False):
        stream = fan.residual(coeff, w, lam)[1]/lam
        q = Integrals(fan)
        self.profiles = []
        primal = [quantize(w)]
        if v is not None:
            primal.extend(quantize(row) for row in np.atleast_2d(v))
        if odd:
            r = mirror(fan.primal)
            assert all(primal[0][j] == -primal[0][r[j]] for j in range(len(r)))
        for i, (_, _, sign) in enumerate(CELLS):
            f = [q.block(fan.primal, vec, i) for vec in primal]
            a, b = q.block(fan.dual, quantize(stream), i)
            # stream has representative constant -Q(1,0) per corner
            r = [term for row in f for term in row[:3]] + [sign*b, -sign*a, -f[0][3]]
            self.profiles.append(q.gram(r))
        self.count = len(primal)

    def values(self, geom):
        m = self.count
        E = [[R(0) for _ in range(m)] for _ in range(m)]
        M = [[R(0) for _ in range(m)] for _ in range(m)]
        cost = R(0)
        for (d, a, b, c), g in zip(geom, self.profiles):
            for i in range(m):
                for j in range(m):
                    x, y = 3*i, 3*j
                    E[i][j] += a*g[x][y]+b*(g[x+1][y]+g[x][y+1])+c*g[x+1][y+1]
                    M[i][j] += d*g[x+2][y+2]
            cost += (c*g[-3][-3]-2*b*(g[-3][-2]+d*g[-3][-1])
                     + a*(g[-2][-2]+2*d*g[-2][-1]+d*d*g[-1][-1]))
        return E, M, cost


def geometry(point):
    def complex_product(x, y):
        a, b = x
        c, d = y
        return a*c-b*d, a*d+b*c
    z = []
    for j in range(5):
        def unit(k):
            ang = 2*k*j*PI/5
            return ang.cos(), ang.sin()
        row = [unit(1)]
        for i, k in enumerate([2, -2, -1]):
            row.append(complex_product(point[2*i:2*i+2], unit(k)))
        z.append(list(map(sum, zip(*row))))
    def diff(p, q):
        return [a-b for a, b in zip(p, q)]
    def cross(p, q):
        return p[0]*q[1]-p[1]*q[0]
    def dot(p, q):
        return sum(a*b for a, b in zip(p, q))
    edges = [diff(z[(j+1) % 5], z[j]) for j in range(5)]
    for j, e in enumerate(edges):
        assert all(cross(e, diff(z[k], z[j])) > 0 for k in range(5) if k not in (j,(j+1)%5))
    h = []
    for i, e, sign in CELLS:
        a = [-v for v in z[i]]
        b = [(v+w)/2 for v, w in zip(z[e], z[(e+1) % 5])]
        d = sign*cross(a,b)
        assert d > 0
        h.append((d, dot(b,b)/d, -dot(a,b)/d, dot(a,a)/d))
    return h


def mirror(space):
    r = np.full(space.dim, -1, dtype=int)
    for j, (i, e, sign) in enumerate(CELLS):
        k = CELLS.index(((-i)%5, (-e-1)%5, -sign))
        r[space.maps[j]] = space.maps[k]
    assert min(r) >= 0 and np.array_equal(r[r], np.arange(space.dim))
    return r


def ground_upper(E, M, cost, g):
    m, e = M[0][0], E[0][0]
    assert e > 0 and m > 0
    tau = m/e
    eta = e*cost/(m*m)-1
    assert eta > 0 and tau > g
    return tau+tau*tau*eta/(tau-g), eta


def regular(fan):
    point = np.zeros(6)
    shape0, _, mass, eig, vectors = fan.solve(point)
    z = geometry([R(0)]*6)
    U = Trial(fan, shape0, vectors[:, 0], eig[0])
    eu, mu, cost = U.values(z)
    _, eta0 = ground_upper(eu, mu, cost, R(".069"))
    mirror_ind = mirror(fan.primal)
    trials = vectors[:, 1:3]
    odd = trials-trials[mirror_ind, :]
    i = np.argmax(np.sum(odd*odd, axis=0))
    w = odd[:, i]
    w = w/np.sqrt(w @ (mass @ w))
    V = Trial(fan, shape0, w, eig[1], odd=True)
    ev, mv, cost = V.values(z)
    hi, eta1 = ground_upper(ev, mv, cost, R(1)/25)
    return (mu[0][0]/eu[0][0])/hi, eta0, eta1
