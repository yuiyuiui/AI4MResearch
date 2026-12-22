"""Numerical feasibility check only. All operations here are double precision."""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
            "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

import time
import numpy as np
import scipy
from scipy import sparse
from scipy.sparse.linalg import eigsh, splu
from scipy.special import eval_jacobi, roots_jacobi
from scipy.linalg import eigh

RATIO_GUESS = .1733464/.0686021
UNIT = np.exp(2j*np.pi*np.arange(5)/5)
# (vertex, edge, determinant sign). The second anchor of edge e is e+1.
CELLS = [(e if d < 0 else (e+1) % 5, e, d) for e in range(5) for d in (-1, 1)]


def vertices(point):
    a, b, c = np.asarray(point).reshape(3, 2) @ np.array([1., 1j])
    return UNIT + a*UNIT**2 + b*UNIT**-2 + c*UNIT**-1


def shape(point):
    z = vertices(point)
    edges = np.roll(z, -1)-z
    turns = (edges.conj()*np.roll(edges, -1)).imag
    assert np.min(turns) > 0
    data = []
    for i, e, sign in CELLS:
        a = -z[i]
        u = (z[e]+z[(e+1) % 5])/2
        d = (a.conjugate()*u).imag*sign
        assert d > 0
        data.append([d, abs(u)**2/d, -(a.conjugate()*u).real/d, abs(a)**2/d])
    return np.array(data)


def quad(order, beta):
    x, w = roots_jacobi(order, 0, beta)
    return (x+1)/2, w/2**(beta+1)


def functions(p, q, s, t, stream):
    def jac(k, a, b, x):
        if k < 0:
            return x*0, x*0
        u = eval_jacobi(k, a, b, 2*x-1)
        du = (k+a+b+1)*eval_jacobi(k-1, a+1, b+1, 2*x-1) if k else x*0
        return u, du

    def radial(j):
        if not j:
            return s*0+1, s*0
        u, d = jac(j-1, 2, 9, s)
        return u*(1-s), d*(1-s)-u

    def angular(j, x):
        if j:
            u, d = jac(j-1, 0 if stream else 2, 2, x)
            u, d = u*x, d*x+u
        else:
            u, d = x*0+1, x*0
        return (u, d) if stream else ((1-x)*u, (1-x)*d-u)

    rs, ds = [np.column_stack(x) for x in zip(*(radial(i) for i in range(p+1)))]
    at, dt = [np.column_stack(x) for x in zip(*(angular(j, t) for j in range(q+1)))]
    base = np.kron(rs, at)
    deriv = np.kron((5*rs+s[:, None]*ds)/3, at) - np.kron(rs, t[:, None]*dt)
    angle = np.kron(rs, dt)
    if stream:
        return angle, -deriv
    x, w = quad(q+2, 0)
    it = np.column_stack([t*(angular(j, t[:, None]*x)[0] @ w) for j in range(q+1)])
    return deriv, angle, np.kron(s[:, None]**3*rs, at), np.kron(s[:, None]**6*rs, it)


class Space:
    def __init__(self, p, q, s, t, root_weights, stream=False):
        self.stream = stream
        self.p, self.q = p, q
        self.columns = [root_weights[:, None]*x for x in functions(p, q, s, t, stream)]
        slots = {}
        self.maps = []
        for i, e, sign in CELLS:
            local = []
            for j in range(p+1):
                for k in range(q+1):
                    if j == k == 0:
                        label = ('origin', i if stream else -1)
                    elif not j:
                        label = ('edge', e, k)
                    elif not k:
                        label = ('ray', i, j)
                    else:
                        label = ('inside', i, e, j, k)
                    local.append(slots.setdefault(label, len(slots)))
            self.maps.append(np.array(local))
        self.dim = len(slots)
        self.maps = np.array(self.maps)
        self.r = np.repeat(self.maps, self.maps.shape[1], axis=1).ravel()
        self.c = np.tile(self.maps, (1, self.maps.shape[1])).ravel()
        a, b = self.columns[:2]
        if stream:
            a, b = -b, a
        self.energy = np.array([a.T@a, a.T@b+b.T@a, b.T@b])
        if not stream:
            self.mass = self.columns[2].T @ self.columns[2]

    def assemble(self, data):
        return sparse.coo_matrix((data.ravel(), (self.r, self.c)),
                                 shape=(self.dim, self.dim)).tocsc()

    def stiffness(self, coeff):
        return self.assemble(np.einsum('cm,mij->cij', coeff[:, 1:], self.energy))

    def density(self, coeff):
        return self.assemble(coeff[:, 0, None, None]*self.mass)

    def apply(self, vec):
        return [vec[self.maps] @ a.T for a in self.columns]


def times(h, x, y, inverse=False):
    a, b, c = h[:, 1:, None].transpose(1, 0, 2)
    if inverse:
        a, b, c = c, -b, a
    return a*x+b*y, b*x+c*y


class Fan:
    def __init__(self, p, q, extra=2):
        s, u = quad(p+8+extra, 9)
        t, v = quad(q+4+extra, 0)
        w = np.sqrt(3*np.kron(u, v))
        self.primal = Space(p, q, s, t, w)
        self.dual = Space(p+extra, q+1+extra, s, t, w, True)
        self.sign = np.array([sign for _, _, sign in CELLS])[:, None]

    def projection(self, coeff, rx, ry):
        d = self.dual
        mat = d.stiffness(coeff)
        x, y = times(coeff, rx, ry, True)
        vec = self.sign*(x @ d.columns[0]+y @ d.columns[1])
        b = np.bincount(d.maps.ravel(), vec.ravel(), minlength=d.dim)
        stream = splu(mat).solve(b)
        p, q = d.apply(stream)
        return rx-self.sign*p, ry-self.sign*q, stream

    def residual(self, h, w, lam):
        a, b, _, c = self.primal.apply(w)
        u, v = times(h, a, b)
        p, q, stream = self.projection(h, u, v+lam*h[:, :1]*c)
        x, y = times(h, p, q, True)
        return np.sum(p*x+q*y)/lam, stream

    def solve(self, point):
        h = shape(point)
        K, M = self.primal.stiffness(h), self.primal.density(h)
        rng = np.random.default_rng(2027)
        vals, vecs = eigsh(K, k=4, M=M, sigma=0, v0=rng.standard_normal(K.shape[0]),
                           tol=2e-13)
        assert np.linalg.norm(vecs.T @ (M @ vecs)-np.eye(4)) < 2e-10
        return h, K, M, vals, vecs

    def compare(self, point, reference=RATIO_GUESS):
        h, K, M, vals, vecs = self.solve(point)
        lam = vals[0]
        eta, psi = self.residual(h, vecs[:, 0], lam)
        a = 1+reference
        disc = a*a-4*reference*(1+eta)
        anchor = np.pi*2.4048**2/(sum(h[:, 0])/2)
        if disc <= 0:
            return vals, eta, anchor/lam, np.nan
        z = (a+disc**.5)/(2*reference*(1+eta))
        return vals, eta, anchor/lam, reference*z-vals[1]/lam

    def check(self):
        # Verify the trace matching indirectly on pairs of generic test vectors.
        cv = np.random.default_rng(4)
        h = shape([.04, .02, -.01, .03, -.09, -.03])
        g = cv.standard_normal(self.primal.dim)
        f = cv.standard_normal(self.primal.dim)
        psi = cv.standard_normal(self.dual.dim)
        a, b, _, c = self.primal.apply(g)
        u, v, _, _ = self.primal.apply(f)
        x, y = self.dual.apply(psi)
        rhs = f @ (self.primal.density(h) @ g)
        assert abs(rhs+np.sum(v*h[:, :1]*c)) < 1e-9*(1+abs(rhs))
        assert abs(np.sum((u*x+v*y)*self.sign)) < 1e-9*np.linalg.norm(f)*np.linalg.norm(psi)
        assert abs(np.sum(a*x*self.sign+b*y*self.sign)) < 1e-9*np.linalg.norm(g)*np.linalg.norm(psi)
        assert np.max(abs(h[:, 1]*h[:, 3]-h[:, 2]**2-1)) < 1e-12


def bench():
    print('NumPy', np.__version__, 'SciPy', scipy.__version__, 'double precision')
    print('regular polygon')
    for p in (2, 3, 4, 5, 6, 8, 10, 12):
        t0 = time.monotonic()
        fan = Fan(p, p)
        fan.check()
        lam, eta, anchor, gap = fan.compare(np.zeros(6))
        print(p, fan.primal.dim, fan.dual.dim, 'eigs', *['%.10f' % v for v in lam[:3]],
              'eta %.5g anchor %.5g ratio %.12g cost %.4g' %
              (eta, anchor, lam[1]/lam[0], time.monotonic()-t0), flush=True)


if __name__ == '__main__':
    bench()
