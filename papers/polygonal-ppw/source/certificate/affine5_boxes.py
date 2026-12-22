"""Small six-dimensional boxes checked with Taylor inequalities and Arb."""
from affine5_points import *

ZERO = [R(0)]*6


class Model:
    """Affine Taylor model c+g.x+Remainder, |Remainder| <= radius^2 * b."""
    radius = R(0)
    def __init__(self, c, g=None, b=R(0)):
        self.c = R(c)
        self.g = g if g is not None else ZERO
        self.b = b.upper()
        self.alpha = sum(abs(x) for x in self.g).upper()
        self.limit = (self.alpha + self.radius*self.b).upper()
        self.span = (self.radius*self.limit).upper()

    def __add__(self, other):
        if isinstance(other, Model):
            return Model(self.c+other.c, [x+y for x, y in zip(self.g, other.g)], self.b+other.b)
        return Model(self.c+other, self.g, self.b)

    __radd__ = __add__

    def __neg__(self):
        return Model(-self.c, [-x for x in self.g], self.b)

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return other+(-self)

    def __mul__(self, other):
        if isinstance(other, Model):
            b = self.b*abs(other.c)+other.b*abs(self.c)+self.limit*other.limit
            g = [x*other.c+y*self.c for x, y in zip(self.g, other.g)]
            return Model(self.c*other.c, g, b)
        return Model(self.c*other, [x*other for x in self.g], self.b*abs(other))

    __rmul__ = __mul__

    def inverse(self):
        lower = abs(self.c)-self.span
        if not lower > 0:
            raise ArithmeticError
        b = (self.b+self.limit*self.limit/lower)/(self.c*self.c)
        return Model(1/self.c, [-x/(self.c*self.c) for x in self.g], b)

    def sqrt(self):
        lower = self.c-self.span
        if not lower > 0:
            raise ArithmeticError
        y = self.c.sqrt()
        b = (self.b+self.limit**2/(y+lower.sqrt())**2)/(2*y)
        return Model(y, [x/(2*y) for x in self.g], b)

    def __truediv__(self, other):
        if isinstance(other, Model):
            return self*other.inverse()
        return self*(R(1)/other)

    def __rtruediv__(self, other):
        return self.inverse()*other

    def __gt__(self, other):
        return self.c-self.span > other

    def upper(self):
        return (self.c+self.span).upper()


def proof(point, radius, trial):
    Model.radius = radius
    coords = [Model(c, [R(int(j == i)) for j in range(6)]) for i, c in enumerate(point)]
    data = geometry(coords)
    E, M, T = trial.values(data)
    e, m = E[0][0], M[0][0]
    area = sum(d[0] for d in data)/2
    assert e > 0 and m > 0 and area > 0
    assert m*TARGET*PI*R('2.4048')**2 - e*area*2 > 0
    f = 2*e*T-m*m
    assert f > 0
    def entry(i, j):
        return f*E[i][j] - TARGET*e*m*M[i][j]
    a = -entry(0, 0)
    assert a > 0
    costs = []
    for indices in ((1,), (1, 2)):
        s = sum(entry(i,i) for i in indices)
        loss = sum((abs(d.c)+d.span)**2 for d in (entry(0,i) for i in indices))
        costs.append((s.upper()+loss/(a.c-a.span)).upper()/len(indices))
    return min(c.upper() for c in costs)


def make(fan, point):
    h, _, _, eig, z = fan.solve([float(x) for x in point])
    return Trial(fan, h, z[:, 0], eig[0], z[:, 1:3].T)


def test(positions, p=8):
    f = Fan(p, p)
    for position, radius in positions:
        x = list(map(R, position))
        tr = make(f, x)
        print('point', position, 'at center', proof(x, R(0), tr).str(8))
        for t in radius:
            try:
                print('width', t, proof(x, R(t), tr).str(7))
            except (AssertionError, ArithmeticError):
                print('width', t, 'undecided')
