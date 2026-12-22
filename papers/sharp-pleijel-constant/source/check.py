"""Exact verification of the polynomial sign estimate in the appendix.

Run with Python 3, e.g. python3 check.py. No external dependencies.
"""

from fractions import Fraction


class Interval:
    def __init__(self, lo, hi=None):
        self.lo = Fraction(lo)
        self.hi = self.lo if hi is None else Fraction(hi)
        if self.lo > self.hi:
            raise ValueError("Empty interval")

    def __add__(a, b):
        b = box(b)
        return Interval(a.lo + b.lo, a.hi + b.hi)

    __radd__ = __add__

    def __neg__(a):
        return Interval(-a.hi, -a.lo)

    def __sub__(a, b):
        return a + (-b)

    def __rsub__(a, b):
        return -a + b

    def __mul__(a, b):
        b = box(b)
        products = [x * y for x in (a.lo, a.hi) for y in (b.lo, b.hi)]
        return Interval(min(products), max(products))

    __rmul__ = __mul__

    def __truediv__(a, b):
        b = box(b)
        if b.lo <= 0:
            raise ValueError("Expected a positive denominator")
        return a * Interval(1 / b.hi, 1 / b.lo)

    def __pow__(a, n):
        if n < 1 or a.lo < 0:
            raise ValueError("Expected a positive power of a nonnegative interval")
        return Interval(a.lo**n, a.hi**n)

    def __abs__(a):
        return Interval(0, max(abs(a.lo), abs(a.hi)))


def box(value):
    return value if isinstance(value, Interval) else Interval(value)


def multiply(a, b):
    """Polynomial multiplication in ascending order."""
    product = [Interval(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            product[i + j] += x * y
    return product


def coefficient_bounds(x):
    # x encloses the absolute value of the normalized wave.
    t = x**2
    q, d = 1 + t, (1 - t) / 2
    pi = Interval("3.14159", "3.14160")
    sigma, k = 4 - pi, Fraction(2, 25)

    z0, z1 = 2 * pi - 6, sigma / 2
    a0, a1 = 20 - 6 * pi, Interval(Fraction(4, 3))
    dm = 8 * pi - Fraction(74, 3)
    dz, da = dm - z0, a0 - 2 * dm
    z = Interval((z0 + t * (z1 - z0)).lo, min(z1.hi, (z0 + t * dz).hi))
    alpha = Interval((a0 + t * (a1 - a0)).lo, min(a1.hi, (a0 + t * da).hi))
    e0, e1 = Fraction(40, 3) - 4 * pi, a1 + 3 * z1 - 2
    eta = Interval(max(e1.lo, (e0 - t).lo), e0.hi)
    m, beta = q * z, 2 - z

    g = 2 + 3 * z * (1 + 5 * t) / q + (2 - 4 * t) * eta
    j0 = 2 + alpha + (1 - 3 * t) * z / q
    v = 6 * t**2 - 2 * t - 1
    c = alpha + 3 * k * (1 - t**2) / 2
    W = [
        c,
        alpha + g - j0 + k * ((-9 * t**2 + 18 * t - 15) / 2 - v),
        g - j0 + k * (3 * t**2 - t - 2 - 2 * v),
    ]
    M = [
        d * c,
        2 * sigma - 2 * k * q**3,
        sigma + m + k * q * (t**2 + 14 * t + 1) / 4,
    ]
    V = [
        c,
        2 * beta + k * (2 * t**2 - 9 * t - 9),
        2 * beta - alpha + k * (7 * t**2 + 6 * t + 3) / 2,
    ]
    L1 = x * (2 * eta - k * (19 * t + 13))
    L2 = x * (2 * eta - k * (7 * t + 1))
    preliminary = [a.lo for a in [j0 + k * v] + M[1:] + V]
    if min(preliminary) <= 0:
        raise ArithmeticError("Scalar sign test failed")

    R = [V[0], 0, V[1], abs(L1), V[2], abs(L2)]
    left = [Interval(0)] * 11
    left[::2] = multiply([1, 1], multiply(W, M))
    b = [p - d * r for p, r in zip(left, multiply(R, R))]
    # The constant and linear coefficients vanish identically.
    b[0] = b[1] = Interval(0)
    b.append(Interval(0))
    return preliminary + [(b[i] + b[i - 1] / 2 + b[i + 1] / 2).lo for i in range(2, 11, 2)]


def verify():
    bounds = [coefficient_bounds(Interval(Fraction(i, 32), Fraction(i + 1, 32)))
              for i in range(32)]
    floors = [(10**6 * min(column)) // 1 for column in zip(*bounds)]
    if floors[:6] != [3000709, 436800, 1161580, 1270399, 1842508, 2267660]:
        raise ArithmeticError(f"Unexpected preliminary bounds: {floors[:6]}")
    if floors[6:] != [276305, 442908, 465296, 279102, 347197]:
        raise ArithmeticError(f"Unexpected bounds: {floors}")
    print("Preliminary signs, scaled lower bounds:", *floors[:6])
    print("Final coefficients, scaled lower bounds:", *floors[6:])


if __name__ == "__main__":
    verify()
