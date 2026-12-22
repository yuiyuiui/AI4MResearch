"""Outward fixed-point intervals for one rational-density Gabor certificate."""

from dataclasses import dataclass
from fractions import Fraction
from functools import cache


SCALE = 10**24


def ceil_div(a, b):
    return -(-a//b)


@dataclass(frozen=True)
class Interval:
    lo: int
    hi: int

    @staticmethod
    def point(x):
        if isinstance(x, Interval):
            return x
        a = Fraction(x)*SCALE
        return Interval(a.numerator//a.denominator,ceil_div(a.numerator,a.denominator))

    @staticmethod
    def hull(lo,hi):
        return Interval(Interval.point(lo).lo,Interval.point(hi).hi)

    def __add__(self, other):
        y = Interval.point(other)
        return Interval(self.lo+y.lo,self.hi+y.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi,-self.lo)

    def __sub__(self, other):
        return self+-Interval.point(other)

    def __rsub__(self, other):
        return Interval.point(other)+-self

    def __mul__(self, other):
        y = Interval.point(other)
        p = (self.lo*y.lo,self.lo*y.hi,self.hi*y.lo,self.hi*y.hi)
        return Interval(min(p)//SCALE,ceil_div(max(p),SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other,int) and other>0:
            return Interval(self.lo//other,ceil_div(self.hi,other))
        y = Interval.point(other)
        if y.lo<=0<=y.hi:
            raise ArithmeticError("Reciprocal interval crosses zero")
        return self*Interval(SCALE*SCALE//y.hi,ceil_div(SCALE*SCALE,y.lo))

    def square(self):
        upper = max(self.lo*self.lo,self.hi*self.hi)
        lower = 0 if self.lo<=0<=self.hi else min(self.lo*self.lo,self.hi*self.hi)
        return Interval(lower//SCALE,ceil_div(upper,SCALE))

    def mid(self):
        return (self.lo+self.hi)/(2*SCALE)


ZERO = Interval(0,0)
ONE = Interval(SCALE,SCALE)
SQRT3_LO = Fraction("1.73205080756887729352744634")
SQRT3_HI = Fraction("1.73205080756887729352744635")
assert SQRT3_LO**2 < 3 < SQRT3_HI**2
SQRT3 = Interval.hull(SQRT3_LO,SQRT3_HI)


def atan_inverse_bounds(n):
    x = Fraction(1,n)
    even_sum = sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(26))
    return even_sum,even_sum+x**53/53


_a,_b = atan_inverse_bounds(5)
_c,_d = atan_inverse_bounds(239)
PI = Interval.hull(16*_a-4*_d,16*_b-4*_c)


def exp_interval(x):
    """Range reduction to |x|<=1, then 30 Taylor terms and squaring."""
    j = 0
    while max(abs(x.lo),abs(x.hi)) > SCALE:
        x = x/2
        j += 1
    term = total = ONE
    for k in range(1,31):
        term = term*x/k
        total += term
    # Remainder on [-1,1] at most 3/31! < 10^-24.
    total = Interval(max(0,total.lo-1),total.hi+1)
    for _ in range(j):
        total = total.square()
    return total


@cache
def cis(phase):
    """Enclose exp(2*pi*i*phase) at a rational phase."""
    reduced = (phase+Fraction(1,2))%1-Fraction(1,2)
    z = 2*PI*reduced
    z2 = -z.square()
    sin_term = sin_total = z
    cos_term = cos_total = ONE
    for k in range(1,25):
        sin_term = sin_term*z2/((2*k)*(2*k+1))
        cos_term = cos_term*z2/((2*k-1)*(2*k))
        sin_total += sin_term
        cos_total += cos_term
    # Taylor remainders with |z|<22/7, degree at least 48, are <10^-24.
    return Interval(cos_total.lo-1,cos_total.hi+1),Interval(sin_total.lo-1,sin_total.hi+1)


def cadd(u,v):
    return u[0]+v[0],u[1]+v[1]


def csub(u,v):
    return u[0]-v[0],u[1]-v[1]


def cmul(u,v):
    return u[0]*v[0]-u[1]*v[1],u[0]*v[1]+u[1]*v[0]


def cscale(u,s):
    return u[0]*s,u[1]*s


def conj(u):
    return u[0],-u[1]


def norm2(u):
    return u[0].square()+u[1].square()
