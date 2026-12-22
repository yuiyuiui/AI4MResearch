"""Rational checks for the appendix. Run python3 -B check.py (Python 3.10+)."""
from fractions import Fraction as Q
from math import factorial, comb, lcm
from contextlib import redirect_stdout
from io import StringIO

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

class Poly:
    def __init__(self, *c):
        self.c = list(map(Q, c)) or [Q(0)]
        while len(self.c)>1 and not self.c[-1]:
            self.c.pop()
    def __add__(self, other):
        coeffs = other.c if isinstance(other, Poly) else [Q(other)]
        a = self.c + [Q(0)]*max(0,len(coeffs)-len(self.c))
        for j,c in enumerate(coeffs):
            a[j] += c
        return Poly(*a)
    __radd__=__add__
    def __neg__(self):
        return Poly(*[-v for v in self.c])
    def __sub__(self, other):
        return self + (-other)
    def __rsub__(self, other):
        return (-self) + other
    def __mul__(self, other):
        coeffs = other.c if isinstance(other, Poly) else [Q(other)]
        vals = [Q(0)] * (len(self.c)+len(coeffs)-1)
        for i,a in enumerate(self.c):
            for j,b in enumerate(coeffs):
                if a and b:
                    vals[i+j] += a*b
        return Poly(*vals)
    __rmul__=__mul__
    def __pow__(self, n):
        out = Poly(1)
        for _ in range(n):
            out *= self
        return out
    def at(self, p):
        s=Q(0)
        for a in reversed(self.c):
            s = s*p+a
        return s
    def quo(self,r):
        # Divide exactly by x-r
        a = list(self.c)
        for i in range(len(a)-2,-1,-1):
            a[i] += a[i+1]*r
        assert a[0] == 0
        return Poly(*a[1:])

def positive(name, polynomial, a,b, depth=8):
    # Check P(a+(b-a)t/(1+t))*(1+t)^n, cleared denominators.
    a,b=Q(a),Q(b)
    den=lcm(*(f.denominator for f in polynomial.c))
    P=[int(f*den) for f in polynomial.c]
    n=len(P)-1
    def check(left, right, level):
        d=lcm(left.denominator,right.denominator)
        A,B=int(left*d),int(right*d)
        # Homogeneous Horner recurrence
        Y=[P[n]]
        dp=1
        for j in range(1,n+1):
            dp *= d
            term=P[n-j]*dp
            Y=[(Y[i]*A if i<j else 0)+(B*Y[i-1] if i else 0)
                +(term*comb(j,i) if term else 0) for i in range(j+1)]
        if min(Y)>0:
            return 1
        m=(left+right)/2
        if not level or min(Y[0],Y[-1])<=0:
            print("check failed", name, left, right, float(polynomial.at(left)), float(polynomial.at(right)))
            raise ArithmeticError(name)
        return check(left,m,level-1)+check(m,right,level-1)
    print(name,a,b,check(a,b,depth))

x=Poly(0,1)
k0=Q(116,25)
U=sum((x**(2*i))*Q(1,4**i*factorial(i)**2) for i in range(31))
V=sum((x**(2*i+1))*Q(1,2*4**i*factorial(i)*factorial(i+1)) for i in range(31))
assert Q(2*16**31,factorial(31)**2)<Q(1,10**29)
eps=Q(1,10**18)
assert U.at(8)<430 and V.at(8)<430
J=U**2-V**2
F=x*x*J-x*U*V
Z=(2*x*x*V-x*U)*F-x*x*V*U**2
positive("Z",Q(3,4)*U**3-Z-eps,1,7)
u,v=U.at(7),V.at(7)
assert (Q(1,2)*U**3-Z).at(7)>eps
assert F.at(7)+eps<Q(56,100)*u*u and v>Q(92,100)*u+eps
assert 7**3/u**2+Q(1,2)<Q(9,10)*Q(92,100)**2
# Values near x=0
u,v=U.at(k0),V.at(k0)
assert v/u*k0+eps<Q(4104,1000)
assert v/u>Q(88,100)+eps and V.at(Q(7,5))/U.at(Q(7,5))<Q(58,100)-eps
v1=U.at(1)
assert V.at(1)/v1+F.at(1)/v1**2+eps<Q(81,100)
assert Q(45,100)**2*Q(3,2)**2*(U.at(8)-U.at(Q(7,5)))**2 > Q(8**5,2)
# For k≤8 and x≥7/5, E≤1/2. Bound (k-x)^2/k^3 by its maximum.
for a,b in [(Q(7,5),Q(8,3)),(Q(8,3),8)]:
    if a<Q(8,3):
        P=x**3*(1-(1-Q(1,8)*x)**2)-Q(1,9)*U**2
    else:
        P=x*x*(1-(1-Q(1,8)*x)**2)-Q(3,4*8**3)*(8-x)**2*U**2
    positive("E",P-eps,a,b)
# Secants of the positive truncation are lower bounds on true secants.
def sec(b):
    return (U-U.at(b)).quo(b)
positive("long",Q(9,10)*x*x*sec(8)**2-8**3*x*x-48*U**2-eps,Q(7,5),7)
ratio = Q(177,100)
positive("tangent", x*(J-1)-ratio*(F-Q(1,2)*x*x)-eps, Q(1,2), 7)
assert F.at(7) > Q(1,2)*U.at(7)**2+eps
assert 1-Q(31,4900)-7/U.at(7)**2 > Q(56,100)*ratio+eps
assert (V.at(k0)/U.at(k0) - (1-Q(54,100)/k0))>eps
for m,kbase,last,c in [(Q(76,100),k0,5,Q(3,5)),(Q(9,10),5,8,Q(1,2))]:
    P=x*(J-1)-m*(F-x*x*Q(1,2))
    positive("Gbonus",P-2*(c+Q(4,100))**2*V**2-eps,2,3)
    positive("Greg",P-2*c*c*V**2-eps,1,last)
    v1=U.at(1)
    # For every x<=1, [2,3] lies inside [x,k].
    extra=Q(4,100)*(U.at(3)-U.at(2))
    assert extra+eps<Q(45,100)*v1
    L0=c*(U.at(kbase)-v1)+extra
    L1=c*(U.at(kbase)-U.at(Q(7,5)))
    assert Q(1,2)-Q(88,100)/kbase < L0**2/(4*kbase**3)
    assert (1-1/kbase)**2/2 - Q(7,100)*v1**2/kbase+eps < L1**2/(4*kbase**3)
    positive("short",c*c/2*x*x*sec(kbase)**2-kbase*x*x-Q(3,4)*U**2-eps,Q(7,5),kbase)
    positive("short_diag",c*c/2*x*x*V**2-x**3-Q(3,4)*U**2-eps,kbase,last)
# For x>=7, p+F/x-x/U² >= .99, F<=.56 so 2kG>=.486 U². This exceeds 2(.45)^2.
assert Q(99,100)-Q(9,10)*Q(56,100)>2*Q(45,100)**2
assert 2*Q(45,100)**2*Q(3,2)**2 > Q(9,10)
def atanh_series(y):
    return sum(y**(2*j+1)/(2*j+1) for j in range(10))
def w_lower(k):
    t=2*k/Q(54,100)-1
    n=0
    while t>=2:
        n+=1
        t/=2
    low=n*atanh_series(Q(1,3))+atanh_series((t-1)/(t+1))
    return Q(int(low*100000),100000)
assert w_lower(Q(8))>Q(3,2)
assert w_lower(Q(100))>Q(295,100)
def collision(M,d):
    assert (M-1)*(1-d)>=Q(5,4)
    c=(M-1)*(1-x)
    R=(x-d)*(1+2*c)**2+Q(314,100)*(1-x)**2*(8*c*c-(1+2*c)**2)
    with redirect_stdout(StringIO()):
        positive("collision",R,0,d)
        return 1
def cell(l,r,m):
    w=w_lower(l)
    dif=sum((2*w)**(2*j)/(2*factorial(2*j)) for j in range(2,9))
    L=Q(22,7)*r/w*(1-dif/r**2)
    min_Lambda=(Q(885,1000)+m/2)*l-Q(1005,1000)
    d=max(Q(1,2),(L-Q(728,100))/min_Lambda)
    return collision(m*l,d)
n=0
for j in range(464,500):
    n+=cell(Q(j,100),Q(j+1,100),Q(76,100))
l=Q(5)
while l<100:
    r=Q(int(l*101),100)
    n+=cell(l,r,Q(9,10))
    l=r
assert l>=100
assert Q(22,7)/Q(295,100)/(Q(1335,1000)-Q(1005,100000)) < Q(82,100)
n+=collision(Q(90),Q(82,100))
print("Collision tests passed on",n,"subintervals.")

# Cap comparison
c=Q(5,3)
# The derivative of Z'-c Z is nonnegative on x>=3.
H=sum(Q(factorial(2*j),4**j*factorial(j)**4)*x**(2*j-2)*(2*j-c*x) for j in range(1,7))
positive("cap_derivative",H,0,3)
assert U.at(k0)>13
for a in (Q(88,100),Q(1)):
    assert a>Q(49,100)*(1+a*a*Q(169,168))
xs=list(map(Q,("0","1/16","1/8","1/4","1/2","3/4","1","3/2","2","5/2")))
ys=[Q(j,1000) for j in (0,638,870,1148,1441,1598,1695,1805,1865,1900)]
assert all(y*y<=4*(1-1/(1+Q(885,1000)*t)**2) for t,y in zip(xs,ys))
sl=[(Y-y)/(X-t) for X,t,Y,y in zip(xs[1:],xs,ys[1:],ys)]+[-c*ys[-1]]
assert all(s<t for s,t in zip(sl[1:],sl))
ex=[Q(j,100000) for j in (90108,81194,65925,43460,28651,18888,8209,3568,1551)]
assert all(e*sum((c*t)**j/factorial(j) for j in range(17))>=1 for e,t in zip(ex,xs[1:]))
res=sl[0]+sum((s-t)*e for s,t,e in zip(sl[1:],sl,ex))
print("cap result",res)
assert Q(49,100)*res>Q(1007,1000)
print("Cap tests passed.")

