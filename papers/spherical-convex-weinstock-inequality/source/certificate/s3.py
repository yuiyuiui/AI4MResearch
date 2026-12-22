"""S^3 hemisphere Weinstock comparison. Integer interval certificate.

Run with ordinary Python 3, stdlib only. No tolerances or floating point
arithmetic are used in the bounds. See the accompanying paper for the implications.
"""
from math import isqrt, factorial
from fractions import Fraction
from bisect import bisect_right

S=10**24

class I:
    __slots__=('lo','hi')
    def __init__(self,lo,hi=None):
        self.lo=lo
        self.hi=lo if hi is None else hi
        if self.lo>self.hi: raise ValueError("empty interval")
    def __neg__(self):
        return I(-self.hi,-self.lo)
    def __add__(self,y):
        if isinstance(y,int): y=I(S*y)
        return I(self.lo+y.lo,self.hi+y.hi)
    __radd__=__add__
    def __sub__(self,y): return self+(-y)
    def __rsub__(self,y): return (-self)+y
    def __mul__(self,y):
        if isinstance(y,int):
            return I(self.lo*y,self.hi*y) if y>=0 else -self*(-y)
        z=(self.lo*y.lo,self.lo*y.hi,self.hi*y.lo,self.hi*y.hi)
        return I(min(z)//S,-(-max(z)//S))
    __rmul__=__mul__
    def __truediv__(self,y):
        if isinstance(y,int):
            if y<=0: raise ValueError('division')
            return I(self.lo//y,-(-self.hi//y))
        if y.lo<=0: raise ValueError('division')
        return self*I(S*S//y.hi,-(-S*S//y.lo))
    def sqrt(self):
        return I(isqrt(self.lo*S),1+isqrt(self.hi*S))
    def __repr__(self):
        return '[%d,%d]e-6'%(self.lo//(S//10**6),-(-self.hi//(S//10**6)))

def req(test,*args):
    if not test: raise ValueError(*args)

def hull(x,y): return I(min(x.lo,y.lo),max(x.hi,y.hi))
def up(x): return I(x.hi)
def down(x): return I(x.lo)
def Q(n,d): return I(S*n)/d

def atan_inv(n):
    t=sum(Fraction((-1)**k,(2*k+1)*n**(2*k+1)) for k in range(26))
    h=Fraction(1,53*n**53)
    return I(int(t*S),int((t+h)*S)+1)

L=8*atan_inv(5)-2*atan_inv(239)
M=L/2
N=2000
J0=1300
BLOCK=5

class Node:
    def __init__(self,i):
        r=self.r=L*i/N
        if i==0: s,c=I(0),I(S)
        elif i==N: s,c=I(S),I(0)
        else:
            # Alternating series through degrees 31 and 30. Both next
            # terms and alternating remainders are below 1/S.
            v=I(S)
            a,b=I(0),I(0)
            for j in range(32):
                term=v*((-1)**(j//2))/factorial(j)
                if j%2: a=a+term
                else: b=b+term
                v=v*r
            s,c=a+I(-1,1),b+I(-1,1)
        self.s,self.c=s,c
        self.Y=y=(r-s*c)/2
        self.A=A=s*s
        self.h=h=y/(A*s) if i else Q(1,3)
        self.g=g=h*s
        self.p=p=1-2*c*h
        self.w=w=g*g
        self.e=p*p+2*h*h
        self.G=y*p
        self.W=A*w
        self.B=(r*r-A)/2-2*self.W
        self.u=g/p
        if i<N:
            self.moment=(y+(s/c)*(s/c)*(L-r-s*c)/2)/4

def build_cell(i):
    a,b=X[i:i+2]
    z=Cell()
    for name in ('s','c','Y','A','h','g','p','w','e','G','W'):
        setattr(z,name,hull(getattr(a,name),getattr(b,name)))
    s,c,p,h=z.s,z.c,z.p,z.h
    z.wp=2*z.g*p
    z.Hw=2*c*s*h*h
    if i<200:
        pp=I(0,(2*h*s).hi)
        hp=I(0,(h*s/c).hi)
    else:
        pp=2*(h-c*p)/s
        hp=(p-c*h)/s
    z.ep=2*p*pp+4*h*hp
    z.wpp=2*(p*p+z.g*pp)
    z.u=a.u+I(0,(b.r-a.r).hi)*(1-z.g*pp/(p*p))
    if i>0:
        z.H=2*c/s
        z.cf=I(2*S)/z.A
    return z

class Cell: pass

X=[Node(i) for i in range(N+1)]
Ymax=[x.Y.hi for x in X]
req(all(a.Y.hi<b.Y.lo for a,b in zip(X,X[1:])), "volume mesh")
Z=[build_cell(i) for i in range(N)]

def small():
    v=Q(770,1000)
    limit=1500
    req(max(z.u.hi for z in Z[:J0])<=v.lo,'small u')
    req(max((v*z.ep-z.wpp).hi for z in Z[:limit])<0,'small sign')
    k0=v*X[J0].e-2*X[J0].g*X[J0].p
    total=I(0)
    for i in range(J0,N):
        z=Z[i]
        delta=up(v*z.e-z.wp-k0)
        total=total+delta*(X[i+1].Y-X[i].Y)
        if i>=limit-1: req(total.hi<=0,'small integral',i,total)
    print('small radii ok, last integral upper bound',total)

def slope(i):
    # Lower bounds on mean Y from H <= alpha Y + constant.
    for j,a in [(1350,132),(1400,141),(1450,151),(1500,162),
                (1550,169),(1600,173),(1800,176),(1900,169),(2001,155)]:
        if i<j:return Q(a,1000)

def prerequisites(i,j):
    u=I(min(z.u.lo for z in Z[i:j]),max(z.u.hi for z in Z[i:j]))
    req(u.lo>0 and 2*u.lo*u.lo>S*S,'positive residual',i)
    p=slope(i)
    # For all Y, Y+(F(R)-F(Y))/p >= low. Use F increasing.
    low=S
    Tmax=0
    for h,z in enumerate(Z):
        b=X[h+1]
        v=X[h]
        diff=(X[i].G-b.G)*u+(X[i].B-b.B)
        low=min(low,(v.Y+diff/p).lo)
        deriv=z.e*u-z.wp-z.Hw
        Tmax=max(Tmax,(v.G*u-v.W+I(0,(b.Y-v.Y).hi)*deriv).hi)
    t=bisect_right(Ymax,low)-1
    req(t>0,'mean',i,t)
    Y=I(low)
    extra=(I(Tmax)*up(X[j].A-Y/M)).sqrt()
    # Each successful test implies that the minimum radius exceeds d.
    def excludes(l):
        x=X[l]
        return (x.r/4+I(min((M/2).hi,(M*(x.moment+extra)).sqrt().hi))).hi<low
    d,f=0,t
    while d+1<f:
        h=(d+f)//2
        if excludes(h): d=h
        else: f=h
    req(d>0 and excludes(d),'inradius',i,t,d)
    # Choose b<=0, T'(Y) >= b A'(Y) throughout [Y(t),Y(R)].
    b=0
    for z in Z[t:j]:
        deriv=z.e*u-z.wp-z.Hw
        if deriv.lo<0:
            b=min(b,(down(deriv)/down(z.H)).lo)
    return u,t,d,I(b)

def check(i,j):
    u,t,d,b=prerequisites(i,j)
    alpha=Q(53,100)
    req((X[t].w*(1-alpha)+b).lo>=0,'cutoff',i,t,d,b)
    bound,maximum=100*S,0
    costs=[]
    sd=X[d].s
    for h in range(d,N):
        z=Z[h]
        W1=alpha*z.w
        W2=z.w+b
        W=I(max(W1.lo,W2.lo),max(W1.hi,W2.hi))
        wp=z.wp if W2.lo>W1.hi else alpha*z.wp if W1.lo>W2.hi else hull(alpha*z.wp,z.wp)
        c=z.s/sd
        C=z.A*z.A*(1+c+4*z.h*z.h*(c-1))/6
        bound=min(bound,(W/C).lo)
        curvature=(u*z.ep-z.wpp-z.H*wp+z.cf*W)/(2*z.A)
        maximum=max(maximum,curvature.hi)
        if h>=j:
            # Integral of increasing upper envelope, using the Y variable.
            costs.append((maximum,X[h].Y,X[h+1].Y))
    if j==N:
        loss=maximum
    else:
        numerator=I(0)
        for K,a,q in costs:
            numerator=numerator+I(K)*(q-a)*(2*M-a-q)
        loss=(numerator/((M-X[j].Y)*(M-X[j].Y))).hi
    return t,d,b,bound,loss

if __name__=='__main__':
    small()
    worst=10*S
    failures=0
    for i in range(J0,N,BLOCK):
        j=min(i+BLOCK,N)
        t,d,b,bound,loss=check(i,j)
        if bound<=loss: failures+=1
        if i%50==0 or bound<=loss:
            print(i,j,'t,d',t,d,'b',b,'available',I(bound),'required',I(loss))
        worst=min(worst,bound-loss)
    req(failures==0,'failed blocks',failures)
    print('S^3 certificate OK. Minimum slack',I(worst))
