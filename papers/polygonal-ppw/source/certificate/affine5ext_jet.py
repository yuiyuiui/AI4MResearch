"""Real polynomials in four variables with an absolute radial remainder.
A degree k code is the integer sum of powers of 16 for the k coordinates.
"""
from math import factorial
from functools import lru_cache
from flint import arb as R


def norm(x):
    return sum((abs(t).upper())**2 for t in x).sqrt().upper()


X = [1, 16, 256, 4096]


@lru_cache(None)
def weight(key, k):
    v = 1
    for i in X:
        v *= factorial((key//i)%16)
    return R(v)/factorial(k)


def polynorm(coeff, k):
    if not coeff:
        return R(0)
    if len(coeff)==1:
        return abs(next(iter(coeff.values()))).upper()
    return sum(abs(v).upper()**2*weight(key,k) for key,v in coeff.items()).sqrt().upper()


def addprod(poly, p, q):
    for k,v in p.items():
        for j,u in q.items():
            a=k+j
            if a in poly:
                poly[a] += v*u
            else:
                poly[a] = v*u


def plus(p,q):
    a=p.copy()
    for k,v in q.items():
        if k in a:
            a[k] += v
        else:
            a[k] = v
    return a


class Jet:
    @classmethod
    def init(cls, order, radius):
        assert 3<=order<=12 and radius>0
        cls.order=order
        cls.radius=R(radius)
        cls.degrees=range(order+1)

    def __init__(self,c=None,terms=None,rem=R(0)):
        if terms is None:
            terms=[{} for _ in self.degrees]
            terms[0]={0:R(c)}
        self.terms=terms
        self.c=terms[0][0]
        self.rem=rem.upper()
        self.bounds=None

    def bound(self):
        if self.bounds is None:
            self.bounds=[polynorm(p,i) for i,p in enumerate(self.terms)]
            self.tail=[self.rem]*(self.order+2)
            for i in reversed(self.degrees):
                self.tail[i]=(self.bounds[i]+self.radius*self.tail[i+1]).upper()
        return self

    @classmethod
    def variable(cls,i):
        t=[{} for _ in cls.degrees]
        t[0]={0:R(0)}
        t[1]={X[i]:R(1)}
        return cls(terms=t)

    @classmethod
    def family_product(cls,g,length,i,j):
        p,q=i*length,j*length
        if length==5:
            return cls.linear_product(g,p,q)
        assert length==15 and cls.order>=4
        basis=[[0],X,[x+y for i,x in enumerate(X) for y in X[:i+1]]]
        out=[{} for _ in cls.degrees]
        for h,r in enumerate(basis):
            for k,s in enumerate(basis):
                outrow=out[h+k]
                for l,x in enumerate(r,(0,1,5)[h]):
                    for m,y in enumerate(s,(0,1,5)[k]):
                        outrow[x+y]=outrow.get(x+y,0)+g[p+l][q+m]
        return cls(terms=out)

    @classmethod
    def linear_product(cls,g,p,q):
        a=[{} for _ in cls.degrees]
        a[0]={0:g[p][q]}
        a[1]={x:g[p+j][q]+g[p][q+j] for j,x in enumerate(X,1)}
        for i,x in enumerate(X,1):
            for j,y in enumerate(X,1):
                if i==j:
                    a[2][x+y]=g[p+i][q+j]
                elif j<i:
                    a[2][x+y]=g[p+i][q+j]+g[p+j][q+i]
        return cls(terms=a)

    def __add__(self,b):
        if not isinstance(b,Jet):
            p=self.terms.copy()
            p[0]={0:self.c+b}
            return Jet(terms=p,rem=self.rem)
        return Jet(terms=[plus(p,q) for p,q in zip(self.terms,b.terms)],rem=self.rem+b.rem)
    __radd__=__add__

    def __neg__(self):
        return Jet(terms=[{k:-v for k,v in p.items()} for p in self.terms],rem=self.rem)

    def __sub__(self,b):
        return self+(-b)

    def __rsub__(self,b):
        return b+(-self)

    def product_error(self,b):
        self.bound()
        b.bound()
        return self.rem*b.tail[0]+sum(self.bounds[i]*b.tail[self.order+1-i] for i in self.degrees)

    def __mul__(self,b):
        if not isinstance(b,Jet):
            return Jet(terms=[{k:v*b for k,v in p.items()} for p in self.terms],
                       rem=self.rem*abs(b))
        out=[{} for _ in self.degrees]
        for i,p in enumerate(self.terms):
            if p:
                for j in range(self.order+1-i):
                    addprod(out[i+j],p,b.terms[j])
        return Jet(terms=out,rem=self.product_error(b))
    __rmul__=__mul__

    def inverse(self):
        low=abs(self.c)-self.radius*self.bound().tail[1]
        assert low>0
        p=[{0:1/self.c}]
        for i in range(1,self.order+1):
            q={}
            for j in range(1,i+1):
                addprod(q,self.terms[j],p[i-j])
            p.append({k:-v/self.c for k,v in q.items()})
        rem=self.product_error(Jet(terms=p))/low
        return Jet(terms=p,rem=rem)

    def __truediv__(self,b):
        if isinstance(b,Jet):
            return self*b.inverse()
        return self*(R(1)/b)

    def __rtruediv__(self,b):
        return self.inverse()*b

    def __gt__(self,x):
        return self.lower()>x

    def upper(self):
        return (self.c+self.radius*self.bound().tail[1]).upper()

    def lower(self):
        return (self.c-self.radius*self.bound().tail[1]).lower()

    def absolute(self):
        return self.bound().tail[0]

    def variation(self):
        return self.radius*self.bound().tail[1]

    def scaled(self,p,rmin):
        self.bound()
        return self.tail[p]+sum(self.bounds[j]/rmin**(p-j) for j in range(p))

    def quadbound(self,beta=0):
        p=self.terms[2]
        return max((p[2*x]+(beta if x>=X[2] else 0)
                           +sum(abs(p[x+y])/2 for y in X if x!=y)).upper() for x in X)

    def curvature(self):
        self.bound()
        val=self.quadbound()+self.radius*self.tail[3]
        if self.order>=4:
            # Separate cubic monomials containing beta. Their multinomial
            # weight is at most 3 |beta|^2 |x|^4 by the union bound.
            pure={k:v for k,v in self.terms[3].items() if k<X[2]}
            C=polynorm(pure,3)
            gap=R(10)
            err=self.radius*C+self.radius**2*(3*self.bounds[3]**2/(4*gap)+self.tail[4])
            val=min(val.upper(),(self.quadbound(beta=gap)+err).upper())
        return val.upper()

    def quadupper(self,rmin):
        self.bound()
        return (max(R(0),self.c.upper())/rmin**2+self.bounds[1]/rmin+self.curvature()).upper()

    def report(self):
        self.bound()
        return (float(self.c),[float(z) for z in self.bounds[1:]],float(self.rem))
