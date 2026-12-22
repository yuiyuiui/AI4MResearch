"""Ball arithmetic disk energy and SC forms on finite real Fourier-polynomial vectors."""
from math import comb, factorial
from flint import arb as R, arb_poly as Poly, ctx

def add(*args):
    y={}
    for f in args:
        for k,p in f.items():
            y[k]=y.get(k,Poly([]))+p
    return y

def scale(f,a):
    return {k:p*a for k,p in f.items()}

def spin(f,s):
    return {k+s:p for k,p in f.items()}

def ang(f):
    return {k:p*k for k,p in f.items()}

def divided(f):
    return {k:p.right_shift(2) for k,p in f.items() if k}

def product(f,g):
    y={}
    for k,p in f.items():
        for j,q in g.items():
            y[k-j]=y.get(k-j,Poly([]))+p*q
    return y

def integral(f):
    return sum(a/(i+2) for i,a in enumerate(f.get(0,Poly([])).coeffs()))

def dot(f,g):
    return sum((p*g[k]).left_shift(1).integral()(1) for k,p in f.items() if k in g)

def energy(f,g):
    return sum((p.derivative()*g[k].derivative()).left_shift(1).integral()(1)+
               (p*g[k]).right_shift(1).integral()(1)*k**2
               for k,p in f.items() if k in g)

def lap(f):
    return {k:Poly([p[i]*(i*i-k*k) for i in range(2,len(p))]) for k,p in f.items()}

def zernike(k,ls):
    u=Poly([0,0,1])
    p=Poly([])
    C=D=R(0)
    for l,z in enumerate(ls):
        b=z*R(2*l+k+2).sqrt()/(R(2).sqrt()*(l+1))
        q=sum((u-1)**(l-h)*u**h*(comb(l+1,h)*comb(l+k,l-h)) for h in range(l+1))
        p+=q*b
        C+=abs(b)*(l+1)
        D+=abs(b)*(l+1)*4*(l+1)*(l+k+1)
    return ((1-u)*p).left_shift(k),C,D

class Vector:
    def __init__(self,n,j,c,unit=False):
        if unit:
            z=sum(x*x for row in c for x in row).sqrt()
            c=[[x/z for x in row] for row in c]
        self.f={}
        self.sup=self.ld=self.shifted=R(0)
        for m,row in enumerate(c,start=-len(c)//2+1):
            k=n*m+j
            p,C,D=zernike(abs(k),row)
            self.sup+=C
            self.ld+=D
            self.shifted+=abs(n*m)*C
            self.f[k]=p
        self.d=lap(self.f)
        self.mass=energy(self.f,self.f)
        if unit:
            assert abs(self.mass-1)<R("1e-19")

class Forms:
    # Each term describes r^h A(z^n) B(conjugate z^n) with scalar coefficients.
    def __init__(self,n,P):
        self.n=n
        self.P=P
        self.den={}
        self.radial=Poly([1,0,-1])
        self.w={}
        for p in [1,2]:
            c=[R(1)]
            for s in range(1,P+1):
                c.append(c[-1]*(2*p+n*(s-1))/(n*s))
            self.w[p]=Poly(c)
    def convolve(self,f,g):
        return [(a+b,(p*r).truncate(self.P+1),(q*s).truncate(self.P+1))
                for a,p,q in f for b,r,s in g]
    def factor(self,j,d,a):
        P=self.P
        n=self.n
        unit=Poly([1])
        one=Poly([0]+[1]*P)
        hi=Poly([d+a/j]+[d+a/(n*k+j) for k in range(1,P+1)])
        lo=Poly([0]+[d-a/(n*k-j) for k in range(1,P+1)])
        # F/i, positive and negative powers
        y=[(j,hi*(-2),unit),(0,one*(2*d),unit),
           (-j,unit,lo*2),(0,unit,one*(-2*d))]
        def deriv(p):
            return p.derivative().left_shift(1)*n
        # d_theta Re(F)
        t=[(j,deriv(hi),unit),(-j,deriv(lo),unit),(0,deriv(one)*(-2*d),unit)]
        dd=t+[(h,b,c) for h,c,b in t]
        return y,dd
    def terms(self,j,d,a,op,p):
        W=[(0,self.w[p],self.w[p])]
        if op=='1':
            return W
        y,dd=self.factor(j,d,a)
        if op=='A':
            return self.convolve(W,y)
        if op=='D':
            return self.convolve(W,dd)
        assert op=='A2'
        return self.convolve(self.convolve(W,y),[(h,s,r) for h,r,s in y])
    def table(self,j,d,a,op,p,z):
        # z[k] contains the radial polynomial multiplying exp(i k theta).
        # The product coefficient uses analytic index s and anti-analytic index s+k/n.
        n,P=self.n,self.P
        terms=[(h,r.coeffs(),s.coeffs()) for h,r,s in self.terms(j,d,a,op,p)]
        total=R(0)
        if op!='A':
            z={k:z.get(k,Poly([]))+(z.get(-k,Poly([])) if k>0 else Poly([]))
               for k in set(abs(x) for x in z)}
        for k,q in z.items():
            assert k%n==0
            m=k//n
            if abs(m)>P:
                continue
            u,v=max(0,-m),max(0,m)
            sh=2*j
            f={}
            for h,h1,h2 in terms:
                h=h+sh
                x=f.setdefault(h,[R(0)]*(P+1))
                for l in range(min(len(h1)-u,len(h2)-v)):
                    x[l]+=h1[l+u]*h2[l+v]
            # Group the exponents h with their residue classes modulo 2n.
            # The inner product against q is a Cauchy sum.
            for h,x in f.items():
                if not len(q):
                    continue
                total+=self.moment(q,x,abs(k)+h-sh+2)
        return total
    def moment(self,q,x,b):
        n,P=self.n,self.P
        # y_l = sum_t q_t / (2*n*l+b+t).
        # Separate t by residue. An identically zero coefficient of degree
        # leading to a nonintegrable monomial is skipped only after a check.
        coeff=q.coeffs()
        out=R(0)
        X=Poly(x[::-1])
        for r in range(min(2*n,len(q))):
            w=coeff[r::2*n]
            if all(t.is_zero() for t in w):
                continue
            h0=b+r
            m=len(w)
            # Convolve reversed denominator against x, returning the first m moments.
            key=(h0,m)
            if key not in self.den:
                self.den[key]=Poly([R(1)/(2*n*l+h0) if 2*n*l+h0>0 else R(0)
                                    for l in range(P+m)])
            if h0<=0:
                assert x[0].is_zero() or w[0].is_zero()
                assert h0+2*n>0
            z=X*self.den[key]
            out+=sum(v*z[P+i] for i,v in enumerate(w))
        return out
    def tail(self,j,d,a,p,k,op,shift=0,cut=None):
        n,P=self.n,self.P
        low=abs(d+a/j)
        d,a=abs(d),abs(a)
        T=R(n*(P if cut is None else cut))/2-2*j+2-shift
        g=R(4*p)/n
        assert T>0 and k+1>g
        den=1+2*T/n
        log=den.log()
        if op=='1':
            c=[R(1)]
        if op in ('A','A2'):
            u=2*low+8*d*j/n
            v=8*a/n
            c=[u+v*log,v]
            if op=='A2':
                c=[c[0]**2,2*c[0]*v,v*v]
        if op=='D':
            v=8*a*j/n
            c=[8*d*j*j/n+16*a*j/n+v*log,v]
        return den**g*(2**k)/T**(k+1)*(c[0]*factorial(k)+sum(
            x*factorial(m)/(1+k-g)**(m+1) for m,x in enumerate(c)))
    def form(self,j,d,a,p,op,z,k,bound,shift=0):
        c=self.table(j,d,a,op,p,z)
        t=self.tail(j,d,a,p,k,op,shift,max(self.P,2*self.P+2-max(abs(m)//self.n for m in z)))*bound
        return c+R(0,t.upper())
