"""Enclose the trial substitution in the linear part of the full signed mass.

See the corresponding derivation in the paper. All fields use the energy-normalized five18.json trial.
"""
from adj5cert_metric import R, Poly, ctx, read_modes, eps, h, n, a0, b0, q
from functools import lru_cache
if not __debug__:
    raise RuntimeError("Assertions are required")

def make_high(trials):
    # Relative to U >= (1-r^2)/sqrt(2).
    def quotient(p,b):
        assert all(v.is_zero() for k,v in enumerate(p.coeffs()) if k<b or (k-b)%2)
        a=p.coeffs()[b::2]
        assert sum(a).contains(0)
        return abs(b),Poly([sum(a[:j+1]) for j in range(len(a)-1)])
    parts=[[quotient(p,abs(k)) for k,p in z.f.items() if k!=i] for i,z in enumerate(trials)]
    @lru_cache(None)
    def shift(j):
        p=Poly([R(j)/32,1])
        return [[(k,y(p)) for k,y in ls] for ls in parts]
    def high(x):
        j=round(float(x)*32)
        u=x-R(j)/32
        r=x.sqrt()
        return [(R(2).sqrt()*sum(r**k*abs(y(u)) for k,y in ls)).upper() for ls in shift(j)]
    return high

def angular():
    def squared(s):
        c=[R(1)]
        for k in range(1,9):
            c.append(c[-1]*((k-1+s)/k)**2)
        assert c[-1]>0
        return Poly(c[:-1]),c[-1]
    F0,C0=squared(2*h)
    F1,C1=squared(-h)
    F2,C2=squared(-3*h)
    def bound(z):
        x=z*z
        P2=(1+z)**(2*h)*(1+x)/(1-x)
        # Centered regular weight. In the negative term the same mean
        # may be used throughout as a single enclosing interval.
        V=x**8/(1-x)
        m=F0(x)+R(0,(C0*V).upper())
        H2=F1(x)+C1*V-2*m*F2(x)+(1+x)*m*m
        assert H2.upper()>=0 and P2>0
        return P2.upper().sqrt(),min(H2.upper(),P2.upper()).sqrt()
    return bound

def run(N=512,T=24):
    assert ctx.prec==320 and ctx.threads==1
    trials=list(read_modes())
    high=make_high(trials)
    ang=angular()
    rt=R(2).sqrt()
    AB=R(1)+3*h**3
    hh=[6*h**3*R('1.845'),15*h**3*R('2.123')]
    # Optional use of (220) with K=512.
    assert ((1+R(512).log())/4).sqrt()<R('1.35')
    assert 15*h**3*(2/R(512)**(1+h)+R('1.03')/512)<R('.0004')
    c_h=R('.95')
    c_m=[R('.5'),R('.65')]
    def denom(i,t):
        c=c_m[i]
        return c*(1-c)+2*c*i*h*t,c_h*(1-c_h)+2*c_h*(1-i*h)*t
    first=R(1)/N
    best={}
    def record(i,cutoff,y,t):
        assert y.is_finite() and y>=0
        if (i,cutoff) not in best or y.upper()>best[i,cutoff][0]:
            best[i,cutoff]=y.upper(),t
    for i,z in enumerate(trials):
        C=AB+hh[i]+rt*z.sup
        for t in (R(0),R(T)):
            dm,dh=denom(i,t)
            # In either endpoint range use the whole-field bound.
            if t==0:
                L=4*a0*first*(1+first)*2**(2*h)
            else:
                L=4*a0*T*T*(-2*h*T).exp()*ang((-R(T)).exp())[0]**2
            for k in (False,True):
                record(i,k,C*C*L/min(dm.lower(),dh.lower()),t)
    for l in range(1,N*T):
        t=R(l)/N
        v=t+first
        z=(-t).exp()
        x=(-2*h*t).exp()
        K,H=ang(z)
        # For a radial cell use a genuine interval for H, which need
        # not be monotone. K is increasing in z.
        _,H=ang(z.union((-v).exp()))
        w=4*x*v*v*min((a0/(1+(-2*v).exp())).upper(),(b0/(1-z*z)).upper())
        trial_high=high(x.union((-2*h*v).exp()))
        for i,th in enumerate(trial_high):
            dm,dh=denom(i,t)
            e=eps[i]*rt/(1-x)
            A=2*AB+e*(h*v).sqrt()
            for k in (False,True):
                B=th+hh[i]
                if k:
                    B=min(B.upper(),(2*th+R('1.35')*e+R('.0004')).upper())
                L=w*((A*H+B*K)**2/dm+((A+B)*K)**2/dh)
                record(i,k,L,t)
    print('precision',ctx.prec,'N,T',N,T)
    for k in (False,True):
        C=[]
        for i in (0,1):
            v,t=best[i,k]
            c=rt*n*h.rsqrt()*q**(1-i)*eps[i]*v.sqrt()
            print('cutoff',int(k),'mode',i,'max^2',v.str(12),'left',t.str(8),'cost',c.str(12))
            C.append(c)
        print('total',sum(C).str(12))
        assert sum(C)<R('.00553' if k else '.00603')
if __name__=='__main__':
    run()
