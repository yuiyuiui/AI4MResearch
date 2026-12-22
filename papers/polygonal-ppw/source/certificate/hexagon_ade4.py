"""Volterra propagation with two-sided bounds and optimized Hardy multiplier."""
"""Hermite density envelopes and variable Hardy bound for the signed radial difference."""
from balance_phase import R,ctx,moment,dk,rho
from projection_check import partial
from functools import lru_cache
from math import factorial
if not __debug__:raise RuntimeError('assertions required')
ctx.prec=164
ctx.threads=1
D=128
def env(n,E,plus=False):
    h=R(1)/n
    N=n-1
    m=12*D
    a=1 if plus else 0
    s=-1 if plus else 1
    r=[(-h*i/D).exp() for i in range(m+1)]
    x=[1+s*v**N for v in r]
    w=[R(0)]*(m+1)
    beta=R(0)
    for k in range(2,N):
        b=2*N-k
        g=1/(n**5*(moment(1,n,k)-R('.395')*moment(0,n,k)))
        z=r[m]**k/(x[m]**2 if plus else 1)
        y=lambda i:r[i]**k-R(k)/b*r[i]**b
        last=y(m)
        for i in range(m-1,a-1,-1):
            v=y(i)
            z+=(v-last)/x[i+(0 if plus else 1)]**2
            last=v
            w[i]+=g*z*z
        w[m]+=g*r[m]**(2*k)/(x[m]**4 if plus else 1)
        beta+=g*(R(2)*k*(N-k)/(N*N))**2
    for i in range(a,m+1):
        w[i]=x[i]**(-R(4)/N)*(-2*s*(E*w[i]).sqrt()).exp()
    if plus:
        u=R(N)/(2*n)
        B=R(4)/N+2*u/u.tanh()*(beta*E).sqrt()
        return w,B
    return w

if not __debug__:raise RuntimeError('assertions required')
@lru_cache(None)
def weights(n):
    h=R(1)/n
    def a(z):return (1-(-2*z).exp())**(4*h)
    L=R(0);U=R(0);f=R(0);g=R(0)
    P=R(0);Z=R(0);pj=R(0)
    out=[]
    for i in range(2*n*D):
        t=R(i)/D
        v=R(i+1)/D
        x,y=2*h*t,2*h*v
        pk=partial(y)[3]
        if y<=1:m=pj;b=pk
        else:
            e=(y-x)*y*y*(-x).exp()
            m=(pj-e).lower()
            b=(pj+e).upper()
        assert m>=0
        a1=a(v)
        if i:
            a0=a(t)
            da=a1-a0
            lu=L+(m+2*h*f)/(D*a1)
            lf=f+da*L
            uu=(U+(b+2*h*g)/(D*a0))/(1-2*h*da/(D*a0))
            ug=g+da*uu
            C=x+t*(m+2*h*f)/(a1*uu)
        else:
            lu=lf=R(0)
            uu=y.exp()*v*y**3/(3*a1*(4-4*h))
            ug=uu*a1
            C=R(0)
        if v<=R('.5'):C=max(C.lower(),((1-R('1.25')*y**2)*(4-4*h-2*y)).lower())
        assert C>R('2.1')
        lo=P
        P+=m/D;Z+=b/D
        if i<10*D:
            wtlo=lo*t/v.sinh()**2/D
            wthi=Z*v/t.sinh()**2/D if i else 8*h**3*v**4/3
        else:wtlo=wthi=R(0)
        gain=max(R(1),(a(t)*L/Z).lower())
        out.append((C,wtlo,wthi,gain))
        L,U,f,g=lu,uu,lf,ug
        pj=pk
    return out
def test(n,E,sc='2.5',v0='1',exp=1):
    W=env(n,E)
    h=R(1)/n
    u=R(sc)
    w=R(v0)
    def shape(t):return (1+(t/u)**exp)**(-w/exp)
    def rate(t,v,C):
        q=(t/t.sinh())**2 if t>0 else R(1)
        c=1+(v/u)**exp
        return 2*h*(shape(t)+q/shape(v))/(C-1-w*(1-1/c))
    T=R(2*n)
    tail=2*h*(shape(T)+(T/T.sinh())**2/shape(T))/(3-w)
    assert 0<tail<1 and 0<w<=R('1.8')
    a=min(R(1),((1-tail)/(1+tail)*W[-1]).lower())
    r=L=R(0)
    for i,(C,x,y,gain) in reversed(list(enumerate(weights(n)))):
        t=R(i)/D
        v=R(i+1)/D
        dt=rate(t,v,C)
        assert 0<dt<1,(i,dt)
        c=(1-dt)/(1+dt)*gain
        a=min(a,(c*W[min(12*D,i)]).lower())
        r+=x
        L+=(1-a)*y
    return W[0],1-L/r
def upper(n,E):
    w,b=env(n,E,True)
    h=R(1)/n
    assert b<1
    def P(t):
        y=(-2*h*t).exp()
        return (1-y)**2*(1-R('.34')*y)
    e=max((P(R(i+1)/D)*(w[i]-1)).upper() for i in range(D,len(w)))
    e=max(e,(w[-1]-1).upper())
    f=lambda t:R('2.64')*h*h*(w[D]*t**(2-b)-t**2)
    f0=min(R(1),((1-b/2)*w[D])**(1/b))
    return w[D],b,max(e,f(f0).upper())


