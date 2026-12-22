"""Hermite density envelopes and variable Hardy bound for the signed radial difference."""
from balance_phase import R,ctx,moment,dk,rho
from projection_check import partial
from functools import lru_cache

if not __debug__:raise RuntimeError('assertions required')
ctx.prec=164
ctx.threads=1
D=512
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
        g=1/(n**5*(moment(1,n,k)-R('.3945')*moment(0,n,k)))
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
        out.append((C,a(t)*L,partial(y)[1]))
        L,U,f,g=lu,uu,lf,ug
        pj=pk
    return out
def rows(n,E,sc='2.5',v0='1'):
    W=env(n,E)
    h=R(1)/n
    def shape(t):return (1+t/R(sc))**(-R(v0))
    def rate(t,v,C):
        q=(t/t.sinh())**2 if t>0 else R(1)
        return 2*h*(shape(t)+q/shape(v))/(C-1-R(v0)*v/(R(sc)+v))
    T=R(2*n)
    tail=2*h*(shape(T)+(T/T.sinh())**2/shape(T))/(3-R(v0))
    assert 0<tail<1 and 0<R(v0)<=R('1.8')
    S=R(0)
    U=[R(0)]*(n-3)
    def di(x):return n*(2*h*x).sinh()/4
    vA=[]
    for i,(C,Y,P) in enumerate(weights(n)):
        t=R(i)/D
        v=R(i+1)/D
        dt=rate(t,v,C)
        assert 0<dt<1
        g=((1-dt)/(1+dt)*W[min(12*D,i)]*Y*4*(1-rho)*n**3).lower()
        S+=P*4*n**3/D
        if not i:continue
        def pk(x,k):return ((2*h*(n-k)*x).sinh()-(n-k)*(2*h*x).sinh())/2
        for k in range(2,n-1):
            U[k-2]+=g*pk(t,k)/v.sinh()**2/D
        vA.append((g,S,t,v,di(t)/v.sinh()**2,di(v)/t.sinh()**2,pk(t,n-2)/v.sinh()**2,pk(v,n-2)/t.sinh()**2))
    N=48
    def u(k):return dk(k)[0]/k**2
    V=[4*n**5*sum((l+1)*(u(n*l+k)-(n-k)*(u(n*l+n-1)-u(n*l+n+1))-u(n*l+2*n-k)) for l in range(N))+2*(1+R(1)/N)/(3*(N-1)**3) for k in range(2,n-1)]
    print('ratios',sc,v0,*[(v/w).str(7) for v,w in zip(U,V)],flush=True)
    assert all(v>w*R(x) for v,w,x in zip(U,V,['.271','.314','.333','.341']))
    def split(k):
        first=R(8)/3*(1+(h/D)**2)/8/D**4
        tail=16*n**3*R('.174')*T*(-2*(n-2)*h*T).exp()/(1-(-2*T).exp())**2/(2*(n-2)*h-1/T)
        mi,ma=R(10),R(10)
        a=b=R(0)
        for g,w,t,v,dl,du,pl,pu in reversed(vA[:int(k*D)-1]):
            a+=g*dl/D;b+=w*du/D;mi=min(mi,(a/b).lower())
        b+=first
        mi=min(mi,(a/b).lower())
        a=b=R(0)
        for g,w,t,v,dl,du,pl,pu in vA[int(k*D)-1:]:
            a+=g*pl/D;b+=w*pu/D;ma=min(ma,(a/b).lower())
        b+=tail
        ma=min(ma,(a/b).lower())
        assert min(mi,ma)>R('.335')
        print('separation',k,mi,ma)
    split(3)
if __name__=='__main__':
    rows(7,R('.2305'))

