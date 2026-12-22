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
    a=D if plus else 0
    s=-1 if plus else 1
    r=[(-h*i/D).exp() for i in range(m+1)]
    x=[1+s*v**N for v in r]
    w=[R(0)]*(m+1)
    beta=R(0)
    for k in range(2,N):
        b=2*N-k
        g=1/(n**5*moment(0,n,k))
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
@lru_cache(None)
def grid(n):
    h=R(1)/n
    m=2*n*D
    c=R(0);d=R(0);u=R(0)
    out=[]
    pj=R(0)
    for i in range(m):
        t=R(i)/D
        v=R(i+1)/D
        x,y=2*h*t,2*h*v
        pk=partial(y)[3]
        if y<=1:a=pj;b=pk
        else:
            g=(y-x)*y*y*(-x).exp()
            a=(pj-g).lower()
            b=(pj+g).upper()
        def A(z):return (1-(-2*z).exp())**(4*h)
        if i: u+=b*(-x).exp()/A(t)/D
        else:u=(v*8*h**3/3*v**3)/A(v)/(4-4*h)
        aa=A(v)
        if i:
            inv=y.exp()*aa
            C=x+t*a/(inv*u)
        else:C=R(0)
        if v<=R('.5'):C=max(C.lower(),((1-R('1.25')*y**2)*(4-4*h-2*y)).lower())
        assert C>R('2.1')
        # b=S/t and delta endpoint
        def S(z):return 1/(1+(z/R('1.5'))**2).sqrt()
        q=(t/t.sinh())**2 if i else R(1)
        dt=2*h*(S(t)+q/S(v))/(C-2+S(v)**2)
        assert 0<dt<R('.23')
        val=(1-dt)/(1+dt)
        # use the lower endpoint primitive, and the upper at v
        pp=d
        c+=b/D;d+=a/D
        if i<10*D:
            # K and AintP/a comparison
            lo=pp*t/v.sinh()**2/D
            hi=(c*v/t.sinh()**2/D if i else (8*h**3/3)*v**4)
        else:lo=hi=R(0)
        out.append([val,lo,hi,C,dt])
        pj=pk
    # C >= 2ht >= 4 beyond 2n
    v=R(2*n)
    dt=h*(S(v)+(v/v.sinh())**2/S(v))
    out.append([(1-dt)/(1+dt),R(0),R(0),R(4),dt])
    return out
def test(n,E):
    w=env(n,E)
    G=grid(n)
    v=R(2);u=R(0);r=R(0)
    for i in reversed(range(len(G))):
        c,lo,hi,_,_=G[i]
        v=min(v,(w[min(i,len(w)-1)]*c).lower())
        u+=(1-v)*hi
        r+=lo
    return w[0],1-u/r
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
if __name__=='__main__':
    for n,q in [(14,'.18'),(13,'.19'),(12,'.24'),(11,'.29'),(10,'.35'),(9,'.4')]:
        E=R(q)
        w,t=test(n,E)
        count=grid(n)
        print(n,*[z.str(8) for z in [w,t,*upper(n,E),min(x[3].lower() for x in count),max(x[4].upper() for x in count)]],flush=True)

