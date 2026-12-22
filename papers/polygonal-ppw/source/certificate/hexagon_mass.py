"""Hermite density envelopes and variable Hardy bound for the signed radial difference."""
from balance_phase import R,ctx,moment,dk,rho
from projection_check import partial
from functools import lru_cache

if not __debug__:raise RuntimeError('assertions required')
ctx.prec=164
ctx.threads=1
D=1024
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
        g=1/(n**5*(moment(0,n,k)))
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

def lead(n=6):
    assert n==6
    h=R(1)/n
    T=2*n
    knots=[0,1,2,3,4,5,6,8,10,12,14,16,20,24,28,32,40,48]
    values=[190,192,195,216,255,296,328,368,386,395,403,414,453,517,611,745,1213,2602]
    def section(i):
        k=max(k for k,z in enumerate(knots) if 4*i>=z*D)
        m=4*R(values[k+1]-values[k])/(knots[k+1]-knots[k])/1000
        t=R(i)/D
        return R(values[k])/1000+m*(t-R(knots[k])/4),m
    # Piecewise linear radial multiplier stationary beyond T
    tail=R(values[-1])/1000
    assert 2*h*(tail+(T/R(T).sinh())**2/tail)/3<1
    W=env(n,R('.505'))
    W0=env(n,R(0))
    K=R(0)
    zetas=[R('.05')]
    while zetas[-1]<R('.92'):zetas.append(zetas[-1]*R('1.085'))
    zetas.append(R(1))
    assert all((r-l)**2/(4*l*r)<R('.002') for l,r in zip(zetas,zetas[1:]))
    assert (R('.45')*R.pi()/n).sin()**2>zetas[0]
    count=4+len(zetas)
    U=[R(0)]*count
    V=[R(0)]*count
    Z=[R(0)]*count
    cap=R(0)
    for i,(C,Y,P) in enumerate(weights(n)):
        t=R(i)/D
        v=R(i+1)/D
        S,m=section(i)
        u=t.union(v)
        q=(t/t.sinh())**2 if i else R(1)
        b=S.union(S+m/D)
        delta=2*h*(b*b+q)/((C-1)*b+u*m)
        assert 0<delta<1,(i,delta)
        cap=max(cap,delta.upper())

        g=((1-delta)/(1+delta)*W0[i]*Y*4*(1-rho)*n**3).lower()
        deltaW=(W0[i]/W[i]).log()
        K+=P*4*n**3/D
        if not i:continue
        def sources(x,y):
            b=1/y.sinh()**2
            d=n*(2*h*x).sinh()*b/4
            o=(h*x).sinh()**2
            return [((2*h*(n-k)*x).sinh()-(n-k)*(2*h*x).sinh())*b/2 for k in range(2,5)]+[d]+[d*o/(o+z) for z in zetas]
        lo=sources(t,v)
        up=sources(v,t)
        for k in range(count):
            a=g*lo[k]/D
            U[k]+=a
            V[k]+=K*up[k]/D
            Z[k]+=a*deltaW
    # first-cell and infinite-tail denominator
    T=R(T)
    for k in range(count):
        if k<3:
            N=48
            j=k+2
            def p(m):return dk(m)[0]/m**2
            V[k]=4*n**5*sum((l+1)*(p(n*l+j)-(n-j)*(p(n*l+n-1)-p(n*l+n+1))-p(n*l+2*n-j)) for l in range(N))+2*(1+R(1)/N)/(3*(N-1)**3)
        else:
            V[k]+=R(8)/3*(1+(h/D)**2)/8/D**4
            V[k]+=16*n**3*R('.174')*T*n/2*(-2*(1-h)*T).exp()/(1-(-2*T).exp())**2/(2*(1-h)-1/T)
    print('cells',D,cap,flush=True)
    for s in [R(0),R(1)]:
        v=[((a-s*c)/b).lower() for a,b,c in zip(U,V,Z)]
        for x,a,b in zip(v[:4]+[min(v[4:])/R('1.002')],['.2723','.3173','.3173','.3475','.3458'],['.0126','.0189','.0189','.0327','.0256']):
            assert x>R(a)-s*R(b)
        print('enclosure',s,*[p.str(9) for p in v[:4]+[min(v[4:])/R('1.002')]])
if __name__=='__main__':lead()
