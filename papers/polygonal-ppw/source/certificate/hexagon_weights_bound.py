"""The negative angular square and nonlinear volume, with paired low orders."""
from hexagon_regular import *
from hexagon_ade4 import D
from balance_phase import moment
caps=[
    (40,575,133,380,82),
    (80,604,140,415,90),
    (140,638,147,458,99),
    (210,669,154,503,109),
    (320,711,164,567,123),
    (420,744,172,623,135),
    (515,773,178,675,146),
]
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


def high(n):
    h=R(1)/n
    L,M=12,40
    c=reg.binomial(n,M+L)
    coef=(1+R('2.1')*h**3)/h
    data=[]
    for j in range(2):
        arr=[]
        lam=R(15 if j else 6)
        for l in range(1,L+1):
            values=[]
            for s in [-1,1]:
                m=((l+s*j*h)**2-lam*h*h).sqrt()
                assert m+2*h>=l or n==6 and j==1 and l==1 and s==-1
                u=m+l+2*h
                x=sum(c[d]*c[d+l]/(u+2*d)**2 for d in range(M+1))
                y=sum(c[d]*c[d+l]/(2*(u+2*d)) for d in range(M+1))
                tail=h*h*(4*h).exp()
                x+=tail*R(M)**(4*h-3)/(3-4*h)
                y+=tail*R(M)**(4*h-2)/(2-4*h)
                values.append((coef*x,coef*y,m-h))
            arr.append(values)
        data.append(arr)
    def hi(t,a,b,m):
        y=1/m-a/b
        if y.upper()<=t.lower():return ((a+b*t)*(-m*t).exp()).upper()
        return ((a+b*y)*(-m*y).exp()).upper()
    m=((1-h)**2-15*h*h).sqrt()
    sigma=h+R('.35')
    assert m>sigma
    f0=60*h**3/(m+sigma)
    assert 15*((n-1)**(-R(2))+4*h*h/(n-1))<1
    tail=coef*h*4*(2*h).exp()*((m-h-1).exp()/(m-h)/4*R(L)**(-2+2*h)/(2-2*h)+h/2*R(L)**(-1+2*h)/(1-2*h))
    def bounds(t):
        ar=[]
        for xs in data:
            z=[sum(hi(t,*v) for v in pair) for pair in xs]
            ar.append([z[0],z[1],sum(z)+tail*min(R(1),(2*(-(L+1)*(m-h)*t/2).exp()).upper())])
        return [max(v).upper() for v in zip(*ar)]
    u,v,w=bounds(R(0))
    feedback=w*f0/(1-f0)
    print(n,'high',*[z.str(8) for z in [u,v,w,feedback,feedback+w,tail]],flush=True)
    return bounds,feedback,feedback+w


if not __debug__:raise RuntimeError('assertions required')
ctx.threads=1
def calculate(n=6):
    assert n==6
    bt.regular(6)
    E,A,B,v0,beta,rf,rg=map(R,['.285','.06','.036','2.15','1.06','.755','1.993'])
    h=R(1)/n
    bounds,F,H=high(n)

    T=12
    rt=R(2).sqrt()
    m=18
    mf=R(6)
    mg=R(15)
    q=hc.V.Q/hc.U.Q
    assert q<R('.395')
    def trial(z,i):
        s=spin(z.f,-i)
        if integral({0:s[0]})<0:s=scale(s,-1)
        assert max(s)==n*m and min(s)==-n*m
        out=[]
        for j in range(1,m+1):
            u=s[j*n]+s[-j*n]
            d=n*j-i
            assert all(v.is_zero() for k,v in enumerate(u.coeffs()) if k<d or (k-d)%2)
            out.append((d,Poly(u.coeffs()[d::2])))
        return out,z.eps*(sum(1/(2*R(abs(n*j+i))) for j in range(-m,m+1) if j)).sqrt()

    from hexagon_radial import probe
    pr0,pe0=probe(n,hc.U,0)
    pr1,pe1=probe(n,hc.V,1)
    pe0+=2*n**3*(1/hc.U.Q).rad()
    pe1+=2*n**3*(1/hc.V.Q).rad()
    @lru_cache(None)
    def radialshift(k):return [g(Poly([R(k)/32,1])) for g in (pr0,pr1)]
    g0,e0=trial(hc.U,0)
    g1,e1=trial(hc.V,1)
    @lru_cache(None)
    def shift(k):
        p=Poly([R(k)/32,1])
        return [[(d,f(p)) for d,f in t] for t in (g0,g1)]
    def get(t,v):
        u=t.union(v)
        r=(-h*u).exp()
        y=r*r
        k=round(float(y)*32)
        f=ab.vals(0,y)[0]
        U=(1-y)*f/ab.u/rt
        G=r*ab.d*ab.vals(1,y)[0]/f
        x=y-R(k)/32
        a,b=radialshift(k)
        adj=R(2).sqrt()*ab.u/f
        pa=a(x)*adj+R(0,pe0.upper())
        pb=b(x)*adj*r+R(0,pe1.upper())
        return U,G,pa,pb,*[[r**d*p(x)*n**3/U for d,p in z] for z in shift(k)]
    m0=((1-h)**2-15*h*h).sqrt()
    coef=(1+R('2.1')*h**3)/h
    base=coef*h*4*(2*h).exp()*((m0-h-1).exp()/(m0-h)/4*R(m)**(-2+2*h)/(2-2*h)+h/2*R(m)**(-1+2*h)/(1-2*h))
    c=60*h**3/(((m+1-h)**2-15*h*h).sqrt()+h+R('.35'))*H
    H0=mf*H
    H1=mg*H

    def half(z,x):
        return (1+z*z-2*z*x)**(-2*h)
    def weights(i):
        t=R(i)/D
        up=R(i+1)/D
        if i==0 or i==T*D-1:
            a,b,ct=bounds(R(0) if not i else R(i//4)/32)
            f=F*(-R('.35')*t).exp()
            d0=30*(1+rg*h**3)*(a+f)+q*(12*(1+rf*h**3)*f+h**3*(6*(ct+f))**2)
            d1=30*(1+rg*h**3)*(b+f)+q*(12*(1+rf*h**3)*(ct+f)+h**3*(6*(ct+f))**2)
            w=R('1.265')+21*f+max((15*ct+6*b).upper(),(6*ct+15*b).upper(),(15*a).upper())
            z=v0 if i==0 else v[i]
            md=max((d0*(2+z)/3).upper(),(d1*z).upper())
            ext=R('2.64')*up**2*z/h if not i else (z-1)/h**3
            return [R(1),z if not i else z-1,md,(w*z+ext)**2]
        U,G,ar,br,z0,z1=get(t,up)
        ext=base*min(R(1),(2*(-(m+1)*(m0-h)*t/2).exp()).upper())+c*(-R('.35')*t).exp()
        err0=(e0*n**3/U).upper()+mf*ext
        err1=(e1*n**3/U).upper()+mg*ext
        z=min(v[i].upper(),(v0*t**(-beta)).upper()) if i<=D else v[i]
        l=vl[i]
        z0c,z1c=z0,z1
        cr=G*br-ar
        z0=(-t).exp()
        # max over the beta ranges
        theta=(-up).exp().union(z0)
        maxs=R(0);maxd=R(0)
        z1=(-up).exp()
        for (a0,a1,cos) in table:
            top=((1-z0)**2+2*z1*(1-a1))**(-2*h)
            low=((1-z1)**2+2*z0*(1-a0))**(-2*h)
            D0=1-G*G
            R0=sum(x*y for x,y in zip(z0c,cos))+R(0,err0.upper())
            R1=sum(x*y for x,y in zip(z1c,cos))+R(0,err1.upper())
            neg=2*(q*(1+ar*h**3)*R0-(G+br*h**3)*R1)+h**3*(q*R0**2-R1**2)
            B0=G*R1-R0+cr
            def lm(u,v,upper):
                lr=(u/v).log()
                if abs(lr)<R('.001'):return (u+v)/2 if upper else (u*v).sqrt()
                return (u-v)/lr
            wl=lm(low,l,False).lower()
            wu=lm(top,z,True).upper()
            for ww in [wl,wu]:
                vol=ww*B0-D0*(ww-1)*n**3
                maxs=max(maxs,abs(vol).upper())
            d=(z/top).log()
            T0=(2*top*(d.exp()-1-d)/(d*d)).upper() if abs(d)>R('.001') else ((2*top+z)/3).upper()
            maxd=max(maxd,(neg*T0).upper())
        l1=(1+z0)**(-4*h)
        pos=(1-z0)**(-4*h)
        e=max((lm(pos,z,True)-1).upper(),(1-(l*l1).sqrt()).upper())
        return [R(1),e,maxd,maxs**2]
    table=[]
    cells=64
    for k in range(cells):
        a=R.pi()*k/cells
        b=R.pi()*(k+1)/cells
        cos=[(a.union(b)*l).cos() for l in range(1,m+1)]
        table.append((b.cos().lower(),a.cos().upper(),cos))

    for budget,xc,yc,vc,uc in caps:
        E=R(budget)/1000
        v,beta=env(n,E,True)
        vl=env(n,E)
        v0=v[D].upper()
        beta=max(R('1.04'),beta.upper())
        arr=[weights(i) for i in range(T*D)]
        for i in range(len(arr)-2,0,-1):
            arr[i]=[max(x.upper(),y.upper()) for x,y in zip(arr[i],arr[i+1])]
        print('budget',budget,v0.str(7),beta.str(7),flush=True)
        assert H<R('2.626') and beta<R("1.041")
        X,Y=schur(arr,beta,n=n)
        factor=(R('.028')/R('.034')).sqrt()
        assert R('.044')/R('.054')<factor**2
        assert Y[0]*factor<R('.233')
        assert X[1]<R(xc)/1000 and Y[1]*factor<R(yc)/1000
        assert X[3]<vc and Y[3]*factor<uc
def schur(arr,beta,n):
    h=R(1)/n
    T=12
    A,B=R('.054'),R('.034')
    assert len(arr)==D*T
    a=R(1)/D
    w0=R('1.000001')*arr[0][3]
    wt=arr[-1][3]
    tail=wt*(-2*h*T).exp()*(1+2*h*T)/(4*h*h)
    last=R(0)
    for i in range(T*D-1,0,-1):
        t=R(i)/D
        w=arr[i][3]
        arr[i][3]=tail+(-2*h*t).exp()*w*(t+a/2)*a
        tail=arr[i][3]
    delta=2*beta-2
    arr[0][3]=max((w0/(delta*(1-delta))).upper(),(tail*a**delta+w0/(1-delta)).upper())
    pre=w0*a**(3-2*beta)/(3-2*beta)
    for i in range(1,T*D):
        t=R(i)/D
        v=arr[i][3]
        u=arr[i+1][3] if i+1<T*D else wt*(-2*h*T).exp()*(1+2*h*T)/(4*h*h)
        arr[i][3]+=pre/t
        pre+=(v-u)*(t*t+t*a+a*a/3)/(t+a/2)
        assert arr[i][3]<arr[i-1][3] or i==1
    def ecc(t):
        if t==0:return R(2).zeta()
        z=(-2*t).exp()
        return z.polylog(2)-t*(1-z).log()
    def U2(t):
        y=(-2*h*t).exp()
        return ((1-y)*ab.vals(0,y)[0]/ab.u/h)**2/2
    S=[R(0)]*4
    X=[R(0)]*4
    Y=[R(0)]*4
    denom=R(0)
    a=R(1)/D
    for j,b in enumerate([R(0),beta,beta,delta]):
        w=R('1.000001')*arr[0][j]
        assert w*a**(-b)>=arr[1][j] or not j
        phi=2*w/(3-b)
        S[j]=phi*a**(3-b)
        X[j]=S[j]*ecc(R(0))
        Y[j]=4*A*(4*h*a).exp()*phi**2*a**(5-2*b)/(5-2*b)
    for i in range(1,len(arr)):
        t=R(i)/D
        v1=R(i+1)/D
        lo=U2(t)*(-2*h*v1).exp()
        up=U2(v1)*(-2*h*t).exp()
        denom+=lo*ecc(v1)/D
        x=up/D
        z=ecc(t)
        b=16*min((A*v1.tanh()).upper(),B.upper())/((2*t).exp()-1)/(lo*D)
        for j,w in enumerate(arr[i]):
            S[j]+=x*w
            X[j]+=x*w*z
            Y[j]+=S[j]**2*b
    for j,w in enumerate(arr[-1]):
        Y[j]+=8*B*R('1.01')*(S[j]/T**3+2*w/3)**2*T**4*(-(2-4*h)*T).exp()/(2-4*h-R(4)/T)
    X=[R(1)]+[u/denom for u in X[1:]]
    Y=[u.sqrt() for u in Y]
    gamma=Y[0]+(1+Y[0]**2).sqrt()
    print(n,'localized',*[z.str(7) for z in [denom,gamma,*X,*Y]],flush=True)
    print('at j=1',*[z.str(7) for z in [x+2*y*gamma for x,y in zip(X,Y)]],flush=True)

    return X,Y
if __name__=='__main__':calculate()


