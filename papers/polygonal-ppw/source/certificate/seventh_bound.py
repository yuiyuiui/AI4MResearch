"""The negative angular square and nonlinear volume, with paired low orders."""
from seventh_regular import *
from adjoint_mass import env,D
def high(n):
    h=R(1)/n
    L,M=12,40
    c=reg.binomial(n,M+L)
    coef=(1+R('1.9')*h**3)/h
    data=[]
    for j in range(2):
        arr=[]
        lam=R(15 if j else 6)
        for l in range(1,L+1):
            values=[]
            for s in [-1,1]:
                m=((l+s*j*h)**2-lam*h*h).sqrt()
                assert m+2*h>=l or n==7 and j==1 and l==1 and s==-1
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
    sigma=h+R('.5')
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
def calculate(n=7):
    assert n==7
    bt.regular(7)
    E,A,B,v0,beta,rf,rg=map(R,['.2305','.0625','.045','1.895','.874','.669','1.745'])
    h=R(1)/n
    bounds,F,H=high(n)
    v,_=env(n,E,True)
    vl=env(n,E)
    T=12
    rt=R(2).sqrt()
    m=18
    mf=R(6)
    mg=R(15)
    q=hc.V.Q/hc.U.Q
    assert q<R('.3945')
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
    assert E>=R('.1954')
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
        return U,G,*[[r**d*p(x)*n**3/U for d,p in z] for z in shift(k)]
    m0=((1-h)**2-15*h*h).sqrt()
    coef=(1+R('1.9')*h**3)/h
    base=coef*h*4*(2*h).exp()*((m0-h-1).exp()/(m0-h)/4*R(m)**(-2+2*h)/(2-2*h)+h/2*R(m)**(-1+2*h)/(1-2*h))
    c=60*h**3/(((m+1-h)**2-15*h*h).sqrt()+h+R('.5'))*H
    H0=mf*H
    H1=mg*H

    def half(z,x):
        return (1+z*z-2*z*x)**(-2*h)
    def weights(i):
        t=R(i)/D
        up=R(i+1)/D
        if i==0 or i==T*D-1:
            a,b,ct=bounds(R(0) if not i else R(i//4)/32)
            f=F*(-t/2).exp()
            d0=30*(1+rg*h**3)*(a+f)+q*(12*(1+rf*h**3)*f+h**3*(6*(ct+f))**2)
            d1=30*(1+rg*h**3)*(b+f)+q*(12*(1+rf*h**3)*(ct+f)+h**3*(6*(ct+f))**2)
            w=R('1.095')+21*f+max((15*ct+6*b).upper(),(6*ct+15*b).upper(),(15*a).upper())
            z=v0 if i==0 else v[i]
            md=max((d0*(2+z)/3).upper(),(d1*z).upper())
            ext=R('2.64')*up**2*z/h if not i else (z-1)/h**3
            return [R(1),z if not i else z-1,md,(w*z+ext)**2]
        U,G,z0,z1=get(t,up)
        ext=base*min(R(1),(2*(-(m+1)*(m0-h)*t/2).exp()).upper())+c*(-t/2).exp()
        err0=(e0*n**3/U).upper()+mf*ext
        err1=(e1*n**3/U).upper()+mg*ext
        z=min(v[i].upper(),(v0*t**(-beta)).upper()) if i<=D else v[i]
        l=vl[i]
        z0c,z1c=z0,z1
        ar=R('-.098').union(R('.669'))
        br=R('-.232').union(R('1.745'))
        cr=R('-.138').union(R('1.095'))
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
            wl=(low*l).sqrt().lower()
            wu=((top+z)/2).upper()
            for ww in [wl,wu]:
                vol=ww*B0-D0*(ww-1)*n**3
                maxs=max(maxs,abs(vol).upper())
            d=(z/top).log()
            T0=(2*top*(d.exp()-1-d)/(d*d)).upper() if abs(d)>R('.001') else ((2*top+z)/3).upper()
            maxd=max(maxd,(neg*T0).upper())
        l1=(1+z0)**(-4*h)
        pos=(1-z0)**(-4*h)
        e=max(((z+pos)/2-1).upper(),(1-(l*l1).sqrt()).upper())
        return [R(1),e,maxd,maxs**2]
    table=[]
    cells=64
    for k in range(cells):
        a=R.pi()*k/cells
        b=R.pi()*(k+1)/cells
        cos=[(a.union(b)*l).cos() for l in range(1,m+1)]
        table.append((b.cos().lower(),a.cos().upper(),cos))
    arr=[weights(i) for i in range(T*D)]
    for i in range(len(arr)-2,0,-1):
        arr[i]=[max(x.upper(),y.upper()) for x,y in zip(arr[i],arr[i+1])]
    def rnd(x):
        assert 0<x and x.is_finite()
        val=int(float(x)*10**6)+2
        assert R(val)/10**6>x
        return str(val)
    with open('seventh_weights.txt') as ff:
        data=ff.read().splitlines()
    assert data==[' '.join(rnd(x) for x in r) for r in arr]
    assert H<R('1.825')
    for i in [0,1,4,8,16,32,64,96,128,192,256,384,512,768,1024,1534,1535]:
        print('wt',i,*[z.str(5) for z in arr[i]])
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
    for j,b in enumerate([R(0),beta,beta,2*beta]):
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
if __name__=='__main__':
    calculate(7)

