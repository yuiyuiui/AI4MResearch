"""The negative angular square and nonlinear volume, with paired low orders."""
from ninth_regular import *
from adjoint_mass import env,D
from localized import high
if not __debug__:raise RuntimeError('assertions required')
ctx.threads=1
def calculate(n=9):
    assert n==9
    bt.regular(9)
    E,A,B,v0,beta,rf,rg=map(R,['.1402','.054','.047','1.551','.639','.689','1.699'])
    h=R(1)/n
    bounds,F,H=high(n)
    v,_=env(n,E,True)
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
    assert E >= R('.14019')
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
    c=60*h**3/(((m+1-h)**2-15*h*h).sqrt()+h)*H
    H0=mf*H
    H1=mg*H
    def point(t,up):
        U,G,z0,z1=get(t,up)
        ext=base*min(R(1),(2*(-(m+1)*(m0-h)*t/2).exp()).upper())+c
        err0=(e0*n**3/U).upper()+mf*ext
        err1=(e1*n**3/U).upper()+mg*ext
        w=rf+rg+sum(abs(G*zz-yy).upper() for yy,zz in zip(z0,z1))+err1+err0
        a=[G*zz-q*yy for yy,zz in zip(z0,z1)]
        loss=err1+q*err0+(rg*H1+q*rf*H0)*h**3+q*H0**2*h**3/2
        f=loss+sum(abs(z).upper() for z in a[1:])
        d0=2*(f+max(a[0].upper(),R(0)))
        d1=2*(f+max(-a[0].lower(),R(0)))
        return d0,d1,w
    @lru_cache(None)
    def data(i):
        a,b,c=bounds(R(i)/32)
        d0=30*(1+rg*h**3)*(a+F)+q*(12*(1+rf*h**3)*F+h**3*(6*H)**2)
        d1=30*(1+rg*h**3)*(b+F)+q*(12*(1+rf*h**3)*H+h**3*(6*H)**2)
        w=rf+rg+21*F+max((15*c+6*b).upper(),(6*c+15*b).upper(),(15*a).upper())
        return d0,d1,w
    def weights(i):
        d0,d1,w=data(i//(D//32))
        t=R(i)/D
        u=R(i+1)/D
        if 0<i<T*D-1:
            x,y,z=point(t,u)
            d0,d1,w=[min(b.upper(),c.upper()) for b,c in zip([d0,d1,w],[x,y,z])]
        z=v0 if i==0 else min(v[i].upper(),(v0*t**(-beta)).upper()) if i<=D else v[i]
        z0=(1+(-2*u).exp())**(-2*h) if 0<i<T*D-1 else R(1)
        m=max((d0*(2*z0+z)/3).upper(),(d1*z).upper())
        return [R(1),z-1 if i else z,m,(w*z)**2]
    arr=[weights(i) for i in range(T*D)]
    for i in range(len(arr)-2,0,-1):
        arr[i]=[max(x.upper(),y.upper()) for x,y in zip(arr[i],arr[i+1])]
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
        b=16*min((A*v1).upper(),B.upper())/((2*t).exp()-1)/(lo*D)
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
    from ninth_data import values
    vals=values(n)
    for k,vv in zip('H x1 x2 x3 y0 y1 y2 y3'.split(),[H,*X[1:],*Y]):
        assert vv<vals[k],(n,k,vv,vals[k])
    return X,Y
if __name__=='__main__':
    calculate(9)

