"""An integrated dual norm for the angular residual on a half-cylinder."""
from seventh_regular import *
if not __debug__:raise RuntimeError('assertions required')
def combined(n=7,N=128,T=16):
    a=row(n)
    assert n==7
    h=R(1)/n
    rt=R(2).sqrt()
    l0=1/hc.U.Q
    l1=1/hc.V.Q
    rf=R('.90')
    rg=R('2.25')
    def trial(z,i):
        k=spin({k:p for k,p in z.f.items() if k!=i},-i)
        if integral({0:z.f[i]})<0:k=scale(k,-1)
        m=max(k)//n
        r=[]
        for l in range(1,m+1):
            b=n*l-i
            p=k[n*l]+k[-n*l]
            assert all(v.is_zero() for j,v in enumerate(p.coeffs()) if j<b or (j-b)%2)
            pol=Poly(p.coeffs()[b::2])*(n**4*z.Q.mid()/rt)
            assert pol(R(1)).contains(0)
            der=-(pol*b+pol.derivative().left_shift(1)*2)*h
            r.append((b,pol,der))
        return r
    fs=trial(hc.U,0)
    gs=trial(hc.V,1)
    m=len(gs)
    @lru_cache(None)
    def pol(i):
        p=Poly([R(i)/32,1])
        return [[(l,y(p),w(p)) for l,y,w in mat] for mat in [fs,gs]]
    def get(r):
        u=r*r
        k=round(float(u)*32)
        x=u-R(k)/32
        return [[(r**l*p(x),r**l*w(x)) for l,p,w in mat] for mat in pol(k)]
    def norm0(z):
        return sum(abs(y).upper()**2 for y in z).sqrt()
    def val(t,v):
        u=t.union(v)
        r=(-h*u).exp()
        y=r*r
        F,Fp,_=ab.vals(0,y)
        A,Ap,_=ab.vals(1,y)
        U=(1-y)/rt*F/ab.u
        G=r*ab.d*A/F
        d=-(G+2*y*(r*ab.d*Ap-G*Fp)/F)/h
        f,g=get(r)
        if t==0:
            f1=norm0(b for _,b in f)
            g1=norm0(b for _,b in g)
            gt=norm0(l*b for l,(_,b) in enumerate(g,1))
            return v*(15*g1+6*f1)+R('2.66')*v*(g1+gt*v)+4*h*(15*g1+6*f1+rt*(rg+rf)+R('2.64')*rt*v*v/h)
        X=[(y*l1-1)*G*b-y*l0*c-d*w for (c,_),(b,w) in zip(f,g)]
        Y=[d*l*b for l,(b,_) in enumerate(g,1)]
        W=[l1*G*b-l0*c for (c,_),(b,w) in zip(f,g)]
        k=-4*h*(1-(-t).exp()).log()
        return norm0(X+Y)+(y*((k.exp()-1)*(norm0(W)+(rg+rf)*U/h)+(k.exp()-1-k)*(1-G*G)*U/h**4)).upper()
    def tail(v):
        r=(-h*T).exp()
        f=lambda k,p:r**k*sum(abs(c).upper()*r**(2*i) for i,c in enumerate(p.coeffs()))
        return norm0(f(k,p) for k,p,d in v),norm0(f(k,d) for k,p,d in v),norm0(l*f(k,p) for l,(k,p,d) in enumerate(v,1))
    f,_,_=tail(fs)
    g,gt,gb=tail(gs)
    k=4*h/(1-(-R(T)).exp())*(-R(T)).exp()
    tail=(1+k)*(15*g+6*f)+2/h*(gt+gb)+k*rt*(rg+rf+n**3)*T
    b=1-h
    assert 1-1/R(T)>b
    S=tail/b
    cost=S*S/(2*b)
    for i in range(N*T-1,-1,-1):
        c=val(R(i)/N,R(i+1)/N)
        assert c>0 and c.is_finite(),(i,c)
        S+=c.upper()/N
        cost+=S*S/N
    e0=a[2]
    e1=a[11]/(1-h)
    err=2*((15*e1+6*e0)*(n/(2*R(1).exp())+4*h)+R('.75')*e1*n**2)
    assert cost.sqrt()+err<R('15.52')
    print('dual',*[x.str(9) for x in [f,g,gt,gb,tail,cost.sqrt(),err,cost.sqrt()+err]])
if __name__=='__main__':combined()


