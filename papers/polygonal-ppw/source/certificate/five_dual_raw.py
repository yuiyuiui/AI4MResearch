"""An integrated dual norm for the angular residual on a half-cylinder."""
from five18_regular import *
if not __debug__:raise RuntimeError('assertions required')
def combined(n=5,N=128,T=16):
    a=row(n)
    assert n==5
    h=R(1)/n
    rt=R(2).sqrt()
    l0=1/hc.U.Q
    l1=1/hc.V.Q
    rf=R('1.65')
    rg=R('0')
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
    def moments(a):
        return sum(abs(x).upper()**2 for x in a),sum(x*y for x,y in zip(a,a[1:]))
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
        Y=[-d*l*b for l,(b,_) in enumerate(g,1)]
        W=[l1*G*b-l0*c for (c,_),(b,w) in zip(f,g)]
        k=-4*h*(1-(-t).exp()).log()
        def magnitude(X,Y):
            xx,wx=moments(X)
            yy,wy=moments(Y)
            z=sum(x*y for x,y in zip(X,Y[1:]))-sum(x*y for x,y in zip(X[1:],Y))
            q0=(u/2).tanh()
            w1=(xx-wx)/q0+(yy+wy)*q0+z
            w2=(xx+wx)*q0+(yy-wy)/q0-z
            return (nu*max(w1.upper(),w2.upper())/4).sqrt()
        b=R('.69')
        nu=min(u.tanh().upper(),b)
        q0=(u/2).tanh()
        top=magnitude(X,Y)
        wcor=min(R(1),(nu/(2*q0)).sqrt().upper())
        p=top+wcor*(y*((k.exp()-1)*(norm0(W)+(rg+rf)*U/h)+(k.exp()-1)*(1-G*G)*U/h**4)).upper()
        if t<R('.125'):return p
        j=16
        terms=[2*h*(-l*u).exp()/l for l in range(1,j+1)]
        w=Poly(terms[::-1]+[R(0)]+terms)
        tail=4*h*(-t*(j+1)).exp()/((j+1)*(1-(-t).exp()))
        ww=w.left_shift(3*j)
        sub=w**2
        rem=sub.left_shift(2*j)*(R(1)/2)+(sub*w).left_shift(j)*(R(1)/6)+sub**2*(R(1)/24)
        ww+=rem
        delt=(k.exp()-1-k-k*k/2-k**3/6-k**4/24)+(k.exp()-1)*tail
        ca=R('-.5').union(R('1.65'))
        a=[x/rt for x in W]
        ca=ca*U/h
        z=Poly(a[::-1]+[ca]+a)
        new=ww*z-ww.left_shift(len(W))*((1-G*G)*U/h**4)
        adj=[(y*rt*new[i+4*j+len(W)])+(X[i-1] if i<=len(X) else R(0)) for i in range(1,len(W)+4*j+1)]
        tail0=wcor*(y*((delt+tail)*(norm0(W)+abs(ca).upper())+(delt+tail)*(1-G*G)*U/h**4)).upper()
        return min(p.upper(),(magnitude(adj,Y)+tail0).upper())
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
    assert cost.sqrt()<R('5.276') and err<R('.919')
    assert cost.sqrt()+err<R('6.20')
    print('dual',*[x.str(9) for x in [f,g,gt,gb,tail,cost.sqrt(),err,cost.sqrt()+err]])
if __name__=='__main__':combined()




