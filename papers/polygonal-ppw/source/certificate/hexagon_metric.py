"""An integrated dual norm for the angular residual on a half-cylinder."""
from hexagon_regular import *
if not __debug__:raise RuntimeError('assertions required')
def combined(n=6,N=128,T=16):
    a=row(n)
    assert n==6
    h=R(1)/n
    rt=R(2).sqrt()
    l0=1/hc.U.Q
    l1=1/hc.V.Q
    rf=R('1.265')
    rg=R('0')
    def trial(z,i):
        k=spin({k:p for k,p in z.f.items() if k!=i},-i)
        m=max(k)//n
        ar=[]
        for l in range(-m,m+1):
            p=k[n*l] if l else Poly([])
            b=abs(n*l+i)
            assert all(v.is_zero() for j,v in enumerate(p.coeffs()) if j<b or (j-b)%2)
            pol=Poly(p.coeffs()[b::2])*(n**4*z.Q.mid()*l)
            assert pol(R(1)).contains(0)
            ar.append((b,pol))
        return ar
    gs=trial(hc.V,1)
    @lru_cache(None)
    def pol(i):
        p=Poly([R(i)/32,1])
        return [(l,y(p)) for l,y in gs]
    def get(r):
        u=r*r
        k=round(float(u)*32)
        x=u-R(k)/32
        return [r**l*p(x) for l,p in pol(k)]
    A=R('.044');B=R('.028')
    def w(t,v):
        u=t.union(v)
        nu=min((A*v.tanh()).upper(),B.upper())
        r=(-h*u).exp()
        g=get(r)
        c=1/u.cosh()
        y=sum(b*b for b in g)-c*sum(x*z for x,z in zip(g,g[1:]))
        return 4*min(A.upper(),(nu/t.tanh()).upper() if t>0 else A.upper())*y.upper()
    r=(-h*T).exp()
    tail=sum((r**l*sum((abs(c).upper()*r**(2*j) for j,c in enumerate(p.coeffs())),R(0)))**2 for l,p in gs)
    d=8*A*tail/(2*(1-h))
    for i in range(T*N):
        d+=w(R(i)/N,R(i+1)/N)/N
    e1=a[11]/(1-h)
    c=R('.07')*(l1*h)**2*(d.sqrt()+(8*A).sqrt()*e1)**2
    assert c<R('.0390')
    print('terms',tail,d,e1,c)
if __name__=='__main__':combined()

