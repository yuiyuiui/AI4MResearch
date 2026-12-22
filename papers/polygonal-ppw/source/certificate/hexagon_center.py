"""Angular remainder estimate with the circular second moment."""
from adjoint_mass import *
import ab_weights as ab
ctx.prec=164
def calc(n=6):
    h=R(1)/n
    T=12
    D=256
    a=R(1)/D
    val=2*2**(8*h)*a**(3-8*h)/(3-8*h)
    def U2(t):
        y=(-2*h*t).exp()
        return ((1-y)*ab.vals(0,y)[0]/ab.u/h)**2/2
    import functools
    def coefs(p):
        a=[R(1)]
        for i in range(4200):a.append(a[-1]*(i+p)/(i+1))
        return a
    c0=coefs(2*h);c1=coefs(4*h)
    from flint import arb_poly as Poly
    @functools.lru_cache(None)
    def pol(k):
        return Poly([x*x for x in c1[:k]]),[Poly([c0[j]*c0[j+l] for j in range(k)]) for l in range(17)]
    for j in range(1,T*D):
        t=R(j)/D
        v=R(j+1)/D
        z=(-t).exp()
        m=-(1-z).log()
        X=4*h*m
        c=(X.exp()-1-X)/(2*m)
        k=2
        while k*t<8:k*=2
        assert k<=4096
        ww,w=pol(k)
        z1=z*z
        top=ww(z1)+z1**k/(1-z1)-w[0](z1)**2
        for l in range(1,len(w)):
            b=2*h/l
            top-=2*z1**l*(2*b*w[l](z1)-b*b)
        assert top>0
        val+=U2(v)*(-2*h*t).exp()*min((c**2*2*z1.polylog(2)).upper(),top.upper())/D
    assert 2*8*h*h*(1-(-R(T)).exp())**(-2-4*h)<1
    val+=2*T*T*(-4*R(T)).exp()/(4-2/R(T))


    assert val.sqrt()/(8*h**2)<R('.204')
    print(n,val.sqrt(),val.sqrt()/(8*h**2))
if __name__=='__main__':calc()



