"""Angular remainder estimate with the circular second moment."""
from adjoint_mass import *
import ab_weights as ab
ctx.prec=164
def calc(n=7):
    h=R(1)/n
    T=12
    D=256
    a=R(1)/D
    val=2*2**(8*h)*a**(3-8*h)/(3-8*h)
    def U2(t):
        y=(-2*h*t).exp()
        return ((1-y)*ab.vals(0,y)[0]/ab.u/h)**2/2
    for j in range(1,T*D):
        t=R(j)/D
        v=R(j+1)/D
        z=(-t).exp()
        m=-(1-z).log()
        X=4*h*m
        c=(X.exp()-1-X)/(2*m)
        val+=U2(v)*(-2*h*t).exp()*c**2*2*(z*z).polylog(2)/D
    assert 2*8*h*h*(1-(-R(T)).exp())**(-2-4*h)<1
    val+=2*T*T*(-4*R(T)).exp()/(4-2/R(T))

    assert val.sqrt()/(8*h**2)<R(".346")
    print(n,val.sqrt(),val.sqrt()/(8*h**2))
if __name__=='__main__':calc()


