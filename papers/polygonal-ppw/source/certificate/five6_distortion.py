"""Distortion costs for the regular comparison. Endpoint ranges only."""
from five6_data import weights,grid,R,ctx,h,ab
import sys
if not __debug__:raise RuntimeError("enable assertions")
ctx.prec=164
def check(N=256):
    T=grid(N)
    mats=weights(T,R('.338'))
    def mu(t):
        y=(-2*h*t).exp()
        return ((1-y)*ab.vals(0,y)[0]/ab.u/h)**2/2
    def ecc(t):
        z=(-2*t).exp()
        return z.polylog(2)-t*(1-z).log()
    a=T[0]
    wt=[R(1),R('2.227')]
    ex=[R(0),R('1.110')]
    phi=[2*w/(3-b) for w,b in zip(wt,ex)]
    A=[p*a**(3-b) for p,b in zip(phi,ex)]
    Nc=A[1]*R(2).zeta()
    Y=[16*p*p*R('.052')*(4*h*a).exp()/4*a**(5-2*b)/(5-2*b) for p,b in zip(phi,ex)]
    Den=R(0)
    for (t,v,row) in zip(T,T[1:],mats):
        w=[R(1),row[2]-1]
        assert w[1]>0
        dt=v-t
        L=mu(t)*(-2*h*v).exp()
        H=mu(v)*(-2*h*t).exp()
        Nc+=dt*H*ecc(t)*w[1]
        Den+=dt*L*ecc(v)
        nu=min((R('.052')*v.tanh()).upper(),R('.033').upper())
        for j in [0,1]:
            A[j]+=dt*H*w[j]
            Y[j]+=16*A[j]**2*nu*dt/(L*((2*t).exp()-1))
    assert T[-1]==28
    assert mu(T[-1])>5
    for j in [0,1]:
        Y[j]+=16*(A[j]+22*w[j])**2*R('.033')/5*(-R('1.6')*28).exp()/R('1.6')/(1-(-2*R(28)).exp())
    x=Nc/Den
    y0,y1=[t.sqrt() for t in Y]
    g=y0+(1+y0*y0).sqrt()
    k=(g*g+x+2*y1*g).sqrt()
    print("X1 Y0 Y1 gamma K",*[r.str(9) for r in [x,y0,y1,g,k]])
    assert g<R('1.27') and k<R('1.81')
    assert x<R('1.03482') and y0<R('.24024') and y1<R('.24507')
if __name__=='__main__':check()

