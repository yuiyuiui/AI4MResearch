"""Polynomial bounds for paired flux, carrier volume and weighted first mode."""
from balance_repair import *
from balance_phase import moment
from balance_trials import norm,row,spin,scale,add,integral,product,hc
import balance_trials as bt
def refined(n):
    assert n==6
    from contextlib import redirect_stdout
    from io import StringIO
    with redirect_stdout(StringIO()):
        hc.startcheck('hexagon.json',2400,320)
    assert hc.n==6
    print("hexagon.json",2400,ctx.prec,hc.U.eps.str(8),hc.V.eps.str(8))
    return None,None,None
bt.regular=refined
if not __debug__:raise RuntimeError('assertions required')
from disk_forms import Poly
import ab_weights as ab
from math import factorial as fac
def multiplier():
    p=Poly(ab.coef[0])
    q=Poly(ab.coef[1])*ab.d
    u=[]
    for i in range(13):
        u.append((q[i]-sum(u[j]*p[i-j] for j in range(i))).mid())
    assert sum((1+j)*abs(z) for j,z in enumerate(u))<100
    rem=p*Poly(u)-q
    a=sum(abs(x) for x in rem.coeffs())+R('1e-27')
    b=sum(abs(x) for x in rem.derivative().coeffs())+R('1e-27')
    for i in range(256):
        y=R(2*i+1,1)/512
        v,d,_=ab.vals(0,y)
        assert v>R('.4') and abs(d)<1
        assert (a+2*b)/v+2*a/(v*v)<R('.000001')
    return Poly([v for x in u for v in [0,x]])
def trialnorm(n,p,k=0):
    assert p[0].is_zero()
    return sum(c*fac(k)*R(n)**(k+1)/i**(k+1) for i,c in enumerate(p.coeffs()) if i)
from math import comb
def radial(n,z,i):
    a=[reg.A,reg.B][i]
    h=R(1)/n
    F=Poly([x for v in reg.series(i,reg.roots[i]) for x in [v,0]]).left_shift(i)*(2*a/reg.integral(i,0)).sqrt()
    prod=integral({0:z.f[i]*F})/a+R(0,'1e-32')
    T=spin(z.f,-i)
    if prod<0:prod=-prod;T=scale(T,-1)
    assert prod>R('.99') and integral({0:T[0]})>0
    lam=1/z.Q
    p=T[0]*lam-F*(1/a)
    assert all(c.is_zero() for j,c in enumerate(p.coeffs()) if (j-i)%2)
    D=(len(p)-1-i)//2
    b=[sum(p[2*k+i]/((i+2*k+2)**2-i*i) for k in range(j,D+1)) for j in range(D+1)]
    B=[sum(b[j]*comb(l,j)/comb(D,j) for j in range(l+1)) for l in range(D+1)]
    c=reg.binomial(n,100)
    w=R(0)
    for k,t in T.items():
        l=abs(k)//n
        for m in range(0 if k else 1,81):
            w+=c[m]*c[m+l]*sum(v/(1+i+n*(2*m+l)+j) for j,v in enumerate(t.coeffs()))
    assert max(x.upper() for x in B)<0 and -2*min(x.lower() for x in B)<lam*w
    tail=2*h**4*(4*h).exp()*z.sup*R(80)**(4*h-3)/(3-4*h)
    assert 2*(R(2).zeta()-R(3).zeta())<1
    err=8*h**R('2.5')*z.eps
    D0=R(1)/[30,49][i]
    delta=(2-2*prod).sqrt()
    D1=(D0+(a-D0)*(delta+z.eps/2)**2).sqrt()
    K=R('.5') if i else R.pi()/R(12).sqrt()
    return n**3*lam*((w+tail+err)/R(2).sqrt()+K*D1*z.eps)+R('1e-25')

