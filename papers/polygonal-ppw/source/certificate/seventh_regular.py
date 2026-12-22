"""Polynomial bounds for paired flux, carrier volume and weighted first mode."""
from balance_repair import *
from balance_phase import moment
from balance_trials import norm,row,spin,scale,add,integral,product,hc
import balance_trials as bt
def refined(n):
    assert n==7
    from contextlib import redirect_stdout
    from io import StringIO
    with redirect_stdout(StringIO()):
        hc.startcheck('seventh.json',2400,320)
    assert hc.n==7
    print("seventh.json",2400,ctx.prec,hc.U.eps.str(8),hc.V.eps.str(8))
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
def spectral(n):
    a=row(n)
    c0=radial(n,hc.U,0)
    c1=radial(n,hc.V,1)
    print('radial',n,c0.str(8),c1.str(8))
    print(n,'mode',*[y.upper().str(7) for y in a],flush=True)
    def trial(z,i):
        u=scale(spin({k:p for k,p in z.f.items() if k!=i},-i),z.Q.mid()*n**4)
        return u if integral({0:z.f[i]})>0 else scale(u,-1)
    u=trial(hc.U,0)
    v=trial(hc.V,1)
    q=scale(add(v,{-k:p for k,p in v.items()}),R(1)/2)
    d=add(u,scale(q,-1))
    

    h=R(1)/n
    r2=Poly([0,0,1])
    g=multiplier()
    rg=g.derivative().left_shift(1)
    print('lambda',*[z.Q.str(7) for z in [hc.U,hc.V]])
    for z,lt in [(hc.U,'5.78'),(hc.V,'14.66')]:
        assert abs(1/z.Q-R(lt))<R('.01')
    def der(p,k):
        return p.derivative().left_shift(1)*h,p*(k*h)
    def ng(k):
        return [der(f[k],k) for f in [u,q]]
    fs=Poly([])
    gs=Poly([])
    vol=Poly([])
    for k in q:
        for a0,b0 in zip(*ng(k)):
            fs+=(a0-g*b0)**2
            gs+=(rg*b0)**2
        vol+=((r2*R('14.66')-1)*g*q[k]-r2*R('5.78')*u[k])**2
    err0=a[2];err1=a[11]/(1-h)
    cc=R('.000001')
    ff=trialnorm(n,fs).sqrt()+cc*norm(n,q,0,True)+err0+err1
    gg=h*trialnorm(n,gs,2).sqrt()+cc*h*norm(n,q,2,True)+R('.75')*err1
    ww=trialnorm(n,vol,2).sqrt()+(15*cc+R('.01'))*norm(n,q,2)+R('.01')*norm(n,u,2)+(15*err1+6*err0)*n/(2*R(1).exp())
    cost=ww+4*h*(9*a[14]+6*a[18])
    print('costs',*[b.str(8) for b in [ff,gg,ff+2*gg,ww,cost]])
    assert c0<R('.90') and c1<R('2.25')
    from seventh_data import values
    caps=values(n)
    cases=[a[1],a[10],a[5],a[14],a[3],a[12],a[6],a[15],a[2],a[11],ff]
    for name,v in zip('rf rg U V du dv W0 W1 fu gv flx'.split(),cases):
        assert v<caps[name],(n,name,v,caps[name])
if __name__=='__main__': 
    spectral(7)

