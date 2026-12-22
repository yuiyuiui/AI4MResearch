"""Spectral preprocessing with Hermite lower density and a sixth moment."""
from balance_repair import *
from balance_phase import moment
from adjoint_mass import test,upper
if not __debug__:raise RuntimeError
@lru_cache(None)
def flip(k,n):
    v=profile(1)
    def norm(a,g):
        xx=[(k+2+i,x/(k+2+i+g)) for i,x in enumerate(a) if not x.is_zero()]
        return sum(z*w*(1+R(2)/(i+j)-R(n-1)/(i+j)**2)/(i+j) for i,z in xx for j,w in xx)+R(0,'1e-29')
    return norm(v,k-1)+norm(v,k+1)
def spectral(n):
    assert n==9
    h=R(1)/n
    assert reg.A*(reg.A-R('.3945')*(reg.A+12*h**5))>R('.018')
    assert R('14.69')*(1+R('1.30')*reg.A**2/R('.018'))+80*(R('.86')**2+R('.60')**2)<136
    assert 7-4*h-R('5.1')/2>4 and (R(n)/4).sinh()>2
    top,ma,rem=regular(n)
    ctx.prec=164
    assert top<R('1.17') and ma<2 and top+rho*ma<2 and ma>0
    a=R('14.5' if n>=12 else '14.3' if n>=10 else '14.1')
    assert (1-R('4.34')*R('.84')**2*12*h**5/R('.018'))/(reg.B+12*h**5)>a
    assert rho+8*h**5<R('.3945')
    def cost(y):return 136*y*y+8*y
    assert (1-R(144).sqrt()*h**R('2.5')/(1-(-12*h).exp())**2)>0
    base=(-12*h).exp()*(1-R(144).sqrt()*h**R('2.5')/(1-(-12*h).exp())**2)**2
    def rate(k,w,weighted):
        u,v=modes(k)
        sig=R('.20' if k<=3 else '.10' if k<=6 else '.049' if k<=14 else '.014')
        if weighted:v=flip(k,n)
        return (a-kap*(1+sig)*(1+R(1)/(k*k+13)))*w*v-kap*(1+1/sig)*u
    def rate_min(w,weighted):
        b=R(['4.08','4.23','4.39','4.55','4.73','5.08'][n-9])
        return min([(rate(k,w,weighted)*(k+b)**6).lower() for k in range(2,128)]+[(130*(10*w*(R(5)/8-4*R('14.69')/(128*130))-R(290)*432/(128*130**3))).lower()])
    assert rate_min(base,False)>0
    y=R(12)
    for _ in range(5):y=(top.upper()+cost(y)*h**5)/(R('.722')-rho)
    c2=moment(1,n,2)/moment(0,n,2)-R('.3945')
    cd=moment(1,n,n-2)/moment(0,n,n-2)-R('.3945')
    assert c2>R('.32') and cd>R('.46')
    disk=sum(4*n**3*(dk(k*n)[0]-dk(k*n)[1])/k**2 for k in range(1,101))+R('5e-9')
    b=R(['4.08','4.23','4.39','4.55','4.73','5.08'][n-9])
    base6=n**7*sum(z*z/(n*i+b)**6 for i,z in enumerate(reg.binomial(n,50)) if i)
    alpha=2*h/R('.59').sqrt()
    e=(rem.upper()+cost(y)*h**3)*h*h*(1+alpha)/(base*(1-alpha)*c2)
    er=e*c2
    for i in range(6):
        assert y>0 and y<R('3.6')
        w,C=test(n,er)
        rate6=rate_min(w,True)
        gain=rate6*base6
        margin=(rem.upper()-gain+cost(y)*h**3)*h**2
        extra=rate6*R('.00051')*w*R('.60')
        er=margin/(C+extra/(1-rho))
        e=margin/(C*c2+extra)
        total=n*margin/(C*cd+extra)
        assert 0<e and 0<C and 0<rate6
        ynew=(top.upper()+cost(y)*h**5+disk+(1-rho-c2)*e)/(1-rho-R(12).sqrt()*h**R("2.5")*y.sqrt())
        if i==5:break
        y=ynew.upper()
    vals=[y.sqrt(),w,C,er,e,total,*upper(n,er)]
    bounds={9:['1.445','.632','.733','.1402','.409','2.552','1.551','.639','.0209']}
    for i,(v,bound) in enumerate(zip(vals,bounds[14 if n>=12 else n])):
        assert (v>R(bound) if i in (1,2) else v<R(bound)),(i,v,bound)
    assert all(x<y for x,y in zip(upper(n,R('.1402')),map(R,['1.551','.639','.0209'])))
    print(n,'spectral',*[u.str(8) for u in [disk,y.sqrt(),w,C,rate6,er,e,total,*upper(n,er)]],flush=True)
if __name__=='__main__':
    from sixth_excess import excess
    assert excess(9,'4.08')>R('.00051')
    spectral(9)
