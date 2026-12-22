"""Spectral preprocessing with Hermite lower density and a sixth moment."""
from balance_repair import *
from balance_phase import moment
from adjoint_mass import test,upper
from seventh_ade import test6
kap=R("3.8")*70/(70-R('3.8'))
if not __debug__:raise RuntimeError
@lru_cache(None)
def flip(k,n):
    v=profile(1)
    def norm(a,g):
        xx=[(k+2+i,x/(k+2+i+g)) for i,x in enumerate(a) if not x.is_zero()]
        return sum(z*w*(1+R(2)/(i+j)-R(n-1)/(i+j)**2)/(i+j) for i,z in xx for j,w in xx)+R(0,'1e-29')
    return norm(v,k-1)+norm(v,k+1)
def spectral(n):
    assert n==7
    h=R(1)/n
    assert reg.A*(reg.A-R('.3945')*(reg.A+12*h**5))>R('.018')
    assert R('14.69')*(1+R('1.20')*reg.A**2/R('.018'))+70*R('.40')**2-5-8<43
    assert 1/R(52).sqrt()+R('.070').sqrt()+R(12).sqrt()*h**R('2.5')<R('.43')
    assert 1+R('8.91')/30<R('1.30')
    assert 7-4*h-R('3.68')/2>4 and (R(n)/4).sinh()>2
    from seventh_regular import refined,hc
    refined(n)
    g=reg.binomial(n,100)
    low=n**5*sum(g[k]**2*(dk(k*n)[1]-rho*dk(k*n)[0]) for k in range(1,len(g)))
    top=(hc.V.Q-rho*hc.U.Q)*n**5
    ma=(hc.U.Q-reg.A)*n**5
    rem=n*n*(top-low)
    ctx.prec=164
    print('initial',top,ma,rem,flush=True)
    assert top<R('1.17') and ma<2 and top+rho*ma<2 and ma>0
    a=R('13.8')
    assert (1-6*R('.43')**2*12*h**5/R('.018'))/(reg.B+12*h**5)>a
    assert a-2*kap>5 and a-kap*R('1.30')>8
    assert rho+8*h**5<R('.3945')
    def cost(y):return 43*y*y+8*y
    assert (1-R(144).sqrt()*h**R('2.5')/(1-(-12*h).exp())**2)>0
    assert kap*(1+1/R('.014'))<292
    assert R('.3945')*(reg.A+12*h**5)+12*h**5<R('.070')
    base=R('.25')
    def rate(k,w,weighted):
        u,v=modes(k)
        sig=R('.20' if k<=3 else '.10' if k<=6 else '.049' if k<=14 else '.014')
        if weighted:v=flip(k,n)
        return (a-kap*(1+sig)*(1+R(1)/(k*k+13)))*w*v-kap*(1+1/sig)*u
    def rate_min(w,weighted):
        b=R('3.68')
        return min([(rate(k,w,weighted)*(k+b)**6).lower() for k in range(2,128)]+[(130*((10 if weighted else 9)*w*(R(5)/8-4*R('14.69')/(128*130))-R(292)*432/(128*130**3))).lower()])
    print('base',base,rate_min(base,False))
    assert rate_min(base,False)>0
    y=R(12)
    for _ in range(5):y=(top.upper()+cost(y)*h**5)/(R('.722')-rho)
    c2=moment(1,n,2)/moment(0,n,2)-R('.3945')
    cd=moment(1,n,n-2)/moment(0,n,n-2)-R('.3945')
    assert c2>R('.32') and cd>R('.439')
    disk=sum(4*n**3*(dk(k*n)[0]-dk(k*n)[1])/k**2 for k in range(1,101))+R('5e-9')
    b=R('3.68')
    base6=n**7*sum(z*z/(n*i+b)**6 for i,z in enumerate(reg.binomial(n,50)) if i)
    alpha=2*h/R('.40').sqrt()
    e=(rem.upper()+cost(y)*h**3)*h*h*(1+alpha)/(base*(1-alpha)*c2)
    er=e*c2
    for i in range(6):
        print('y',y,flush=True)
        assert y>0 and y<R('6')

        a=((1-6*R('.43')**2*y*h**5/R('.018'))/(reg.B+y*h**5)).lower()
        assert a>R('14.3')
        assert a-2*kap>5 and a-kap*R('1.30')>8
        w,C=test(n,er)
        rate6=rate_min(w,True)
        gain=rate6*base6
        margin=(rem.upper()-gain+cost(y)*h**3)*h**2
        _,C6=test6(n,er)
        print('C6',C6)
        extra=rate6*ex*C6
        er=margin/(C+extra/(1-rho))
        e=margin/(C*c2+extra)
        total=n*margin/(C*cd+extra)
        assert 0<e and 0<C and 0<rate6
        ynew=(top.upper()+cost(y)*h**5+disk+(1-rho-c2)*e)/(1-rho-R(12).sqrt()*h**R("2.5")*y.sqrt())
        if i==5:break
        y=ynew.upper()
    assert y.sqrt()<R('1.508') and C>R('.642') and w>R('.531') and er<R('.2305') and e<R('.623') and total<R('3.447')
    D=[sum(2*n**6*l*(dk(n*l-1)[j]/(n*l-1)**2-dk(n*l+1)[j]/(n*l+1)**2) for l in range(1,33)) for j in (0,1)]
    tail=n/(1-R(1)/(n*32))**2/(3*32**3)
    diag=D[1]/(D[0]+tail)-R('.3945')
    assert D[0]>R('6.676') and diag>R('.5')
    bd=n*margin/(C*R('.5')+extra)
    print('diagonal',*[u.str(8) for u in [D[0],diag,bd,bd/D[0],margin,C,extra]])
    assert bd/D[0]<R(35)/72
    assert diag>R('.50039') and bd<R('3.113') and bd/D[0]<R('.467')
    assert C>R('.64234') and extra>R('.08167') and margin<R('.17912')
    for p,b in zip(upper(n,R('.2305')),['1.895','.874','.051']):assert p<R(b),(p,b)
    vals=[y.sqrt(),w,C,er,e,total,*upper(n,er)]
    print(n,'spectral',*[u.str(8) for u in [disk,y.sqrt(),w,C,rate6,er,e,total,*upper(n,er)]],flush=True)
if __name__=='__main__':
    from seventh_excess import excess
    ex=excess(7,'3.68').lower()
    assert ex>R('.000915')
    spectral(7)
