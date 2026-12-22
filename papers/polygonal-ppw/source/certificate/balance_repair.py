"""Replacement of the paired Hardy estimate in (135), by analytic tail tests."""
from balance_arithmetic import R,ctx,reg,dk,rho,regular
from balance_average import avg
from functools import lru_cache
if not __debug__:raise RuntimeError('assertions required')
ctx.prec=164
ctx.threads=1
def profile(j):
    a=(2*[reg.A,reg.B][j]/reg.integral(j,0)).sqrt()
    return [R(0)]*j+[x for b in reg.series(j,reg.roots[j]) for x in (a*b,R(0))]+[R(0)]*(1-j)
@lru_cache(None)
def modes(k):
    u=profile(0)
    v=profile(1)
    def norm(a,m):
        h=[(k+2+i,x/(k+2+i+m)) for i,x in enumerate(a) if not x.is_zero()]
        return sum(z*w/(i+j) for i,z in h for j,w in h)+R(0,'1e-30')
    D=2*norm([x-y for x,y in zip(u,v)],k)
    T=norm(v,k-1)+norm(v,k+1)
    return D,T
kap=R('3.8')*80/(80-R('3.8'))
def rate(k,w):
    D,T=modes(k)
    sig=R('.2') if k<=3 else R('.06')
    a=R('14.65')-kap*(1+sig)*(1+R(1)/(k*k+13))
    return (a*w*T-kap*(1+1/sig)*D)*(k+2)**5
def check():
    for w,lower in [('.40','2.26'),('.64','4.10'),('.667','4.25')]:
        v,k=min((rate(k,R(w)).lower(),k) for k in range(2,128))
        assert v>R(lower)
        print('min',w,v.str(8),k,flush=True)
    print('first few',*[rate(k,R('.667')).str(7) for k in range(2,10)])
if __name__=='__main__':check()
def spectrum():
    for n in range(18,32):
        h=R(1)/n
        top,ma,rem=regular(n)
        init=(-12*h).exp()*(1-R(180).sqrt()*h**R('2.5')/(1-(-12*h).exp())**2)**2
        assert init>R('.4') and 1-R(180).sqrt()*h**R('2.5')/(1-(-12*h).exp())**2>0
        y=R(15)
        for _ in range(5):
            cost=136*y*y+R('.28')*((y+R('.43')*y.sqrt()*R('12.1'))/R('.104'))**2+8*y
            y=(top.upper()+cost*h**5)/(R('.722')-rho)
        rt=R('4.25') if n>=20 else R('4.10')
        gain=rt*n**7*sum(z*z/(n*i+2)**5 for i,z in enumerate(reg.binomial(n,50)) if i)
        er=rem.upper()-gain+cost*h**3
        w,c,C=avg(n)
        assert y<R('1.89')**2 and top<R('1.17') and er>0
        assert ma<2 and top+rho*ma<2
        print(n,*[v.upper().str(8) for v in [y,gain,er*h/C/R('.55'),er*h/C/R('.328')]],flush=True)
        if n>=20:
            assert w>R('.667') and C>R('.702')
            assert er*h/C/R('.55')<R('1.66') and er*h/C/R('.328')<R('2.78')
        else:
            assert w>R('.64') and C>R('.671') and er*h/C/R('.55')<R('2.07') and er*h/C/R('.328')<R('3.46')
if __name__=='__main__':spectrum()
