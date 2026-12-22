"""A spectral bound using the centered log in the loss D0. All bounds are balls."""
from balance_repair import *
from balance_phase import moment
from balance_trials import norm,row,spin,scale,add,integral,product,hc
if not __debug__:raise RuntimeError('assertions required')
def spectral(n):
    h=R(1)/n
    top,ma,rem=regular(n)
    ctx.prec=164
    assert top<R('1.17') and ma<2 and top+rho*ma<2 and ma>0
    def cost(y):return 136*y*y+R('.28')*((y+R('.43')*y.sqrt()*R('12.1'))/R('.104'))**2+8*y
    base=R('.25')
    assert (-12*h).exp()*(1-R(180).sqrt()*h**R('2.5')/(1-(-12*h).exp())**2)**2>base
    def rate_min(w):
        return min([rate(k,w).lower() for k in range(2,128)]+[(R('10.41')*w*(R(5)/8-4*R('14.69')/(128*130))-R(71)*432/(128*130**3)).lower()])
    assert rate_min(base)>0
    y=R(15)
    for _ in range(6):
        y=(top.upper()+cost(y)*h**5)/(R('.722')-rho)
    c2=moment(1,n,2)/moment(0,n,2)-R('.394')
    cd=moment(1,n,n-2)/moment(0,n,n-2)-R('.394')
    assert c2>R('.327') and cd>R('.52')
    disk=sum(4*n**3*(dk(k*n)[0]-dk(k*n)[1])/k**2 for k in range(1,101))+R('5e-9')
    base5=n**7*sum(z*z/(n*i+2)**5 for i,z in enumerate(reg.binomial(n,50)) if i)
    for i in range(3):
        assert y>0 and y<R('3.5')
        w,c,C=avg(n,y.sqrt())
        rate5=rate_min(w)
        gain=rate5*base5
        er=(rem.upper()-gain+cost(y)*h**3)*h**2/C
        e=er/c2
        assert 0<e and 0<C and 0<rate5
        ynew=(top.upper()+cost(y)*h**5+disk+(1-rho-c2)*e)/(1-rho-R(12).sqrt()*h**R("2.5")*y.sqrt())
        if i==2:break
        y=ynew.upper()
    print(n,'spectral',*[u.str(8) for u in [disk,y.sqrt(),w,C,rate5,n*e,n*er/cd]],flush=True)
    a=row(n)
    z=hc.V
    f=spin({k:p for k,p in z.f.items() if abs(k-1)==n},-1)
    q=scale(f,z.Q.mid()*n**4)
    x=scale(add(q,{-k:v for k,v in q.items()}),R(1)/2)
    low=(n*integral(product(x,x))).sqrt()-a[11]*n/(n-1)
    print(n,'mode',*[q.upper().str(7) for q in a],low.lower().str(8),flush=True)
    if n>=15:
        assert y<R('1.415')**2 and w>R('.622') and C>R('.640') and e<R('.262') and n*er/cd<R('2.34')
        assert c2>R('.328') and cd>R('.55')
        upper=['.54','7.76','.028','1.10','1.35','1.094','1.00','2.36','8.87','1.56','20','.038','1.122','1.37','1.116','1.018','2.38','8.95','.080']
        assert low>R('.882') and all(x<R(v) for x,v in zip(a,upper))
    def trial(z,i):
        u=scale(spin({k:p for k,p in z.f.items() if k!=i},-i),z.Q.mid()*n**4)
        return u if integral({0:z.f[i]})>0 else scale(u,-1)
    u=trial(hc.U,0)
    v=trial(hc.V,1)
    q=scale(add(v,{-k:p for k,p in v.items()}),R(1)/2)
    d=add(u,scale(q,-1))
    assert norm(n,d,2)<R('.019')
    print(n,"difference" ,norm(n,d,2).str(8),"trial moments",norm(n,q,4).str(8),norm(n,q,4,True).str(8))
if __name__=='__main__': 
    for n in (17,16,15):spectral(n)
