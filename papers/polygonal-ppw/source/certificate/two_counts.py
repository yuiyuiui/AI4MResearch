"""Scalar enclosure for 18 <= n <=19."""
from balance_phase import R,ctx,rho,moment,reg,dk
from shared_phase import dual
from math import factorial as fac
ctx.prec=164
ctx.threads=1
if not __debug__:raise RuntimeError('assertions required')
def check_modes():
    for n in (18,19):
        for k in range(2,int(7*n/10)+1):
            L=moment(0,n,k)
            assert L>0
            if k<=5:assert R('8.66')*k*k/(4*n**5*L)<(R('.00035') if k==2 else R('.0141'))
            J=dual(k) if k<=12 else dk(k)[2]/(k*k+13)
            assert 2*J/L<(R('.089') if k==2 else R('.055') if k<=5 else R('.019'))**2
        for k,t in [(2,'.328'),(3,'.402'),(6,'.506'),(n-2,'.55')]:
            assert moment(1,n,k)/moment(0,n,k)-R('.394')>R(t)
    assert (R(17)/9).zeta()<R('1.77') and (R(26)/9).zeta()<R('1.23')
    assert ((1-R(1)/18)**2-R(15)/324).sqrt()>R('.919')
    assert (R('.863')-1).exp()/R('.863')<R('1.012')
    print('moment and split checks passed')
def high(N):
    h=R(1)/N
    # P_0 = (1-y)^2(1-.34y)
    def p(t):
        y=(-2*h*t).exp()
        return (1-y)**2*(1-R('.34')*y)
    c=[R(1)]
    for x in [R(1)]*4+[R('.34')]*2:
        c=[a-x*b for a,b in zip(c+[R(0)],[R(0)]+c)]
    s=R('1.4')
    def moment(k):
        a=2*h*k+R(2)/19
        d=a+s
        return (-3*a).exp()*(9/d+6/d**2+2/d**3)
    f=2*sum(w*moment(i) for i,w in enumerate(c))
    return p(3),f
def vals(N,co,J,K,g0,w,beta,eps,gap):
    h=R(1)/N
    a,f=high(N)
    root=R(2).sqrt()
    g=(1+g0*g0).sqrt()+g0
    r=R('2.39')
    t2=r*r*(2/(3-2*beta)-R(2)/3)
    t1=r*r*(2/(3-beta)-R(2)/3)
    b=(g*g+t2).sqrt()
    mean=(1+(w-1)*g*g+w*t1+root*J.sqrt()*g*8*h)
    c0=11*mean*h**3
    c1=42*h**3*w*(g*g+t1)
    c2=root*g*h**2*(K.sqrt()*2*R('.847')*R('14.69')*R('1.04')+
       J.sqrt()*(2*R('.394')*6*R('1.10')*R('.071')+h**3*R('1.04')*(32*15+R('.394')*13*6)))
    c3=R('.069')*K*(R('14.69')*R('1.14')*h)**2
    # residual costs
    grad=J.sqrt()*h*(R('.071')+10*h*h*R('9.26')+R('.034')/(1-h)*R('2.5'))
    vol=root*R('.42')*(eps*g+38*h**3*w*b)
    vv=2*J.sqrt()*h**3*(h*root*(8*R('2.64')+4*6*R('1.05'))+21*(R('2.45')+4*h*R('1.14')+R('.034')*R('4'))+R('2.45')+R('.034')*15)
    inv=root*h*R(20)/3*J.sqrt()*R('2.64')*h*h*R(15).sqrt()
    hi=root*h/R('.7')*((a*g)**2+f*R('.62')**2).sqrt()
    print('constants',*[x.str(7) for x in [g,b,mean,c0,c1,c2,c3,grad,vol,vv,inv,hi]])
    return [c0,c1,c2,c3,grad,vol,vv,inv,hi]
def check():
    a,b,c,d,e,f,g,i,k=vals(18,*map(R,['.671','.66','.422','.545','1.75','.275','.012','.61']))
    m=256
    best=R(1)
    pair=None
    for l in range(m):
        for t in range(m-l):
            x,y=R(l+1)/m,R(t+1)/m
            u=R(m-l-t)/m
            j=min(R(1),((R('.00035')*x/R('.422')+R('.0141')*y/R('.422')).sqrt()+u.sqrt()).upper())
            ell=(R('.089')**2*x+R('.055')**2*y+R('.019')**2*u+k*k).sqrt()+f+(e+g+i)*j
            r=R('.671')*(R('.506')-R('.178')*x-R('.104')*y)-R('.0001')-a-b-c*j-d*j*j-R('.019')-R('.395')**2/R('.035')*ell**2
            if r.lower()<best:best=r.lower();pair=(l,t)
    print('lower',best.str(8),pair)
    assert best>R('.021')
if __name__=='__main__':
    check_modes()
    check()
