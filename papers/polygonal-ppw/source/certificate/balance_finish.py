"""Scalar enclosure for 20 <= n <=31."""
from balance_phase import R,ctx,rho,moment,reg,dk
from shared_phase import dual
from math import factorial as fac
ctx.prec=164
ctx.threads=1
if not __debug__:raise RuntimeError('assertions required')
def check_modes():
    for n in range(20,32):
        for k in range(2,int(7*n/10)+1):
            L=moment(0,n,k)
            assert L>0
            if k<=5:assert R(k*k)/(4*n**5*L)<R('.001')
            J=dual(k) if k<=12 else dk(k)[2]/(k*k+13)
            assert 2*J/L<(R('.089') if k<=5 else R('.019'))**2
        for k,t in [(2,'.328'),(6,'.507'),(n-2,'.55')]:
            assert moment(1,n,k)/moment(0,n,k)-R('.394')>R(t)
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
        a=2*h*k+R(2)/31
        d=a+s
        return (-3*a).exp()*(9/d+6/d**2+2/d**3)
    f=2*sum(w*moment(i) for i,w in enumerate(c))
    return p(3),f
def vals(N,co,J,K,g0,w,beta,eps,gap):
    h=R(1)/N
    a,f=high(N)
    root=R(2).sqrt()
    g=(1+g0*g0).sqrt()+g0
    r=R('2.32')
    t2=r*r*(2/(3-2*beta)-R(2)/3)
    t1=r*r*(2/(3-beta)-R(2)/3)
    b=(g*g+t2).sqrt()
    mean=(1+(w-1)*g*g+w*t1+root*J.sqrt()*g*8*h*R('1.4'))
    c0=10*mean*h**3
    c1=67*h**3*w*(g*g+t1)
    c2=root*g*h**2*(K.sqrt()*2*R('.847')*R('14.69')*R('1.16')+
       J.sqrt()*(2*R('.394')*6*R('1.10')*R('.081')+h**3*R('1.16')*(38*15+R('.394')*16*6)))
    c3=R('.069')*K*(R('14.69')*R('1.225')*h)**2
    # residual costs
    grad=J.sqrt()*h*(R('.081')+10*h*h*R('10.42')+R('.044')/(1-h)*R('2.5'))
    vol=root*R('.42')*(eps*g+47*h**3*w*b)
    vv=2*J.sqrt()*h**3*(h*root*(8*R('2.64')+4*6*R('1.05'))+21*(R('2.70')+4*h*R('1.23')+R('.044')*R('6.6'))+R('2.70')+R('.044')*25)
    inv=root*h*R(20)/3*J.sqrt()*R('2.64')*h*h*R(15).sqrt()
    hi=root*h/R('.7')*((a*g)**2+f*R('.61')**2).sqrt()
    print('constants',*[x.str(7) for x in [g,b,mean,c0,c1,c2,c3,grad,vol,vv,inv,hi]])
    return [c0,c1,c2,c3,grad,vol,vv,inv,hi]
def close(N,t,co):
    a,b,c,d,e,f,g,i,k=t
    best=R(1)
    for m in range(2048):
        l,v=R(m)/2048,R(m+1)/2048
        j=min(R(1),(R('.16')*v+(1-l*l).sqrt()).upper())
        z=(R('.089')**2*v*v+R('.019')**2*(1-l*l)+k*k).sqrt()+f+(e+g+i)*j
        r=co*(R('.507')-R('.179')*v*v)-R('.0001')-a-b-c*j-d*j*j-R('.012')-R('.395')**2/R('.029')*z*z
        best=min(best,r.lower())
    print("final lower",best.str(9))
    assert best>R(".04")
if __name__=='__main__':
    check_modes()
    t=vals(20,*map(R,['.702','.59','.39','.52','1.60','.225','.009','.65']))
    close(20,t,R('.702'))
