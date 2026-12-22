"""Supplementary checks in the manuscript, 164-bit Arb."""
from shared_phase import R,ctx,rho,H,reg,rad,dk
from math import factorial
import ab_weights as ab
ctx.prec=164
ctx.threads=1
if not __debug__:raise RuntimeError('assertions required')

def modes():
    def speed(x):
        f,fp,fpp=ab.vals(0,x)
        g,gp,gpp=ab.vals(1,x)
        c=ab.d*g/f
        cp=(ab.d*gp-c*fp)/f
        cpp=(ab.d*gpp-c*fpp-2*cp*fp)/f
        return -3*cp-2*x*cpp
    s=max(speed((R(2*j+1)+R(0,1))/8192).upper() for j in range(4096))
    assert s<2
    print("speed",s.str(9))
    for l in (1,2):
        p=R(l)+R(15)/16
        assert sum(R(j)**(-p) for j in range(1,21))+R(20)**(1-p)/(p-1)<[0,R('2.1'),R('1.27')][l]
    def I(p):return factorial(p)*(R(p).zeta()-R(p+1).zeta())
    assert I(2)<R('.95')**2 and I(6)<R('2.56')**2
    def J(p):return R(factorial(p))/2**(p+1)
    for k,q in [(1,R('4.75')),(2,R('12.74'))]:
        v=R('1.42')*R('3.63')*(J(2*k+2)+R('.25')*J(2*k+1)+R('.125')**2*J(2*k)).sqrt()
        assert v<q
    c=R('1.42')**2/8
    k=R(1)/80
    q=c*(4*(R('1.75')+R('2.5')*k+k*k)+(1+2*H)**2*sum(v*(R(2)**(-p)+R(2)**(1-p)/(p-1)) for p,v in [(5,R('1.75')),(4,R('2.5')*k),(3,k*k)]))
    assert q<R('1.821')
    print('angular',q.str(10))
if __name__=='__main__':modes()

def finaltest():
    root=R(2).sqrt()
    h=H
    t=R('2.64')
    n=R('1.77')
    w=R('1.16').sqrt()
    g=R('1.3')
    assert 2*sum(R([1,3,3,1][k])*(k+R('.75')).gamma()/R(4)**(k+R('.75')) for k in range(4))<g*g
    err=R('.5')*n*n+R('1.5')*t*t*(R(2)/R('2.75')-R(2)/3)
    a=1+err+root*w*n*8*h*g
    assert a<R('4.3')
    e=h**3*(66*R('4.3')+81*R('1.5')*R('2.03')*n)
    b=R('38.5')*root*w*n*h*h
    c=R('.069')*w*w*(15*R('1.40')*h)**2
    assert e<R('.023') and b<R('.102') and c<R('.035')
    print('mean, angular, linear, metric',*[q.str(9) for q in [a,e,b,c]])
    costs=[
        w*h**3*(61+10*23),
        R('.42')*root*(R('.004')*n+R('1.5')*(37+R('2.3')*21)*h**3*R('2.03')),
        2*w*h**3*((8*root*t+4*37*root*R('1.05'))*h+21*R('6.2')+6),
        root*h*4*w*t*h*h*R(15).sqrt(),
        2*root*h*t*h*h*(81*n*n+2*R('.55')**2*sum(R(factorial(6))*3**k/factorial(k) for k in range(7))).sqrt()]
    assert sum(costs)<R('.054')
    print('residual',*[q.str(9) for q in costs],sum(costs).str(9))
    z=R(1)
    for i in range(2048):
        l=R(i)/2048
        u=R(i+1)/2048
        j=min(R(1), (R('.23')*u+(1-l*l).sqrt()).upper())
        t=(R('.089')**2*u*u+R('.055')**2*(1-l*l)).sqrt()+R('.054')
        p=R('.28')-R('.052')*u*u-R('.023')-R('.102')*j-R('.035')*j*j-R('.004')-R('.395')**2/R('.029')*t*t
        z=min(z,p.lower())
    print('final interval lower bound',z.str(9))
    assert z>R('.023')
if __name__=='__main__':finaltest()
