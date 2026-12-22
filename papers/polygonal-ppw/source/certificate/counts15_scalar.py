"""Residual and final scalar test for 15, 16 and 17."""
from balance_phase import R,ctx,reg,dk,rho,moment
from shared_phase import dual
from flint import arb_poly
from math import factorial as fac,comb
import ab_weights as ab
ctx.prec=164
ctx.threads=1
if not __debug__:raise RuntimeError('assertions required')
h=R(1)/15
J=R('.634')
L=R('.375')
W=R('1.54')
g=R('.36')
H=h**R('2.5')
rt=R(2).sqrt()
def polynomial():
    for i in range(4096):
        y=(R(2*i+1)+R(0,1))/8192
        a,ax,axx=ab.vals(0,y)
        b,bx,bxx=ab.vals(1,y)
        c=ab.d*b/a
        cp=(ab.d*bx-c*ax)/a
        cpp=(ab.d*bxx-c*axx-2*cp*ax)/a
        assert -3*cp-2*y*cpp<R('1.33')+R('.52')*(1-y)
    print("speed passed")
def harmonics():
    c=(arb_poly([1,-1])**4*arb_poly([1,-R('.34')])**2).coeffs()
    def w(k):return sum(d*dk(k+i)[0] for i,d in enumerate(c))
    for n in [15,16,17]:
        for k in range(2,11):
            a=moment(0,n,k)
            assert a>0
            if k<=9:assert 2*dual(k)/a<R('.089' if k==2 else '.055' if k<=5 else '.0195')**2
            if k<=5:
                z=k*k/(4*n**5*a)
                v=R('.0015' if k==2 else '.062')
                assert R('1.85')*z<v*R('.130')
                assert z*16/3<v*L
                assert z<v*R('.094') and 2*z/3<v*R('.08')
            if k in [2,3,6,10]:
                assert moment(1,n,k)/a-R('.394')>R({2:'.328',3:'.401',6:'.503',10:'.503'}[k])
                p=(w(k)-k*k*((n-k)*(w(n-1)/(n-1)**2-w(n+1)/(n+1)**2)+w(2*n-k)/(2*n-k)**2))/a
                assert p<R({2:'.117',3:'.068',6:'.020',10:'.0075'}[k])
        s=4*n**3*sum(w(n*l+1)/l**2 for l in range(1,21))+720/(R(n)**4*8*20**8)
        v=R(2)*rt*L.sqrt()/n*(sum((n**3*w(n*l+1)).sqrt()/(l*(l-R(9)/n)) for l in range(1,21))+2*R(180).sqrt()/n**2*2/(9*R(20)**R('4.5')))
        print("S and inverse",n,s.str(8),v.str(8))
        assert s<R('.001535') and v<R('.00576')
def scalar():
    c=R('1.415')*R(12).sqrt()*H
    # The density bound and weighted costs are checked in interpolation.py.
    assert 2*c+c*c/(1-(-2*h).exp())**2<R('.0133')
    assert R('2.64')*h*h*(W-1)<R('.0133')
    assert (R('.0133')+R('10.56')*h**3)/2<R('.0083')
    assert c+R('5.28')*h**3*4/2/R(1).exp()<R('.0083')
    assert (8*R.pi()**2/6/R('7.92')).sqrt()<R('1.29')
    assert 4*(2*R('.08')).sqrt()*(1-(-R('.5')).exp())+4*R('.094').sqrt()*(-R(1)).exp().asin()<R('1.10')
    assert R('.317')+R('.059')*(1-(R('.882')/R('1.018'))**2)<R('.332')
    Y=4*(4*h).exp()*(2-4*h).zeta()
    for l,D,target in [(6,'.54','1.9'),(15,'1.56','5')]:
        v=(2*l*R('.437')).sqrt()*R(D)*h.sqrt()+60*h*h+2*l*Y*(R('.125')+h/4)*h+rt*l*l*R('3.63')*h**3/2*R('.71')*(R('1.12')+8*h*R('1.37'))
        assert v<R(target)
    assert rt*(1+5*h**3)<R('1.42')
    m=((1-h)**2-15*h*h).sqrt()
    b=(m-h-1).exp()/(m-h)
    d1=R('1.42')/rt*4*(b/4+h/3)
    d2=R('1.42')/rt*4*(2*h).exp()*R(2)**(2*h-1)*(b/16+h/5)
    dt=R('1.42')/rt*4*(2*h).exp()*(b*((3-2*h).zeta()-1)/4+h/2*((2-2*h).zeta()-1))
    f=120*h**3/m
    print('high',*[d.str(7) for d in (d1,d2,d1+dt,(dt+d1)*f/(1-f))])
    assert d1<R('1.111') and d2<R('.195') and d1+dt<R('1.503') and (dt+d1)*f/(1-f)<R('.063')
    a=8*h
    v=2*(a/2).exp()*sum(comb(4,l)*R(2)**(l-4)*fac(l)/(7-a-l)**(l+1) for l in range(5))+2*(-R(4)).exp()*R(13)/32/(1-(-R(1)).exp())**(2+a)
    assert v<R('1.08')**2
    def b0(k):return R(fac(k))/4**(k+1)
    assert b0(8)+(2+a)*b0(7)+(1+2*a)*b0(6)+a*b0(5)<1
    assert 24*(R(4).zeta()-R(5).zeta())<R('1.05')**2
def projection():
    f=R('1.015')
    c=R('.356')
    K=R('2.2')
    D=R('1.415')
    A=R('6.6')
    B=R('16.8')
    q=R('.394')
    z=R('.017')
    assert R('7.92')*c*c>1
    assert 20*H**2<R('.104')*z*z
    # The operator estimate uses the short interval separately from the Gamma integrals.
    cutoff=R('.1')
    peak=R('1.31')*cutoff**(-R('.395'))
    assert W<peak<W*cutoff**(-g)
    assert peak/(2-R('.395'))<W*cutoff**(-g)/(2-g)
    assert (1+W.sqrt()*10**(g/2))*D*H+h*h*W*R('.1')**(2-g)/(2-g)<R('.0048')
    Z=K*(D+D)+c*D**2
    Y=K+c*D
    t=f*f*H*Z+f*(A+B)*(2*h**R('4.5')*Y+R('6.5').sqrt()*c*h**R('3.5'))
    s=f*H*Z+2*A*h**R('4.5')*Y
    v=c*R('6.5').sqrt()*A*h**R('3.5')/R('.068')
    a=v+s/R('.104')
    b=R('.43')*D*H/R('.104')
    x=R('.607')*t+R('.069')*(1-R('.393')**2)*a
    y=R('.069')*(1-R('.393')**2)*b+R('.069')*(23+23+R('1.60')*9+q*R('1.30')*9)*h**R('3.5')
    print("projection",*[r.str(7) for r in [t,s,v,a,b,x,y]])
    assert x<R('.014') and y<R('.00075') and a<R('.106') and b<R('.007')
    assert R('.393')*(R('.1729')*(1-q*q)-R('.85')*(R(1)/26+R('.174')*81*h**7)-R('.0048'))>R('.0426')
    cost1=R('1.2')*x*x/R('.104')+2*R('.024')*a*a+R('.75')**2*h**5*R('.262')/R('.0008')
    cost2=6*y*y/R('.104')+2*R('.024')*b*b+R('.0002')+2*q*q*R('.174')*z*R('.30')
    print("loss",cost1.str(7),cost2.str(7))
    assert cost1<R('.0035') and cost2<R('.00059')
def final():
    def bounds(x,y,z):
        j=min(R(1),((R('.0015')*x+R('.062')*y).sqrt()+z.sqrt()).upper())
        v=R('.482')*j
        r=v+(1+v*v).sqrt()
        t=R('1.29')+R('1.10')*j
        b=r*r+(2/(3-g)-R(2)/3)*t*t
        b2=(r*r+(2/(3-2*g)-R(2)/3)*t*t).sqrt()
        mean=1+W*b-r*r+8*h*(2*J).sqrt()*r*R('1.08')
        c0=12*mean*h**3
        c1=36*h**3*b*(2+W)/3
        c2=rt*r*h*h*(2*R('.332').sqrt()*R('.847')*R('14.69')*R('1.02')+J.sqrt()*(2*R('.394')*6*R('1.14')*R('.08')+h**3*R('1.02')*(34*15+R('.394')*14*6)))
        c3=R('.069')*L*(R('14.69')*R('1.122')*h)**2
        flux=J.sqrt()*h*(R('.08')+R('6.65')*h*h*R('8.95')+R('.038')/(1-h)*R('2.5'))
        vol=rt*R('.42')*(R('.0083')*r+33*h**3*W*b2)
        q0=R('2.38')+4*h*R('1.12')+R('.038')*4
        d0=R('.019')+4*h*R('.08')+(R('.028')+R('.038'))*4
        vv=2*J.sqrt()*h**3*(h*rt*(8*R('2.64')+4*7*R('1.05'))+9*q0+6*d0+R('2.38')+R('.038')*15)
        al=R('.12')
        iv=R('.00576')
        hi=(al*(R('.117')*x+R('.068')*y)+R('.0075')*z+L*R('.001535')*j*j)/50+(1/al-1)*(9*iv*j/10)**2
        ell=(R('.089')**2*x+R('.055')**2*y+R('.0195')**2*z+hi).sqrt()+iv*j+vol+(flux+vv)*j
        margin=R('.64')*(R('.503')-R('.175')*x-R('.102')*y)-R('.0001')-c0-c1-c2*j-c3*j*j-R('.0035')-R('.395')**2/R('.042')*ell**2
        return margin,j,r,b,b2,mean,c0,c1,c2,c3,flux,vol,vv,ell
    test=bounds(R(0),R(0),R(1))
    print("endpoint",*[v.str(8) for v in test],flush=True)
    assert test[3]*W<R('2.2')**2 and test[5]<R('4.3')
    m=192
    best=R(1)
    pair=None
    for i in range(m):
        for l in range(m-i):
            q=bounds(R(i+1)/m,R(l+1)/m,R(m-i-l)/m)[0]
            if q.lower()<best:best=q.lower();pair=(i,l)
    print('lower margin',best.str(8),pair)
    assert best>R('.02')
if __name__=='__main__':
    polynomial()
    harmonics()
    scalar()
    projection()
    final()
