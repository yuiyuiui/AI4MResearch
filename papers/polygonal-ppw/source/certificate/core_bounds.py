"""Scalar enclosures for the nonlinear comparison. Use 164-bit Arb."""
import sys
from math import factorial as fac
import sign_certificate as sign
from sign_certificate import reg, R, rad, ctx, rho
if not __debug__: raise RuntimeError("need assertions")
ctx.prec=164
ctx.threads=1
D=1024
H=R(1)/64
def test_gap():
    maxc=maxe=maxa=R(0)
    for n in range(64,256):
        h=R(1)/n
        val=sign.regular_upper(n)
        b=reg.binomial(n,100)
        base=sum(b[j]**2*(1-R('25.5')/(n*j+1)**2)/(2*(n*j+1)**3) for j in range(1,len(b)))*n**5
        C=((val+43000*h**5)/(1-rho)-base)*n
        maxc=max(maxc,C.upper())
        B=4*h-(1-R(12).sqrt()*R('2.7')*h**R('2.5')/(1-(-8*h).exp())**2).log()
        assert B<R('.084')
        e=R('2.7')/n
        diff=(-2*B).exp()*e*n-R('2.8')*e.sqrt()-C
        assert diff>0,(n,diff)
        maxe=max(maxe,((R('2.8')*e.sqrt()+C)*(2*B).exp()).upper())
        y=R('2.7')/(1-R('8.5')*(12*h)**2)
        maxa=max(maxa,y.upper())
    print("upper bounds",maxc.str(10),maxe.str(10),maxa.str(10),flush=True)
def kern(s):
    return R(8)/3*s**4*(-R('1.2')*H*s).exp()*(1-R('3.4')*(H*s)**2)

def rtest():
    a=b=R(0)
    points=[R(j)/10 for j in [0,1,2,3,4,5,6,7,8,9,10,11,12,14,16,18,20,22,24,26,28,30,32,34,36,38,40]]
    estimates=[R(0) for i in points]
    for j in range(D*10):
        s=R(j)/D
        v=s+R(1)/D
        d=kern(s)*s/(2*D*v.sinh()**2)
        a+=d
        b+=d*8/R.pi()**2*s*s/(s*s+R.pi()**2/4)
        for i in range(1,len(points)):
            l,r=points[i-1:i+1]
            if s>=r:estimates[i]+=2*d
    print("mass and spacing",a.str(10),b.str(10))
    assert a>R('9.6') and b>R('5.5')
    for i in range(1,len(points)):
        l,r=points[i-1:i+1]
        if l<1:
            ratio=1/estimates[i]
            assert ratio<R('.055')
        else:
            ratio=l/l.sinh()**2/estimates[i]
            print("r",l.str(4),ratio.str(6))
            assert ratio<R('.049')
    z=R('1.2')
    ratio=z/z.sinh()**2/estimates[12]
    assert ratio<R('.029')
    c=ratio+1/(R('9.6')*(2*z).tanh())
    b=z*z/R.pi()**2
    print("1.2",ratio.str(8),c.str(8),(c*(1+b)**2*(1+4*b)/(z*(1-b/2))).str(8))
    assert c*(1+b)**2*(1+4*b)/(z*(1-b/2))<R('.27')
if __name__=="__main__":
    test_gap()
    rtest()
