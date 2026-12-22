"""Finite enclosures in the manuscript. Arb 164 bits."""
from core_bounds import reg,sign,R,rad,ctx,rho,D
from six_check import dual,dk
ctx.prec=164
ctx.threads=1
if not __debug__:raise RuntimeError('assertions required')
N=32
H=R(1)/N
def initial():
    def stats(n):
        h=R(1)/n
        val=sign.regular_upper(n)
        b=reg.binomial(n,100)
        base=sum(b[j]**2*(1-R('25.5')/(n*j+1)**2)/(2*(n*j+1)**3) for j in range(1,len(b)))*n**5
        C=((val+43000*h**5)/(1-rho)-base)*n
        B=4*h-(1-R(12).sqrt()*R('2.7')*h**R('2.5')/(1-(-8*h).exp())**2).log()
        alpha=2*h/R('1.36').sqrt()
        loss=(2*B).exp()*(1+alpha)/(1-alpha)
        return C,B,loss,C*loss
    print("initial",*[max(x.upper() for x in col).str(10) for col in zip(*(stats(n) for n in range(N,64)))])
def kern(s):
    return R(8)/3*s**4*(-R('1.2')*H*s).exp()*(1-R('3.4')*(H*s)**2)
def spacing():
    points=[R(i)/20 for i in range(0,81)]
    d0=R('.46')
    l=R.pi()*d0
    a=b=R(0)
    c=[R(0)]*len(points)
    for j in range(D*10):
        s=R(j)/D
        v=s+R(1)/D
        d=kern(s)*s/(2*D*v.sinh()**2)
        a+=d
        b+=d*2*(l.sin()/l)**2*s*s/(s*s+l*l)
        if j*20//D<len(points):c[j*20//D]+=2*d
        else:c[-1]+=2*d
    for i in range(len(c)-2,-1,-1):c[i]+=c[i+1]
    print("diagonal spacing cost",a.str(8),b.str(8),(2*a*b/(2*a+b)).str(8))
    print("small", (1/c[20]).str(9))
    for i in [20,24,30,40,60,79]:
        t=points[i]
        r=t/t.sinh()**2/c[i+1]
        B=t*t/R.pi()**2
        r0=max((r+1/(2*d0*a*(t/d0).tanh())).upper(),(r/R('.25')).upper())
        print('s',t.str(5),r.str(8),r0.str(8),(r0*(1+B)**2*(1+B/d0**2)/(t*(1-B/(1+2*d0)))).str(8))
    print('max',max((t/t.sinh()**2/c[i+1]).upper() for i,t in enumerate(points[:-1]) if i>=20).str(8))
def harmonic():
    for k in range(2,17):
        u,v,q=dk(k)
        J=dual(k) if k<=12 else q/(k*k+13)
        def raw(j,n):return dk(n)[j]/n**2
        def moment(j,n):return k*k*(raw(j,k)-(n-k)*(raw(j,n-1)-raw(j,n+1))-raw(j,2*n-k))
        L=moment(0,N)
        print('harmonic',k,(L/u).str(6),(moment(1,N)/L-rho).str(7),(2*J/L).sqrt().str(6))
if __name__=='__main__':
    initial()
    spacing()
    harmonic()
