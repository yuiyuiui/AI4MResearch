"""Scalar estimates on a moving Blaschke product for 32 through 63 sides."""
from shared_bounds import R,N,H,ctx,reg,sign,rad,rho,kern,dk,dual,D
from math import factorial
ctx.prec=164
ctx.threads=1
if not __debug__:raise RuntimeError('assertions required')
gap=R('.46')
def initial():
    rows=[]
    for n in range(32,64):
        h=R(1)/n
        b=reg.binomial(n,100)
        base=sum(b[j]**2*(1-R('25.5')/(n*j+1)**2)/(2*(n*j+1)**3) for j in range(1,len(b)))*n**5
        C=((sign.regular_upper(n)+43000*h**5)/(1-rho)-base)*n
        B=4*h-(1-R(12).sqrt()*R('2.7')*h**R('2.5')/(1-(-8*h).exp())**2).log()
        alpha=2*h/R('1.36').sqrt()
        loss=(2*B).exp()*(1+alpha)/(1-alpha)
        assert C*loss<R('4.41')
        rows.append([C,B,loss,C*loss])
    print("initial",*[max(x.upper() for x in col).str(10) for col in zip(*rows)])
    # Lower bound on e relative to E
    y=6/R('8.5').sqrt()
    def g(k):return 1-(-y).exp()*sum(y**j/factorial(j) for j in range(k))
    v=g(3)-R('25.5')*g(5)/9-4*30*27/R(31**2*32**3)-4*27/R(62**2*63**3)
    assert v>R('.17')
    print('fraction',v.str(9))

def spacing():
    l=R.pi()*gap
    a=b=R(0)
    L=64
    c=[R(0)]*(4*L+1)
    e=[R(0)]*(4*L+1)
    delta=R('1.44')**2
    last=R(0)
    assert N*(l/N).sin()>R('1.44')
    for j in range(D*10):
        s=R(j)/D
        v=s+R(1)/D
        d=kern(s)*s/(2*D*v.sinh()**2)
        a+=d
        b+=d*2*(l.sin()/l)**2*s*s/(s*s+l*l)
        val=R(8)/3*(1-R('.0375')*v)*s**7/(D*v.sinh()**2)
        i=min(j*L//D,4*L)
        c[i]+=val
        e[i]+=val/(v*v+delta)
        if 3*D<=j<4*D:last+=kern(s)/D
    print('diagonal, pair, last',a.str(10),b.str(10),last.str(8))
    assert a>R('8.95') and b>R('6.2') and last>200
    I=lambda k:R(2)**(1-k)*factorial(k)*R(k).zeta()
    A=R(4)/3*(I(5)-R('.0375')*I(6))
    assert A>R('9.22') and 8*I(2)/A<R('1.43')
    for i in range(len(c)-2,-1,-1):
        c[i]+=c[i+1]
        e[i]+=e[i+1]
    rows=[]
    for j in range(4*L):
        t,v=R(j)/L,R(j+1)/L
        # bound t^3/sinh^2(t), sometimes divided by t
        u=(1 if j==0 else (t/t.sinh())**2)
        a=u/c[j+1]
        b=u*R('1.006')/((delta+t*t)*e[j+1]*R('.25'))
        # diagonal-subtracted row kernel per t using coth(z) <= 1/z+z/3
        r=(1/(6*gap**2)+R(1)/6)/R('9.22')
        if j>0:
            r=min(r.upper(),((1/(2*gap*(t/gap).tanh())-v/(2*v.sinh()**2))/(R('9.22')*t)).upper())
        q=max((a+r).upper(),b.upper())
        jac=4*q*v/(v/2).tanh()
        assert 4*a*v/(v/2).tanh()<R(".06")
        assert q<R('.15') and q*v<R('.13') and jac<R('1.16'),(t,q,q*v,jac)
        if j>=L:assert jac<R('.76')
        rows.append([q,q*v,jac])
    print("maxima for r0/t, r0, J, J(>=1)",*[max(x.upper() for x in col).str(8) for col in zip(*rows)],max(x[2].upper() for x in rows[L:]).str(8))
def harmonic():
    for k in range(2,32):
        u,v,q=dk(k)
        J=dual(k) if k<=12 else q/(k*k+13)
        def raw(j,n):return dk(n)[j]/n**2
        def moment(j,n):return k*k*(raw(j,k)-(n-k)*(raw(j,n-1)-raw(j,n+1))-raw(j,2*n-k))
        n=max(32,2*k)
        L=moment(0,n)
        assert L>0 and 2*J/L<(R('.089') if k==2 else R('.055'))**2
        if k<=3:
            s=moment(1,n)/L-R('.39391')
            assert s>(R('.3284') if k==2 else R('.4029'))
            print("harmonic",k,(L/u).str(6),s.str(7),(2*J/L).sqrt().str(7))
    print('modes 2...31 passed')
if __name__=='__main__':
    initial()
    spacing()
    harmonic()
