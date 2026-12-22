"""Interval test for the scaled dual for one missing positive turn."""
import sys, math
from contextlib import redirect_stdout
from io import StringIO
with redirect_stdout(StringIO()):
    import regular_check as reg
import short_radial as rad
from flint import arb as R, ctx
from functools import lru_cache

if not __debug__: raise RuntimeError('assertions required')
ctx.prec=164
ctx.threads=1
rho=reg.B/reg.A

def check_moments():
    tmin=R(1)
    C=R('8.5')
    for l in range(3,51):
        k=l-1
        t=sum((-1)**i*math.comb(4,i)*rad.mu(0,k+i) for i in range(5))
        u=rad.mu(1,k)-rho*rad.mu(0,k)-R('1.25')*t
        u*=2*l**3/(1-rho)
        y=2*l/C.sqrt()
        g=lambda m:1-(-y).exp()*sum(y**j/math.factorial(j) for j in range(m))
        v=g(3)-3*C*g(5)/(l*l)
        tmin=min(tmin,(u-v).lower())
    print('radial test min',tmin.str(12))
    assert tmin>0 and rad.mu(1,2)/rad.mu(0,2)>R('.722')

def regular_upper(n):
    reg.P = 56 if n<=28 else 30
    c=reg.binomial(n,reg.P)
    m0=sum(c[m]**2*reg.moment(0,n*m) for m in range(1,reg.P+1))
    m1=sum(c[m]**2*reg.moment(1,n*m) for m in range(1,reg.P+1))
    tail=R(1)/(reg.P**2*n**5)
    sq=reg.residual(n,1,c)-m1**2
    gap=reg.B+m1-(1+R(6)/n**2)**2/49
    assert gap>0 and sq>0
    val=n**5*(m1+tail+sq/gap-rho*m0)
    reg.gram.cache_clear()
    assert 0<val<R('1.30'),(n,val)
    return val

def base(n):
    h=R(1)/n
    return 2*sum((1-R('25.5')*h*h/(j+h)**2)/((j+h)**3*j**2) for j in range(1,60))

def moment(t,h):
    a=1-h
    return 4*(-2*a*t).exp().polylog(2)/(a*a)

def logbound(t):
    z=(-t).exp()
    return ((1+z)/(1-z)).log()
def caps(t,h):
    a=1-h
    u=a*t
    return 2*logbound(t), 4*R(2).sqrt()/a*(logbound(u)/2+(R.pi()*u).sqrt()*(-u).exp()+R.pi()/2*u.sqrt().erfc())

def weight(t,h):
    v=1-R('8.5')*(h*t)**2
    assert v<0 or v>0
    return 0 if v<0 else v*(-2*h*t).exp()

def choice(h,s0,ds,low,u,v):
    h,s0,ds,low,u,v=map(float,(h,s0,ds,low,u,v))
    best=-1e30
    out=None
    for j in range(11):
        k=j*.1
        z=2*h*(u+k*v)
        if z>=.999999: break
        c3=6*((1-z)*math.log1p(-z)+z-z*z/2)/z**3 if z>.01 else 1.01
        b=s0+k*k*ds
        cost=u*(b+k*math.sqrt(b*ds))+k*k*(u+k*v)*ds
        val=(2*k-k*k)*low-2/3*c3*cost
        if val>best:
            best=val
            out=j
    return out

def bonus(t,s,L,N):
    h=R(1)/L
    f=R(1)/N
    S=moment(t,0)
    ds=moment(t,h)-S
    low=N*(moment(s,f)-moment(s,0))
    U,V=caps(t,h)
    j=choice(h,S,ds,low,U,V)
    if j is None: return -N*S
    k=R(j)/10
    z=2*h*(U+k*V)
    assert 0<z<1
    c3=6*((1-z)*(1-z).log()+z-z*z/2)/z**3
    B=S+k*k*ds
    cub=U*(B+k*(B*ds).sqrt())+k*k*(U+k*V)*ds
    value=(2*k-k*k)*low-R(2)/3*c3*cub
    return value*weight(s,h) if value>0 else value*weight(t,f)

def grouped(L,N,D):
    # Grid steps 1/D, 4/D and 16/D.
    out= -R(14)*N/(3*D**3)-R('8.02')*N*(-24*R(1)).exp()*(72+6+R('.25'))
    for start,end,step in [(1,2*D,1),(2*D,6*D,4),(6*D,12*D,16)]:
        for j in range(start,end,step):
            t=R(j)/D
            s=R(j+step)/D
            b=bonus(t,s,L,N)
            out+=2*(s**3-t**3)*b/3
    return out

def test(L,N,D):
    out=grouped(L,N,D)
    minimum=R(10)**30
    for n in range(L,N+1):
        value=regular_upper(n)
        margin=((base(n)+out/n)*(1-rho)-value)*n**5-43000
        if not margin>0: print('gap',n,margin.str(9),flush=True)
        minimum=min(minimum,margin.lower())
    print(L,N,D,'bonus',out.str(10),'min-margin',minimum.str(10),flush=True)
    return minimum

if __name__=='__main__':
    check_moments()
    for block in sys.argv[2:]:
        r=test(*map(int,block.split(',')))
        assert r>0

