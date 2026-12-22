"""Single-radius test with a floating selection and certified Arb inequalities."""
from sign_certificate import reg,rad,rho,R,ctx
from math import comb
from functools import lru_cache
if not __debug__:raise RuntimeError('assertions required')
ctx.prec=164
ctx.threads=1

def lower(n,t,c,k,E):
    h=R(1)/n
    a=1-h
    def S(b,x):
        y=(-2*b*t).exp()
        assert y<R('.09')
        return 4*sum(y**j/(b*j+x/2)**2 for j in range(1,33))+R(0,'1e-31')
    def D(x):return S(a,x)-S(1,x)
    G=20
    p0=S(1,0)-S(1,G)
    q0=p0-S(1,G)+S(1,2*G)
    p1=D(0)-D(E)
    q1=p1-D(E)+D(2*E)
    assert 0<q0 and 0<q1
    U=2*((1+(-t).exp())/(1-(-t).exp())).log()-4*(-t).exp()/(G+1)
    V=R(0)
    N=1536
    for j in range(N):
        s=t+(R(6*j)/N)**2
        gamma=(1/((2*a*s).exp()-1)-1/((2*s).exp()-1)).sqrt()
        V+=(1-(-E*(R(6*(j+1))/N)**2).exp())*gamma
    V=V*8*R(n).sqrt()*6/N+R('1e-10')
    Q=c*c*q0+k*k*q1
    v=2*h*(c*U+k*V)
    assert 0<v<1
    T=6*((1-v)*(1-v).log()+v-v*v/2)/v**3
    cubic=c*U*(Q+k*(Q*q1).sqrt())+k*k*(c*U+k*V)*q1
    return 2*(c*p0+k*p1)-Q-R(2)/3*h*T*cubic

@lru_cache(None)
def dual(k):
    f=reg.series(0,reg.roots[0])
    q=[sum((-1)**j*comb(2,j)*f[i-j] for j in range(3) if 0<=i-j<len(f)) for i in range(len(f)+2)]
    return 2*reg.A/reg.integral(0,0)*sum(a*b/((2*k+4+2*i+2*j)*(2*k+2+2*i)*(2*k+2+2*j)) for i,a in enumerate(q) for j,b in enumerate(q))+R('1e-30')

@lru_cache(None)
def dk(k):
    u=rad.mu(0,k)
    v=rad.mu(1,k)
    d=sum((-1)**i*comb(4,i)*rad.mu(0,k+i) for i in range(5))
    return u,v,d
def rhs(n):
    reg.P=56
    c=reg.binomial(n,reg.P)
    m0=sum(c[m]**2*reg.moment(0,n*m) for m in range(1,reg.P+1))
    m1=sum(c[m]**2*reg.moment(1,n*m) for m in range(1,reg.P+1))
    tail=R(2)*(R(4)/n).exp()*R(reg.P)**(-4+R(4)/n)/((4-R(4)/n)*n**5)
    sq=reg.residual(n,1,c)-m1**2
    reg.gram.cache_clear()
    gap=reg.B+m1-(1+R(6)/n**2)**2/49
    assert gap>0 and sq>0
    return n**5*(m1+tail+sq/gap-rho*m0)
def comparison(n,t,x,reserve):
    zz=R(10)**20
    for j in range(3,100):
        u,v,d=dk(j)
        ll=max(26,j*j+13)
        if j<=12:d=dual(j)*ll
        f=v-(rho+x)*u-2*d/(ll*reserve)
        z=n**3*f*(2*t*j/n).exp()
        if z.lower()<zz:zz=z.lower();best=j
    assert zz<20
    return zz,best


def sharp(n):
    import hessian_check as hc
    from contextlib import redirect_stdout
    from io import StringIO
    with redirect_stdout(StringIO()):
        if n<=12:hc.startcheck(f'trial_{n}_9_9.json',512,240)
        else:hc.startcheck(f'trial_{n}_7_9.json',360,240)
    assert hc.n==n
    a=(hc.V.Q-rho*hc.U.Q).upper()*n**5
    ctx.prec=164
    return a


def simple(n,t,w,g,NX):
    H=R(1)/(R(n)**5).sqrt()
    arr=[]
    for m in [27,32,36,40,44,47,50,54,58,62,67,73,81,90,100,120,150]:
        r=R(m)/1000
        for l in [-20,-10,-5,-3,-2,-1,0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20]:
            u=R(l)/100
            z,j=comparison(n,t,u,r)
            if z>0:arr.append((u,r,z*w))
    mu2=rad.mu(0,2)
    X=R(7)/2
    Y=R(11)
    lb=R(1)
    worst=None
    import numpy as np
    A,B,C=[np.array([float(row[i]) for row in arr]) for i in range(3)]
    for i in range(NX):
        D=(i+1)*X/NX
        d0=i*X/NX
        if d0*d0>12:continue
        js=np.arange(0,NX)
        ym=float(Y)*((js+1)/NX)
        step=A[:,None] * np.where(A[:,None]>=0,float(d0)**2,float(D)**2)+C[:,None]-B[:,None]*ym[None,:]**2
        idx=step.argmax(axis=0)
        for j in range(NX):
            Z=(j+1)*Y/NX
            z0=j*Y/NX
            if d0*d0+R('.1045')*z0*z0>12:continue
            u,r,b=arr[idx[j]]
            N=1+R('1.10')*H*Z+R('1.64')*(H*Z)**2
            e=R('13.5')*D**2+R('11.3')*D*Z+R('1.28')*Z**2
            a=(2-rho*N)*R('.1045')-reg.B-R('2.6')*H*D-r
            s=b+min((u*d0**2).lower(),(u*D**2).lower())+min((a*z0**2).lower(),(a*Z**2).lower())-3*H*D**2*Z
            s-=rho*(N-1)*D**2+R('.107')*H**2*e**2+g*(1+12*H**2/reg.A)*N
            p2=H*(g*(1+12*H**2/reg.A)+rho*min(R(12),(D**2+R(".174")*Z**2).upper())+R('.214')*H**2*((D**2+R('.84')*D*Z)/R('.104'))**2)/R('.0227')
            l=R('.722')-rho-u-2*dual(2)/(mu2*r)
            s-=p2**2*(b/w/n**3*(-4*t/n).exp()-mu2*l).abs_upper()
            if s.lower()<lb:
                lb=s.lower()
                worst=[i,j,float(u),float(r)]
    print(n, 'lower',w.str(8),'regular',g.str(8),'margin',lb.str(8),worst,flush=True)
    return lb

if __name__=='__main__':
    import sys,flint,numpy
    print(sys.version.split()[0],flint.__version__,numpy.__version__,ctx.prec,ctx.threads)
    assert reg.value(2,R(26))>0 and rad.mu(1,1)>R('.0227')
    assert rad.mu(1,2)>R('.722')*rad.mu(0,2)
    assert reg.integral(0,0)>R('.2')
    assert reg.A*rho*(1-rho)/30<R('.55')**2*reg.B**2
    assert R('1.161')/(reg.A*rho)**2<251
    assert reg.A*9**5*((R('.276')*251/9**5).exp()-1)<12
    assert reg.A-(rho+R('1.161')/reg.A/9**5)*(reg.A+R(12)/9**5)>R('.1045')
    assert (1-rho)*(reg.A+R(12)/9**5)<R('.107')
    for k in range(2,5):assert rad.mu(0,k)*2*(k+1)**3>R('.74')
    for j in range(4096):
        x,y=R(j)/4096,R(j+1)/4096
        q=2*(1-x)**2*(1+4*y+y*y-(1-y)**4*(1+8*x))/R('.74')
        assert q<R('2.25')
    for n in range(9,22):
        t=R('1.4') if n==9 else R('1.475')
        f=lower(n,t,R('.90'),R('.72') if n<=15 else R('.81'),5)
        g=sharp(n) if n<=13 else rhs(n)
        assert f>0 and 0<g<R('1.161')
        assert simple(n,t,f,g,80)>R('.003')

