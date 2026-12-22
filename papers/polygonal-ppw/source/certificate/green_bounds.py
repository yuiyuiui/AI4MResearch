"""Local certificate for the manuscript. Inputs and intervals as in ab_weights.py."""
from ab_weights import R,ctx,ab,scale,vals,d,gap
from math import comb
import sys
ctx.prec=168
ctx.threads=1
if not __debug__:raise RuntimeError('assertions required')
pi=R.pi()
lam=ab[0]
c0=(pi/lam).sqrt()
eta=1/(2*c0)

def make_sq():
    t=[R(1)]
    for m in range(1,37): t.append(-lam*t[-1]/(4*m*m))
    assert abs(t[-1])<R('1e-38')
    return [sum(t[i]*t[j-i] for i in range(max(0,j-36),min(36,j)+1))*scale**2 for j in range(73)]
V2=make_sq()

def profile(x):
    f,df,_=vals(0,x)
    g,dg,_=vals(1,x)
    c=d*g/f
    dc=(d*dg-c*df)/f
    return scale*(1-x)*f,(c+2*x*dc)**2+(1-gap*x)*c*c

def z_deriv(N):
    bound=R(100)
    for j in range(N):
        x=(R(2*j+1)+R(0,1))/(2*N)
        f,df,ddf=vals(0,x)
        g,dg,ddg=vals(1,x)
        c=d*g/f
        dc=(d*dg-c*df)/f
        ddc=(d*ddg-c*ddf-2*dc*df)/f
        H=c+2*x*dc
        Zx=2*H*(3*dc+2*x*ddc)+2*c*dc*(1-gap*x)-gap*c*c
        ux=scale*(-f+(1-x)*df)
        v=scale*(1-x)*f
        lo=(-Zx+R('16.8')*v*ux).lower()
        if lo<bound:bound=lo
    print('derivative mesh',N,bound)
    assert bound>0

def weight(r):
    b=1-r
    # x(s)=sin(a*s)^2/(a*a*s) from cosine, coefficients s^(2m+1).
    t=[R(1)]
    for m in range(1,39):t.append(-4*lam*t[-1]/((2*m+1)*(2*m+2)))
    assert abs(t[-1])<R('1e-45')
    I=lambda k:sum(v*b**(2*m+2+k)/(2*m+2+k) for m,v in enumerate(t))+R(0,'1e-44')
    c=I(1)/I(2)
    assert 1<c*b<2
    test=sum(a*sum(comb(j,i)**2*r**(2*(j-i))*b**(2*i+2)*(1/R(2*i+2)-c*b/(2*i+3)) for i in range(j+1)) for j,a in enumerate(V2))+R(0,'1e-35')
    assert test>0
    return 2*pi*R('4.2')*test**2/(b*b*(R(1)/2-2*c*b/3+(c*b)**2/4))/R('.405')

def amplitude(r,N):
    w=R(0)
    z=R(0)
    for j in range(N):
        x=r*r*(R(2*j+1)+R(0,1))/(2*N)
        v,Z=profile(x)
        m=(1-x/(r*r))*v*v
        z+=Z*m
        w+=m
    return R('.405')*(1-w*pi*r*r/N)/(pi*r*r*z/N)

def mass(r):
    t=R(1)
    z=t
    for m in range(1,37):
        t*=-lam*r*r/(4*m*m)
        z+=t/(m+1)
    return pi*scale*r*r*(z+R(0,'1e-37'))

def constants(r,eps,N):
    b=weight(r)
    assert b>eps
    c=amplitude(r,N)
    K=-r.log()/profile(r*r)[0]
    I=mass(r)
    a2=1-c*eps
    p=pi*r*r*(2*R(2).log()-1)*profile(r*r)[0]
    for t in [R('.65'),R('.8'),R('.9'),R('.95'),R('.98'),R('.99'),R('.995')]:
        if t<1:
            v=mass(r*t)-((1/a2-1)*pi*r*r*(-2*(1-t*t).log()-t*t)).sqrt()
            if v.lower()>p.lower():p=v
    assert p>0 and I<2*c0
    A=K*(1+eta*I)/(2*p)
    B=eta*(c0/4+K+c0*c0/(4*K))
    m=max(A.upper(),B.upper())*c/a2
    delta=((2*m*eps).exp()-1)/lam
    which=min(range(10),key=lambda i:abs(float(r)-[.45,.53,.6,.65,.7,.75,.8,.85,.9,.95][i]))
    assert c<R(['.29','.23','.2','.185','.175','.17','.165','.165','.165','.17'][which])
    assert m<R(['1.12','.39','.21','.155','.138','.135','.125','.125','.125','.125'][which])
    print('radius',r,'eps',eps,'gate',b,'amplitude',c,'p',p,'log/eps',m,'delta',delta)

if __name__=='__main__':
    N=int(sys.argv[2])
    z_deriv(2*N)
    for r,e in [('.45','.225'),('.53','.11'),('.6','.047'),('.65','.021'),('.7','.0084'),('.75','.0028'),('.8','.0007'),('.85','.00012'),('.9','.00001'),('.95','.00000014')]:
        constants(R(r),R(e),N)
