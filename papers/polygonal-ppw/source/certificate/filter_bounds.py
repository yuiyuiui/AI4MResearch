"""Disk moments, reduced Green coefficients, regular-mode scalar integrals."""
from short_radial import R, ab, mu, coeff, raw
from flint import ctx
from math import factorial as fac
ctx.prec=164
ctx.threads=1
if not __debug__: raise RuntimeError('need assertions')
hmax=R(1)/64
def disc(i,k,h):
    q=(-24*h).exp()
    return q**(k+i+1)*(sum(c*q**j/(k+i+j+1) for j,c in enumerate(coeff[i]))+R(0,'1e-34'))/raw(i,0)/ab[i]
def dual(k):
    z=[R(1)]
    for j in range(1,37): z.append(-ab[0]*z[-1]/(4*j*j))
    v=R(0)
    for j,c in enumerate(z):
        a=2*j+k+2
        for m,d in enumerate(z):
            b=2*m+k+2
            v+=c*d/((a+b)*(a+k)*(b+k))
    return (4*v+R(0,'1e-34'))/raw(0,k)
def lower(z):
    x=3*z/(1-z)
    return R('.67')*(1+x)*(-x).exp()
def filt():
    best=R(0)
    b=R('.005')
    for k in range(2,19):
        d=dual(k)
        theta=disc(1,k,hmax)/disc(0,k,hmax)
        slope=2*disc(0,k,hmax)*(k+1)**3/((-24*hmax*(k+1)).exp()*(1+24*hmax*(k+1)+(24*hmax*(k+1))**2/2))
        w=R(0)
        for n in range(64,256):
            h=R(1)/n
            z=k*h
            v=(1-4*z/3)**2
            frac=disc(0,k,h)/mu(0,k)
            a=(v*d-b*lower(z)*(1-frac))/frac
            w=max(w,a.upper())
        print(k,d.str(8),theta.str(8),slope.str(8),w.str(8),flush=True)
        if k>2:
            best=max(best,w)
            assert w<R('.054') and theta>R('.749')
        else:
            assert theta>R('.684') and slope>R('.714') and w<R('.079')
    print('max a',best.str(9))
    m=R(0)
    for j in range(750):
        l=R(j)/1000
        r=l+R('.001')
        k=max(R(19),64*l)
        c=R('1.25')/((k+1)**2-6)*(1-4*l/3)**2/lower(r)
        m=max(m,c.upper())
    print('max b above k18',m.str(10))
    assert m<b
def modes():
    D=1024
    a=1-hmax
    V=M=N=R(0)
    for j in range(1,D*12):
        t=R(j)/D
        r=R(j+1)/D
        def B(k):
            c=2 if k==1 else 1+2*hmax
            return R('1.42')*c/4*(r*r/a+r/(k*a*a)+2*hmax*r/a)*(-a*k*t).exp()
        f=R('.27')*r if j<D else R('.16')
        p=8*f/(t/2).tanh()*(B(1)**2+B(2)**2/(1-(-2*a*t).exp()))
        e=1-(-t).exp()
        V+=p/e**R('.125')/D
        M+=2*r**2*e.log()**2*f/t.tanh()/D
        N+=r**4*e.log()**4/e**R('.125')/D
    print('mode, angular, nonlinear',V.str(10),M.str(10),N.str(10))
    assert V+R('.001')<R('2.24') and M+R('.001')<R('.185') and N+R('.001')<R('.069')
if __name__=='__main__':
    filt()
    modes()
