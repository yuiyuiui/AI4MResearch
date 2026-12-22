"""A signed bound for q M (epsilon_g-epsilon_f)/(h^5 E) at n=5.

See the corresponding derivation in the paper. Inputs use the trial convention and error certificates
in the output of five18_norm2.py. No E or phase integration is performed here.
"""
from flint import arb as R, arb_poly as Poly, ctx
from disk_forms import Vector
from functools import lru_cache
from pathlib import Path
import json
if not __debug__:
    raise RuntimeError("Assertions are required")
ctx.prec = 320
ctx.threads = 1
n = 5
h = R(1)/n
eps = R('.000105124'), R('.000380561')
q, M = R('.396'), R('.1738')
a0,b0 = R('.052'),R('.033')
# (222) with the disk root lower bound, and the output of five18_norm2.py.
assert 1/R('5.78318') + R('2.62')*h**5 < M
assert R('.068603')/R('.173346') < q

def read_modes():
    data = json.loads(Path('five18.json').read_text(), parse_float=R)
    assert data['n'] == 5
    for i,name in enumerate('uv'):
        c = data[name]
        assert len(c) == 37
        yield Vector(n,i,c,True)

def numerator(z,i):
    """Y_i(t) = x P_i(x)/(1+x^5) for x=r^2."""
    p = [z.f[n*k+i]*k for k in range(-18,19)]
    d = sum((u*u for u in p), Poly([]))
    e = sum((u*v for u,v in zip(p,p[1:])), Poly([]))
    y = d + d.left_shift(10) - 2*e.left_shift(5)
    assert y[0].is_zero()
    assert all(c.is_zero() for c in y.coeffs()[1::2])
    y = Poly(y.coeffs()[2::2])
    # Direct checks keep the carrier, signs and zero harmonic visible.
    for j in (1,9,19,29,31,32):
        x=R(j)/32
        r=x.sqrt()
        v = [R((k-i)//n)*u(r) for k,u in sorted(z.f.items())]
        val = sum(a*a for a in v) - 2*r**5/(1+x**5)*sum(a*b for a,b in zip(v,v[1:]))
        assert (x*y(x)/(1+x**5)-val).contains(0)
        assert val.rad()<R('1e-45')
    return y

def run(N=4096):
    assert N%128==0
    y0,y1=[numerator(z,i) for i,z in enumerate(read_modes())]
    s0,s1=R('.0125'),R('.0185')
    f,g=y1-y0,s0*y0+s1*y1
    @lru_cache(None)
    def shift(j):
        x=Poly([R(j)/64,1])
        return f(x),g(x)
    C=q*M*n**6
    pen=C*8*h*((eps[0]**2)/s0+(eps[1]/(1-h))**2*(1+1/s1))
    upper,lower=[],[]
    for j in range(N):
        k=(128*j+N)//(2*N)
        u,v=shift(k)
        x=R(j).union(R(j+1))/N
        t=x-R(k)/64
        a,b=u(t),v(t)
        y=(max(a.upper(),R(0))+b.upper())*C*10/N
        assert y>=0 and y.is_finite()
        upper.append((y/(1+(R(j)/N)**5)).upper())
        if j < 7*N//8:
            lower.append((y/(1-(R(j+1)/N)**5)).upper())
    print('precision',ctx.prec,'cells',N,'penalty for a=a0',(pen*a0).str(11))
    def pair(k):
        i=k*N//128
        A=(pen+sum(upper[i:]))*a0
        B=sum(lower[:i])*b0
        return A,B
    print('cut /128, coefficients of a/.052 and b/.033, sum')
    for k in (72,80,88,90,92,94,95,96,98,100,104,108,112):
        A,B=pair(k)
        assert A>0 and B>0
        print(k,A.str(12),B.str(12),(A+B).str(12))
    A,B=pair(95)
    assert A<R('.00839') and B<R('.04722')
    assert A+B<R('.05561')

if __name__=='__main__':
    run()
