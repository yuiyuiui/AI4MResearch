"""Upper-bound two positive integrals on [1/1024,16] for the manuscript."""
from flint import arb as R,ctx
from sys import argv
ctx.prec=144
ctx.threads=1
if not __debug__:raise RuntimeError("assertions required")
a=R(127)/128
def check(N):
    s1=s2=R(0)
    for i in range(N//1024,16*N):
        l=R(i)/N
        r=R(i+1)/N
        z=(-l).exp()
        L=((1+z)/(1-z)).log()
        U=2*L
        V=4*R(2).sqrt()/a*(L/2+((R.pi()*r).sqrt()+R.pi()/2)*z)
        S=4/a**2*(z*z+z**4/4+R('.4')*z**6)
        w=2*r**2*S/N/a**3
        s1+=w*U
        s2+=w*(U+V)**2
    print(N,s1,s2)
    assert s1<R('3.04') and s2<239
check(int(argv[1]))
