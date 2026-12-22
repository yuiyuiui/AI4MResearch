"""Outward enclosures for integrated kernels in the manuscript. Single thread, positive endpoints."""
from flint import arb as R,ctx
ctx.prec=128
if not __debug__: raise RuntimeError("assertions required")
for N in [512,1024]:
    diag=off=denom=num=R(0)
    for j in range(6*N):
        a=R(j)/N
        b=R(j+1)/N
        v=R("1.32")*a**5/b.sinh()**2/N
        diag+=v
        off+=v*R("0.999")*8/R.pi()**2*(a*a/(a*a+R.pi()**2/4))
        if b<=R("2.25"):
            x=b**2/R.pi()**2
            denom+=R("2.64")*a**5*(1-x/2)/((1+x)**2*(1+4*x))/N
            num+=R("2.64")*b**4/(9*(2*b).tanh())/N
    print(N,diag,off,denom,num,(1+num.sqrt())**2/denom)
    assert diag>9 and off>5
    assert (1+num.sqrt())**2/denom < R(".8")
