"""Sixth power excess on the diagonal log source by decreasing ratios."""
from adjoint_mass import *
from shared_phase import reg
if not __debug__:raise RuntimeError('assertions required')
ctx.prec=164
def excess(n,b):
    b=R(b)
    h=R(1)/n
    assert R('.35')*(7-4*h-R('.7')*b-1-R('.35'))>(2*h/R('.35'))**2
    assert (R('.35')*n).sinh()**2>4/R(".35")**2
    def f(t):
        return (1-(-b*t).exp()*sum((b*t)**j/factorial(j) for j in range(6)))/b**6 if t>0 else R(0)
    def e(t):
        z=(-2*t).exp()
        return 2*t*z/(1-z)-(1-z).log()
    F=512
    T=12*F
    P=4*reg.A
    k=f(24*h)/P
    p=partial(24*h)[1]
    u=v=R(0)
    for i in range(T-1,-1,-1):
        a=R(i)/F
        c=R(i+1)/F
        d=partial(2*h*a)[1]
        k=min(k.lower(),(f(2*h*a)/p).lower())
        u+=k*d*e(c)/F
        if i:v+=p*e(a)/F
        else:v+=p*c*(2-c.log())
        p=d
    print(n,'sixth excess',*[x.str(8) for x in [u,v,4*u/v]],flush=True)
    return 4*u/v
if __name__=='__main__':
    assert excess(7,'3.68')>R('.00053')

