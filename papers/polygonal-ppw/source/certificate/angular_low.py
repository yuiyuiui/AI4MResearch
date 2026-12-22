"""Finite scalar bounds for the angular low-mode filter of the manuscript."""
from short_radial import R,mu,ab
from math import factorial
if not __debug__:raise RuntimeError("assertions required")
def gamma3(s):
    return 1-(-s).exp()*(1+s+s*s/2)
def bessel(n,x):
    terms=[R(1)]
    for j in range(1,24):
        terms.append(-terms[-1]*x/(4*j*(n+j)))
    return sum(terms)
assert bessel(2,R(26))>0 and bessel(3,R(40))>0
assert mu(1,1)>R('.0226')
for k in range(2,19):
    ratio=mu(1,k)/mu(0,k)
    g=2*(k+1)**3*mu(0,k)
    lost=gamma3(R('.13')*(k+1))/g
    bound=2/((max(40,k*k+9) if k>=3 else 26)*(1-lost))
    if k<4:
        assert ratio>(R('.722') if k==2 else R('.796'))
        assert g>(R('.740') if k==2 else R('.819'))
        assert lost<(R('.011') if k==2 else R('.020'))
    assert bound<(R('.078') if k==2 else R('.054'))
    print('order',k,'ratio',ratio,'slope',g,'loss',lost,'coefficient',bound)
for l,r in [('0','.15'),('.15','.4'),('.4','.6'),('.6','.68'),('.68','.72'),('.72','.75')]:
    x=R(l)
    y=4*R(r)/(1-R(r))
    b=(1-4*x/3)**2
    d=max(R(19),256*x)
    lower=R('.85')*(1+y)*(-y).exp()
    c=2*b/d**2/lower
    print('range',l,r,'coefficient',c)
    assert c<R('.008')
