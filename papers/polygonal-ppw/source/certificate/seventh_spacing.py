"""Spacing threshold in the seven-sided row from (194)."""
from frob_phase import R,ctx,PI
import ab_weights as ab
if not __debug__:raise RuntimeError
ctx.threads=1
n=7
h=R(1)/n
S=1024
P=K=R(0)
gaps=list(map(R,['.40','.42','.44','.46','.48','.50','.52']))
def d(g):return (PI*g/n).sin()**2
zs=[d(g) for g in gaps]
I=[R(0)]*len(gaps)
for i in range(12*S):
    t=R(i)/S
    u=R(i+1)/S
    x=(h*t).sinh()**2
    y=(-2*h*t).exp()
    lower=((1-y)*ab.vals(0,y)[0]/ab.u*n)**2/2*(-2*h*u).exp()
    if i:
        assert lower>0
        f=K*n*(2*h*t).sinh()/(4*u.sinh()**2*S)
        for k,z in enumerate(zs):I[k]+=f*x/(x+z)
    else:lower=R(0)
    K+=16*(P+lower/(2*S))/S
    P+=lower/S
top=R(0)
for i in range(S):
    a=R(i)/S
    b=R(i+1)/S
    B=n*R('.17912')/(R('.64234')*(R('.50')-R('.061')*b)+R('.08167'))
    var=B*(1-a)/R('6.676')
    assert var<R(35)/72
    lam=(1-(var*5/14).sqrt())**(-2)
    top=max(top,(lam*b*B).upper())
print('upper cost',top.str(9))
for g,z,I0 in zip(gaps,zs,I):
    F=2*((PI*g).sin()/n)**2*I0/z
    if g.contains(R('.48')):assert F>top
    print(g.str(3),F.str(8),F>top)

