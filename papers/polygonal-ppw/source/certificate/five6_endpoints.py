"""Explicit endpoint bounds for the full angular moment comparison."""
from five18_regular import *
if not __debug__:raise RuntimeError("assertions required")
bt.regular(5)
r=(-R('5.6')).exp()
U=(1-r*r)*ab.vals(0,r*r)[0]/(R(2).sqrt()*ab.u)
print("U, G/r",U.str(10),(ab.d*ab.vals(1,r*r)[0]/ab.vals(0,r*r)[0]).str(10))
assert 5/(R(2).sqrt()*ab.u)<6 and ab.d<2
assert 3<5*U and 5*U<6 and 6*r<R('.023')
for i,Z in enumerate([hc.U,hc.V]):
    jac=R(2).sqrt()*Z.sup
    cap=sum(abs(c)*r**(j-4) for k,p in Z.f.items() if k!=i for j,c in enumerate(p.coeffs()) if not c.is_zero())/U
    print(i,jac.str(10),cap.str(10))
    assert jac<[R('1.976'),R('2.874')][i]
    assert cap<3

