"""Rational checks of the starting trial, shape constants and three branches of E.2."""
from fractions import Fraction as F
if not __debug__:
    raise RuntimeError("Assertions required")
L0=F("1.671372")
U0=F("1.671373")
cap=F(".0123")
assert F(27,16)<(F("1.68")-F(3,8))**2
assert (U0+cap)**6<F(729,32)
assert F(".866026")**2>F(3,4)
q=(2*U0-3)/3
q0=F(".114")
assert (2*L0-3)/3>q0
assert (F("1.40989")*(q+F(1,2)))**2 < F(3,4)
assert F(".457")==3*(1+q0)/6-F(".10")
for spec in [(".875","4.33",".310",".00130",".0096"),
             (".90","5.5",".301",".00662",".0231"),
             (".91","6.1",".299",".00123",".0436")]:
    y,l,k,d1,d2=map(F,spec)
    s=F("1.40989")*l-F(".866026")
    v=1/y**2
    L=2*y+v
    delta=v-y
    B=2/y+y*y-3
    a=s*s-2*((l-(1+k)/2)**2+(3*k/2)**2)
    b=F(".614")*L-l*delta
    assert s>0 and a>d1 and b>d2
    if y==F(".875"):
        assert (3*(1+q0)*B+(q0-2*k)*delta**2)/6==F(2978293,230496000)>cap
    if y==F(".9"):
        assert delta**2/B<F("3.5")
    print("Equal short sides",y,"squared slack",a,"endpoint slack",b)
assert 3*(1+q0)-(F(".62")-q0)*F("3.5")>F(".6")
for v in [F(1),F("1.5")]:
    assert F(".70")*v*v+F("2.60")/v<2*L0
assert F("1.10")*F("3.37")<2*L0+F(".40")*(v*v-1/v)

