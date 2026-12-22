"""Compute the small remaining five-vertex gap with rational bounds."""
from fractions import Fraction as R
from math import isqrt
def show(k,q):
    w=10**15
    a=int(q*w)
    assert 0<q and R(a,w)<=q<R(a+1,w)
    print(k,a,a+1,'/10^15')
def sqrt_above(q):
    s=10**20
    t=isqrt(q.numerator*s*s//q.denominator)
    assert R(t*t,s*s)<=q<R((t+1)**2,s*s)
    return R(t+1,s)
h=R(1,5)
q=R('.396')
low=R('.393')
A=R('.1729')
G=R('5.484')**2+R('.208')*(6*R('.716'))**2*R('.78')
dis=G*h**7
H=h**2*sqrt_above(h)
v0=R('.423')*R('1.339')*H
a=v0/R('.104')
b=v0*R('.552')
w=26*q*q/(8*R('1.07'))
tau=q*(1+R('.110')+max(0,q*R('.1738')*R('14.69')-1)-low*A*R('5.78'))
loss=2*(R('.0682')-R(1,26))*(q*tau+w)
assert a<R('.097424') and b<R('.005593') and loss<R('.035123')
base=low*(A*(1-q*q)-(1-low)*R('.070'))-q*q/8
area=q*tau/26+(q*tau+w)*R('.174')*dis
pivot=b*b/R('.1039')
dip=loss*a*a
net=base-area-pivot-dip
for k in ('base','area','pivot','dip','net'):
    show(k,globals()[k])
assert net>R('.015923043373')
show('slack',net-R('.015923'))
fee=q*sqrt_above(R('.416'))*h*(R('.119')+R('6.20')*h*h)
cross=q*q*R('1.36')*R('.393')*H
assert fee<R('.018748') and cross<R('.0015')
for k in ('fee','cross'):
    show(k,globals()[k])
