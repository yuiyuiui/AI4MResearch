"""Spectral input to the n=17 row check."""
from balance_repair import *
from balance_phase import moment
if not __debug__:raise RuntimeError('assertions required')
n=17
h=R(1)/n
top,ma,rem=regular(n)
assert top<R('1.17') and ma<2
init=(-12*h).exp()*(1-R(180).sqrt()*h**R('2.5')/(1-(-12*h).exp())**2)**2
assert init>R('.40')
y=R(15)
for _ in range(5):
    cost=136*y*y+R('.28')*((y+R('.43')*y.sqrt()*R('12.1'))/R('.104'))**2+8*y
    y=(top.upper()+cost*h**5)/(R('.722')-rho)
assert y<R('1.833')**2
w,c,C=avg(n,R('1.833'))
assert w>R('.627') and C>R('.656')
rt=R('4.05')
assert min(rate(k,w).lower() for k in range(2,128))>rt
assert R('10.41')*w*(R(5)/8-4*R('14.69')/(128*130))-R(71)*432/(128*130**3)>rt
gain=rt*n**7*sum(z*z/(n*i+2)**5 for i,z in enumerate(reg.binomial(n,50)) if i)
er=rem.upper()-gain+cost*h**3
for k,r in [(2,'.328'),(15,'.55')]:
    assert moment(1,n,k)/moment(0,n,k)-R('.394')>R(r)
a,b=er*h/C/R('.55'),er*h/C/R('.328')
print('input',*[q.str(9) for q in [y,w,C,a,b]])
assert 0<a<R('2.14') and b<R('3.59')
