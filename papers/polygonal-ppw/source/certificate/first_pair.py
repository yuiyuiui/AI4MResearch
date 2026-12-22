"""First pair contribution to the regular dipole corrector, n=17."""
from balance_trials import *
from disk_forms import spin,energy,integral,product,scale,add
if not __debug__:raise RuntimeError('assertions required')
n=17
a=row(n)
z=hc.V
f=spin({k:p for k,p in z.f.items() if abs(k-1)==n},-1)
q=scale(f,z.Q.mid()*n**4)
x=scale(add(q,{-k:v for k,v in q.items()}),R(1)/2)
low=(n*integral(product(x,x))).sqrt()-a[11]*n/(n-1)
high=a[15]
print('pair and total',low.str(10),high.str(10),flush=True)
assert low>0 and low<high
print('tail ratio', (1-(low/high)**2).sqrt().str(10))
assert low>R('.915') and high<R('1.018')
assert R('.269')+R('.084')*(1-(R('.915')/R('1.018'))**2)<R('.286')
