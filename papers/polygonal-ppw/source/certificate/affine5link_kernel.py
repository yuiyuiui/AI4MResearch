"""One-sided data used in the displacement test."""
from pentspec_cover import R, kernels, sources
q=sources()[0]
for row,s,t in zip(q,('36.19413','4.2059','5.88336'),('36.195','4.206','5.884')):
    print('Q bounds',row[0].str(9),row[1].str(9))
    assert row[0]>R(s) and row[1]<R(t)
data=[r[-2:] for r in kernels()]
for t,lo in [('.4','2.49'),('.45','2.35'),('.5','2.23'),('.55','2.12'),('.6','2.02'),('.65','1.94'),('.74','1.80'),('1','1.497')]:
    lower=sum(w*x/(x+R(t)) for x,w in data)
    print('I',t,lower.str(9))
    assert lower>R(lo)
print('PASS')
