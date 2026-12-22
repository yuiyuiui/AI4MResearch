"""Independent exact checks of all §2.2 bracket and sign inputs."""
from fractions import Fraction as Q
def check(i,t,positive):
    c=s=Q(1)
    for j in range(1,35):
        c=-c*t/(4*j*(i+j))
        s+=c
    q=t/(4*35*(35+i))
    assert 0<q<Q(1,80)
    e=abs(c)*q/(1-q)
    assert e<Q(1,10**36)
    signed=s if positive else -s
    assert signed>e
    print(i,str(t),'+' if positive else '-', 'lower scaled magnitude',int((signed-e)*10**30),'/10^30')
for m,a in enumerate(('5.78318596294678452117','14.68197064212389325721')):
    check(m,Q(a),True)
    check(m,Q(a)+Q(1,10**20),False)
for i,t,p in [(2,25,True),(0,30,False),(1,49,False),(4,49,True)]:
    check(i,Q(t),p)

