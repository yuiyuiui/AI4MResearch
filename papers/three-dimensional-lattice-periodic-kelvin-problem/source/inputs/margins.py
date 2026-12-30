"""Check a uniform gap on every even row other than the leading axial supports."""
import local_exact as L
from fractions import Fraction as F
from collections import Counter
import itertools as it
def enter(k,sig):
    if 4<=k<=6:
        i=k-4
        return all(sig[j]==sig[4+i]*L.S[j][i] for j in range(4))
    return False
def verify(d):
    L.check_domain()
    frames=[L.parameters(x)[1] for x in [L.z0]+L.basis]
    count=Counter()
    for k,row in enumerate(zip(*frames)):
        if k<4 or 14<=k<=26:continue
        for sig in it.product([-1,1],repeat=6):
            signs=(-1,*sig)
            if enter(k,signs):
                for x,pr in zip([L.z0]+L.basis,row):
                    u=L.support(pr,signs)
                    i=k-4
                    assert u==tuple(signs[4+i]*(int(i==j)+r[i]) for j,r in enumerate(L.mat(x)))
                count['leading']+=1
            else:
                rr=[L.scale(pr,1/(1-d)) for pr in row]
                count.update(L.certify(L.test(signs,rr),k))
    print('gap in norm',d,count,flush=True)
    assert sum(count.values())==13*64 and count['leading']==12
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    verify(F(11,40000))
