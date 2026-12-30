"""Integer verification of the fixed-lattice angular estimates in F.3."""
from itertools import product
from fractions import Fraction as Q

S = ((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))
signs=list(product((-1,1),repeat=4))
def mul(e,v):
    return tuple(e*x for x in v)
def third(v):
    return {tuple(t for t in map(sum,zip(mul(i,v),mul(j,u))))
            for u in S if u!=v for i,j in product((-1,1),repeat=2)}
def charge(v,d):
    if d==v or d==mul(-1,v):
        return 18
    if d in S or mul(-1,d) in S:
        return 6
    return 12 if d in third(v) else 9

def classes():
    # Any increment outside the two exact lists has four costs 1/2.
    assert set.union(*(third(v) for v in S)) == {
        d for d in product((-2,0,2),repeat=3) if d.count(0) in (1,2)}
    for d in product((-2,0,2),repeat=3):
        if d.count(0) not in (1,2):
            continue
        yield ("axis" if d.count(0)==2 else "two"),d
    for d in product((-1,1),repeat=3):
        yield "sign",d
    yield "long even",(2,2,2)
    yield "long odd",(3,3,3)

def enumeration():
    table={}
    for name,d in classes():
        alpha=tuple(8*min(x%4,(-x)%4) for x in d)
        wt=[charge(v,d) for v in S]
        for s in signs:
            diag=tuple(abs(sum(g*e*v[i] for g,e,v in zip(wt,s,S))) for i in range(3))
            yield name,d,alpha,diag

def fixed():
    tab={}
    for name,d,alpha,diag in enumeration():
        c=tuple(sorted([x+y for x,y in zip(alpha,diag)],reverse=True))
        tab.setdefault(name,set()).add(c)
    for k,x in tab.items():
        n=max(sum(u*u for u in c) for c in x)
        print(k,sorted(x),"max sq",n)
        if k in ("axis","two","long even"):
            assert n==dict(axis=4096,two=3848,**{"long even":3468})[k]
        elif k=="sign":
            assert all(c[0]<=32 or c[0]<=44 and c[1]<=20 for c in x)
        else:
            assert all(c[0]<=26 or c[0]<=44 and c[1]<=8 for c in x)
    assert 2*(1-Q(27,256)*Q(8,3))**2>1


if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Assertions required")
    fixed()
