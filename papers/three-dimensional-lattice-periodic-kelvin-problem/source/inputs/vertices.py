"""Verify a supplied vertex list without using the program that generated it."""
from poly import *
from math import gcd
import gzip
def kernel(A):
    # For k equations in k+1 unknowns, find the primitive null vector,
    # or return None if the row rank is deficient.
    n=len(A)+1
    B=[None]*n
    for row in A:
        x=list(row)
        assert len(x)==n
        for i in range(n):
            a=x[i]
            if a==0:continue
            y=B[i]
            if y is None:
                B[i]=x
                break
            b=y[i]
            g=gcd(a,b)
            a//=g;b//=g
            for j in range(i+1,n):x[j]=b*x[j]-a*y[j]
            x[i]=0
        else:return None
    free=B.index(None)
    v=[0]*n;v[free]=1
    for i in range(free-1,-1,-1):
        y=B[i]
        num=-sum(y[j]*v[j]for j in range(i+1,free+1))
        den=y[i]
        g=gcd(num,den)
        v[i]=num//g
        for j in range(i+1,free+1):v[j]*=den//g
    if v[free]<0:v=[-x for x in v]
    assert all(dot(a,v)==0 for a in A)
    return tuple(v)
def vertex(rows):
    for eq in combinations(rows,6):
        x=kernel(eq)
        if x is not None:
            assert x[6]>0 and min(x)>=0 and all(dot(row,x)==0 for row in rows)
            return x
    raise ValueError('dependent incidence')
def trees():
    out=[]
    for i,j,k in combinations(range(6),3):
        if det([cut[i],cut[j],cut[k]])!=0:
            assert abs(det([cut[i],cut[j],cut[k]]))==1
            out.append((i,j,k))
    assert len(out)==16
    return out
monomials=trees()
def volume(x):
    a,b,c,d,e,f,s=x
    g=[[a+b+c,-a,-b],[-a,a+d+e,-d],[-b,-d,b+d+f]]
    z=sum(x[i]*x[j]*x[k] for i,j,k in monomials)
    assert det(g)==z
    return z,s**3
def prepare(k,rows):
    m,t,_=system(k,rows)
    data=gzip.decompress((root/f'active{k}.txt.gz').read_bytes()).splitlines()
    ids=list(map(int,data[0].split()))
    assert ids==sorted(set(ids)) and 0==ids[0] and ids[-1]<len(t)
    A=m+[t[i]for i in ids]
    V=[tuple(map(int,line.split()))for line in data[1:]]
    assert len(V)==len(set(V))>0
    assert all(v==tuple(sorted(set(v)))and 0<=v[0]<=v[-1]<len(A) and len(v)>=6 for v in V)
    print('chamber',k,'rows',len(A),'points',len(V),'incidence',sorted(Counter(map(len,V)).items()),flush=True)
    return A,V
def points(A,V,filter_rows):
    # The first eight order tests may contain negative coefficients.
    X=[];best=None;mn=md=None
    lines=[f'{len(A)-8} {len(V)}']+[' '.join(map(str,a))for a in A[8:]]
    for v in V:
        x=vertex([A[j] for j in v])
        n,d=volume(x)
        if best is None or n*md<mn*d:best=x;mn=n;md=d
        X.append(x)
        lines.append(' '.join(str((i*10**14)//x[6]) for i in x[:6]))
    txt='\n'.join(lines)+'\n'
    out=filter_rows(txt).splitlines()
    assert len(out)==len(V)
    for x,v,line in zip(X,V,out):
        candidates=list(range(8))+[int(z)+8 for z in line.split()]
        at=[]
        for j in candidates:
            w=dot(A[j],x)
            assert w>=0
            if w==0:at.append(j)
        assert tuple(at)==v
    print('least vertex',best,flush=True)
    ratio=F(mn,md)
    print('least determinant',ratio,'root',float(ratio)**(1/6),flush=True)
    assert ratio>F('2.65313809')**6>bound**6
def links(A,V):
    # A finite neighbor shares five independent equalities in the 6D slice.
    counts=Counter(c for v in V for c in combinations(v,5))
    checks=Counter()
    linear=[r[:6] for r in A]
    for v in V:
        for c in combinations(v,5):
            if counts[c]>1:continue
            z=kernel([linear[i] for i in c])
            if z is None:checks['dependent']+=1;continue
            sign=[dot(linear[j],z)for j in v if j not in c]
            assert sign and (min(sign)<0 or max(sign)>0)
            if min(sign)<0<max(sign):checks['blocked']+=1;continue
            if min(sign)<0:z=tuple(-x for x in z)
            assert all(dot(row,z)>=0 for row in linear),(v,c,z)
            checks['unbounded']+=1
    print('shared subsets',sum(n>1 for n in counts.values()),'singletons',sorted(checks.items()),flush=True)
    assert sum(checks.values())==sum(n==1 for n in counts.values())
def check(rows,filter_rows):
    for k in [0,1]:
        A,V=prepare(k,rows)
        points(A,V,filter_rows)
        links(A,V)
        print('chamber complete',k,flush=True)
if __name__=='__main__':
    from portable import signs
    check(rebuild(),signs)
