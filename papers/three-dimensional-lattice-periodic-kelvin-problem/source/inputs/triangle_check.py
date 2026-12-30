"""Exact polynomial integration with uniform binomial remainders on each triangle."""
from math import factorial as fac, gcd, lcm, isqrt
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
import json,sys
if not __debug__:raise RuntimeError('Assertions required')
def indices(d):
    for i in range(d+1):
        for j in range(d+1-i):yield i,j,d-i-j
@lru_cache(None)
def rule(d):
    # Integrate the cardinal polynomials prod_j binom(d lambda_j,i_j).
    P=[[1]]
    for k in range(d):
        a=P[-1]
        P.append([d*b-k*c for b,c in zip([0]+a,a+[0])])
    den=fac(d)*fac(d+2)
    @lru_cache(None)
    def weight(abc):
        a,b,c=abc
        ans=0
        for i,u in enumerate(P[a]):
            for j,v in enumerate(P[b]):
                for k,w in enumerate(P[c]):
                    ans+=2*u*v*w*fac(i)*fac(j)*fac(k)*(fac(d+2)//fac(i+j+k+2))
        return ans*(fac(d)//(fac(a)*fac(b)*fac(c)))
    weights=[(a,b,c,weight(tuple(sorted((a,b,c))))) for a,b,c in indices(d)]
    g=gcd(den,*(w for a,b,c,w in weights))
    den//=g
    weights=[(a,b,c,w//g) for a,b,c,w in weights if w]
    for i,j,k in indices(d):
        assert sum(w*a**i*b**j*c**k for a,b,c,w in weights)*fac(d+2)==den*d**d*2*fac(i)*fac(j)*fac(k)
    return den,weights
@lru_cache(None)
def series(m):
    r=[F(1)]
    for k in range(m):r.append(r[-1]*F(1-2*k,2*k+2))
    den=lcm(*(x.denominator for x in r))
    return den,[int(x*den) for x in r]
def gradients(vals,scale):
    # At the three vertices of a quadratic triangle. Denominator 2D.
    g=((-1,-1),(2,0),(-1,1))
    P=[]
    for i in range(3):
        a=[4*int(i==j)-1 for j in range(3)]
        nxt,prev=(i+1)%3,(i-1)%3
        p=[scale*(sum(a[j]*g[j][k]*vals[j] for j in range(3))+
                  4*(vals[3+i]*g[nxt][k]+vals[3+prev]*g[prev][k])) for k in range(2)]
        P.append(p)
    return P
PREC=10**18
def mean_bound(p,L,dual):
    sign=-1 if dual else 1
    R=[2*L*L+sign*(a*c+2*b*d) for a,b in p for c,d in p]
    lo,hi=min(R),max(R)
    assert 0<lo<=hi
    C=(lo+hi)//2
    dev=hi-C
    assert 10*dev<C
    m=3
    while dev**(m+1)*10**15>C**m*(C-dev):m+=1
    d=2*m
    den,points=rule(d)
    co,coeff=series(m)
    (a,b),(c,e),(f,g)=p
    D=C*d*d
    moms=[den]+[0]*m
    for i,j,k,w in points:
        u=i*a+j*c+k*f;v=i*b+j*e+k*g
        z=d*d*(2*L*L-C)+sign*(u*u+2*v*v)
        assert abs(z)<=dev*d*d
        for j0 in range(1,m+1):
            w*=z
            moms[j0]+=w
    num=0
    for k,v in enumerate(moms):num=num*D+v*coeff[k]
    bot=den*co*D**m
    assert 0<num<2*bot
    rt=isqrt(C*PREC**2)
    assert C<9*L*L
    base=rt*num//(L*bot)
    margin=3010
    lin=2*sum(v[1] for v in p) if dual else -sum(v[0] for v in p)
    return base+lin*PREC//(6*L)+(-margin if dual else margin)
def check(n):
    D,U,V=json.loads(Path(f'triangle_{n}.json').read_text())
    assert type(D)==int and D>0 and all(type(z)==int for z in U+V)
    assert len(U)==len(V)==(2*n+1)*(n+1)
    nod={(i,j):k for k,(i,j,r) in enumerate(indices(2*n))}
    for (i,j),k in nod.items():
        r=2*n-i-j
        assert U[k]==U[nod[i,r]]
        if r*j==0:assert 2*n*U[k]==D*(2*n+i)
        if i==0:assert 4*n*V[k]==D*(i+2*j-2*n)
    S=[0,0]
    count=0
    for a,b,c in indices(n-1):
        for s in ([1,-1] if c>=1 else [1]):
            i,j=2*a+1-s,2*b+1-s
            ids=[nod[i+s*u,j+s*v] for u,v in ((0,0),(2,0),(0,2),(1,0),(1,1),(0,1))]
            for dual,W in enumerate((U,V)):
                p=gradients([W[k] for k in ids],n*s)
                if not dual:assert max(abs(y) for x,y in p)<2*D
                S[dual]+=mean_bound(p,2*D,dual)
            count+=1
    assert count==n*n
    lower=F(3,4)*(F(S[1],count*PREC)+F(1,2))
    upper=F(3,4)*(F(S[0],count*PREC)+1)
    assert 0<lower<upper
    print('n',n,'cube lower',lower,'cube upper',upper,flush=True)
    print('scaled display',float(lower)*4**(1/3),float(upper)*4**(1/3),flush=True)
    if n==64:
        assert 4*lower**3>F(26531380097,10**10)**3
        assert 4*upper**3<F(26531380103,10**10)**3
    return lower,upper
if __name__=='__main__':
    for n in (list(map(int,sys.argv[1:])) or [64]):check(n)
