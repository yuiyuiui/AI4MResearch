"""Rational Bernstein certificate for the unrestricted covariance orientation.
Variables a=||x||², b=||u||², r≥0, d=<x,u>. Homogeneous polynomials
in a,b,r,d, evaluated on charts a=x²,b=u²,r=w²,d=±xut with t∈[0,1].
Checked using Python integers only.
"""
from itertools import product
from math import comb,lcm
from collections import defaultdict

def add(*polys):
    out=defaultdict(int)
    for p in polys:
        for idx,val in p.items(): out[idx]+=val
    return {idx:v for idx,v in out.items() if v}

def mul(n,*polys):
    p={(0,0,0,0):n}
    for q in polys:
        new=defaultdict(int)
        for idx,val in p.items():
            for k,w in q.items():
                new[tuple(i+j for i,j in zip(idx,k))]+=val*w
        p=new
    return p

a,b,r,d=[{tuple(int(i==j) for i in range(4)):1} for j in range(4)]
Q=add(a,b,r)
p1=add(mul(4,a),mul(-4,b),mul(-1,d))
p2=add(mul(-4,a,a),mul(3,b,b),mul(-2,d,b))
# Numerators for 10 Q^3 F_j, j=r,a,b,d respectively.
G=add(mul(5,Q,Q),mul(-1,Q,p1),mul(-2,p2))
Fa=add(G,mul(4,Q,Q),mul(-8,a,Q))
Fb=add(G,mul(-4,Q,Q),mul(6,b,Q),mul(-2,d,Q))
Fd=add(mul(-1,Q,Q),mul(-2,b,Q))
# Numerators for 10 Q^4 F_{aa}, 10 Q^4 F_{ad}
Faa=add(mul(-21,Q,Q),mul(2,p1,Q),mul(32,a,Q),mul(6,p2))
Fad=add(mul(1,Q,Q),mul(4,b,Q))
B=add(mul(80,a),mul(5,r)) # 2 nu
# P=20 Q^3 (isotropic trace part of drift - 1/2).
P=add(mul(1,Fa,add(B,mul(-12,a),mul(-8,d))),mul(4,d,Fb),
      mul(1,Fd,add(mul(2,a),mul(-6,d),mul(-4,b))),
      mul(1,G,add(mul(64,a),mul(-4,r))),mul(-10,Q,Q,Q))
T=add(mul(1,a,Faa),mul(1,d,Fad))
D=add(mul(1,P,Q,P,Q),mul(2,P,Q,B,T),
      mul(-1,B,B,Fad,Fad,add(mul(1,a,b),mul(-1,d,d))))

# Subdivision along the innermost dimension, up to a common factor 2^n.
def split1(row):
    left=[]; right=[]
    while row:
        left.append(row[0]<<(len(row)-1))
        right.append(row[-1]<<(len(row)-1))
        row=[a+b for a,b in zip(row,row[1:])]
    return left,right[::-1]

def split(tensor):
    # cubic list [i][j][k], vary k. Rotate to [k][i][j].
    rows=[[split1(row) for row in plane] for plane in tensor]
    for side in range(2):
        yield [[[both[side][k] for both in plane] for plane in rows]
               for k in range(len(tensor[0][0]))]

def check(tensor,depth=0):
    if all(min(row)>0 for plane in tensor for row in plane):return 1,depth
    if depth>=36:raise ValueError("positivity unresolved")
    result=[check(t,depth+1) for t in split(tensor)]
    return sum(a for a,b in result),max(b for a,b in result)

def transform(n):
    L=lcm(*(comb(n,k) for k in range(n+1)))
    return [[(j,comb(j,i)*(L//comb(n,i))) for j in range(i,n+1)]
            for i in range(n+1)]

def certify(poly,deg):
    assert all(sum(idx)==deg for idx in poly)
    n=2*deg; m=max(idx[-1] for idx in poly)
    E=transform(n); S=transform(m)
    for axis,sgn in product(range(3),(-1,1)):
        tensor=[[[0]*(m+1) for _ in range(n+1)] for _ in range(n+1)]
        for (i,j,k,l),v in poly.items():
            exps=[2*i+l,2*j+l,2*k]
            del exps[axis]
            for (I,x),(J,y),(K,z) in product(E[exps[0]],E[exps[1]],S[l]):
                tensor[I][J][K]+=v*sgn**l*x*y*z
        print(deg,axis,sgn,*check(tensor))

if __name__=="__main__":
    certify(P,3)
    certify(D,8)
    certify(G,2)
