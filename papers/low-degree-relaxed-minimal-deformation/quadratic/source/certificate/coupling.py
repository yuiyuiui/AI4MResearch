"""Exact P2 compact driver tests. Physical chart coordinates (n+m/2,m)."""
import sympy as S
from itertools import combinations
from math import factorial
a,b=S.symbols('a b',real=True)
one=S.Integer(1)
A,B,C,D=[S.Matrix(z) for z in ((0,0),(0,1),(1,0),(-1,1))]
U,V=(A+B+C)/3,(A+B+D)/3
hats=[U,V,(A+B)/2,(B+U)/2,(A+U)/2,(C+U)/2,(A+V)/2,(B+V)/2,(D+V)/2]
K=S.Matrix([[4,4,-18,7,7,-5,7,7,-5],[4,-4,0,-8,-8,7,8,8,-7]]).T
L=[one-a-b,a,b]
F=[v*(2*v-1) for v in L]+[4*p*q for p,q in combinations(L,2)]
def charts():
    for aa,bb,cc,o in [(A,B,C,U),(B,A,D,V)]:
        for i,j in [(aa,bb),(bb,cc),(cc,aa)]:
            tri=[i,j,o]
            nodes=tri+[(p+q)/2 for p,q in combinations(tri,2)]
            X=i+a*(j-i)+b*(o-i)
            Y=X.jacobian([a,b])
            H=S.Matrix([[F[nodes.index(p)] if p in nodes else 0 for p in hats]])
            dX=Y.inv()*S.Matrix([1,0])
            dV=Y.inv()*S.Matrix([0,1])
            def integrate(q):
                p=S.Poly(q,a,b)
                return abs(Y.det())*sum(c*factorial(k)*factorial(l)/factorial(k+l+2) for (k,l),c in p.terms())
            def deriv(r,w):
                return w[0]*r.diff(a)+w[1]*r.diff(b)
            yield H,X[0]+X[1]/2,lambda r:deriv(r,dX),lambda r:deriv(r,dV),integrate
M=S.zeros(2)
X=S.zeros(2)
Source=S.zeros(2,9)
for H,xx,dx,dv,integ in charts():
    T=H*K
    M+=(T.T*T).applyfunc(integ)
    X+=(T.T*dx(T)).applyfunc(integ)
    Source+=(dv(T).T*xx*H).applyfunc(integ)
print('mass',M,'X',X,'source',Source)
print('compact transfer',Source*K)
speed=S.simplify(abs(X[0,1])/S.sqrt(M.det()))
p=S.Matrix([1,S.I*speed*M[0,0]/X[0,1]])
assert (X*p-S.I*speed*M*p).applyfunc(S.simplify)==S.zeros(2,1)
r=S.zeros(1,9)
for H,xx,dx,dv,integ in charts():
    t=(H*K*p)[0].expand()
    r+=(t.conjugate()*(S.I*speed*dv(H)*t+dx(H)*dv(t)-dv(H)*dx(t))).applyfunc(integ)
print('slope',speed,'normalized p',p)
S3=Source.col_join(r)
pivots=S3.rref()[1]
print('pivot columns',pivots)
print('determinant',S.simplify(S3[:,list(pivots)].det()))
assert len(pivots)==3
