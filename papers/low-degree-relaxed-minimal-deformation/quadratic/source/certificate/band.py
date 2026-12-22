"""Floating-point proposals for spectral separators on the triangular lattice."""
import numpy as np
from itertools import combinations
from math import factorial
M=lambda a,b:a.conj().T@b
def local(X):
    # integrals of barycentric monomials (degree <= 4)
    J=(X[1:]-X[0]).T
    B=np.array([[-1,-1],[1,0],[0,1]])@np.linalg.inv(J)
    P=np.array([[0,0,0],[1,0,0],[0,1,0],[0,0,1],[2,0,0],[0,2,0],[0,0,2],[1,1,0],[1,0,1],[0,1,1]])
    H=np.array([[np.prod([factorial(int(x)) for x in v+w])/factorial(2+int((v+w).sum())) for v in P] for w in P])*abs(np.linalg.det(J))
    f=np.zeros((6,10))
    f[:3,1:4]=-np.eye(3)
    f[:3,4:7]=2*np.eye(3)
    f[3:,7:]=4*np.eye(3)
    G=np.zeros((2,6,10))
    G[:,:3,0]=-B.T
    G[:,np.arange(3),np.arange(3)+1]=4*B.T
    for k,(i,j) in enumerate(combinations(range(3),2)):
        G[:,k+3,j+1]=4*B[i]
        G[:,k+3,i+1]=4*B[j]
    return np.array([f@H@f.T, f@H@G[0].T,f@H@G[1].T,G[0]@H@G[0].T,G[1]@H@G[1].T])
def geometry(beta=1/3):
    A,B,C,D=np.array([[0,0],[1,0],[0,1],[1,-1]])
    U,V=np.array([.5*(1-beta),beta]),np.array([.5*(1+beta),-beta])
    blocks=[]
    species={}
    for a,b,c,u in [(A,B,C,U),(B,A,D,V)]:
        for p,q in [(a,b),(b,c),(c,a)]:
            X=np.array([p,q,u])
            nodes=np.array([*X,*[(i+j)/2 for i,j in combinations(X,2)]])
            cell=np.floor(nodes+1e-9).astype(int)
            loc=nodes-cell
            ix=np.array([species.setdefault(tuple(np.round(r,8)),len(species)) for r in loc])
            blocks.append((local(X@np.array([[1.,0],[.5,1.]])),ix,cell))
    assert len(species)==12
    localmat=np.stack([b[0] for b in blocks])
    indices=np.stack([b[1] for b in blocks])
    cell=np.stack([b[2] for b in blocks])
    def get(q):
        maps=np.eye(12)[indices]*np.exp(1j*(cell@q))[:,:,None]
        return ((maps[:,None].conj().transpose(0,1,3,2)@localmat)@maps[:,None]).sum(axis=0)
    return get
def split(mats):
    m,cx,cy,xx,yy=mats
    V=np.linalg.inv(np.linalg.cholesky(m).conj().T)
    l,P=np.linalg.eigh(M(V,-1j*cy@V))
    V=V@P
    D=M(V,cx@V)
    H=np.array([M(V,L@V) for L in (xx,yy)])
    R=H@D-D@H
    return l,V,D,R,H
