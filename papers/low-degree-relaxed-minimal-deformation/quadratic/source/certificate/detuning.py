"""Validate pairwise nonresonance against the first product phases."""
import certify as cert
from certify import C,c,Q,B,n,arr,barycentric,inertia,I,np,mid,combinations
from math import comb,isqrt

def pencil(r):
    old=cert.z
    cert.z=[v if r==1 else (v*v if r==2 else c(1)) for v in old]
    try:
        return cert.symbol()[0][:3]
    finally:
        cert.z=old
def zero_rank():
    # At q=0 rebuild rational derivative matrix, then compute exact nullity.
    import sympy as sy
    a,b,u,d=[(Q(x),Q(y)) for x,y in ((0,0),(1,0),(0,1),(1,-1))]
    ix={}
    def node(p):
        return ix.setdefault(tuple(x%1 for x in p),len(ix))
    mat=sy.zeros(12)
    for a0,b0,c0 in [(a,b,u),(b,a,d)]:
        center=mid(a0,b0,c0)
        for v,w in ((a0,b0),(b0,c0),(c0,a0)):
            tri=[v,w,center]
            nodes=[node(p) for p in tri+[mid(*pair) for pair in combinations(tri,2)]]
            for i,k,vals in barycentric([(x+y/2,y) for x,y in tri]):
                mat[nodes[i],nodes[k]]+=vals[1]/2+vals[2]
    assert mat.rank()==6

def det(a):
    # Partial pivot elimination. Only use samples of known nonsingular pencils.
    u=a.copy()
    result=c(1)
    for i in range(n):
        j=max(range(i,n),key=lambda k:u[k,i].norm())
        if j!=i:
            u[[i,j]]=u[[j,i]]
            result=-result
        result*=u[i,i]
        s=u[i,i].inv()
        for k in range(i+1,n):
            u[k,i+1:]-=u[i,i+1:]*(u[k,i]*s)
    assert abs(result.y)<=result.e
    return result.re()
def certify_line(t,lo,hi,ul,ur,count,order):
    m,x,y=t
    def matrix(r):
        return y+x*(Q(1,2)-lo-r*(hi-lo))-m*(ul+(ur-ul)*r)
    # t in [0,1] -> d=1/2−lo−t(hi−lo).
    assert inertia(matrix(Q(1,2)))==count
    pts=[Q(2*i+1,26) for i in range(13)]
    coef=[c(0)]*13
    for p in pts:
        v=[c(1)]
        for q in pts:
            if q==p:continue
            v=[(a-b*q)/(p-q) for a,b in zip([c(0)]+v,v+[c(0)])]
        scale=det(matrix(p))
        coef=[a+scale*b for a,b in zip(coef,v)]
    for a in coef[:order]:
        assert a.norm()<=a.e
    coef=coef[order:]
    l=len(coef)-1
    # Bernstein coefficients on [0,1] and recursive subdivision.
    beta=[sum(coef[k]*Q(comb(j,k),comb(l,k)) for k in range(j+1)) for j in range(l+1)]
    def positive(b,depth=0):
        if all((-1)**count*v.x>v.e for v in b):return
        assert depth<12,(count,lo,hi,ul,ur,order,depth,b)
        left,right=[],[]
        while b:
            left.append(b[0])
            right.append(b[-1])
            b=[(s+t)/2 for s,t in zip(b[:-1],b[1:])]
        positive(left,depth+1)
        positive(right[::-1],depth+1)
    positive(beta)
    return coef[0]
if __name__=='__main__':
    zero_rank()
    a=C(isqrt(35*B*B),0,1)*9/7
    for r in [0,1,2]:
        t=pencil(r)
        if r in [1,2]:
            m,x,y=t
            assert inertia(y+x*Q(1,2)-m)==7
            assert inertia(y+x*Q(1,2)+m)==5
        # At s=0, det vanishes to order >=3 for the compact-kernel
        # comparison at q and 2q, >=6 at 0, and >=2 on either side of 0.
        upper= -a/10
        if r==0: upper=c(Q(-4,5))
        count=[4,5,6][r]
        print('comparison at',r,'lowest coefficient',certify_line(t,Q(0),Q(1,10),c(0),upper,count,6 if r==0 else 3))
        print('second separator',certify_line(t,Q(0),Q(1,10),c(0),c(Q(-1,10)) if r==0 else c(0),4 if r==0 else 6,6 if r==0 else 2))
    mats=[pencil(r) for r in [0,1,2]]
    certify_line(mats[1],Q(0),Q(1,10),c(0),c(Q(-1,10)),6,2)
    certify_line(mats[2],Q(0),Q(1,10),c(0),c(Q(-1,10)),6,2)
    for m,x,y in mats:
        assert inertia(12*m+x)==inertia(12*m-x)==0
    # Robust separation for s in [0.1,0.5].
    d=Q(0)
    allm=[cert.geometry()(2*r*np.arctan(np.array(cert.qrat,dtype=float))) for r in range(3)]
    for k in range(256):
        vals=[]
        for M,X,Y,T,W in allm:
            vals.append(cert.split((M,X,Y+float(d)*X,T,W))[0])
        v=vals[1][5]
        assert v<0
        dl=Q(round(v.item()*10**6),10**6)
        dist=min(float(-v),float(vals[1][6]),*(abs(t-v) for idx in [0,2] for t in vals[idx]))
        width=Q(int(.8*dist*10**5),10**5)
        assert width>Q(1,1000)
        t=[y+x*d for m,x,y in mats]
        for side in [-1,1]:
            assert inertia(t[1]-mats[1][0]*(dl+side*Q(1,1000000)))==5+(side>0)
            assert inertia(t[1]-mats[1][0]*(side*width))==6
            for idx in [0,2]:
                assert inertia(t[idx]-mats[idx][0]*(dl+side*width))==[4,0,6][idx]
        d+=width/25
        if d>Q(2,5):break
    assert d>Q(2,5)
    print('continuation with slope 12 passed, centers',k+1)
