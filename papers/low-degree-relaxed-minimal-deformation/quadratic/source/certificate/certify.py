"""Fixed-point complex balls of radius e/B, for the six-triangle symbol.
Only trial separators use numpy floating point. Use with assertions enabled.
"""
if not __debug__: raise ValueError("run without optimization")
from itertools import combinations
from math import factorial
from fractions import Fraction as Q
import numpy as np
from band import geometry, split
B=1<<205
class C:
    __slots__='x','y','e'
    def __init__(self,x=0,y=0,e=0):
        self.x,self.y,self.e=x,y,e
    def __repr__(self):
        return f'{self.x/B:.12g}{self.y/B:+.5g}i±{self.e/B:.2g}'
    def __add__(a,b):
        b=c(b)
        return C(a.x+b.x,a.y+b.y,a.e+b.e)
    __radd__=__add__
    def __neg__(a): return C(-a.x,-a.y,a.e)
    def __sub__(a,b): return a+-c(b)
    def __rsub__(a,b): return -a+b
    def norm(a): return abs(a.x)+abs(a.y)
    def __mul__(a,b):
        b=c(b)
        return C((a.x*b.x-a.y*b.y)//B,(a.x*b.y+a.y*b.x)//B,
                 (a.norm()*b.e+b.norm()*a.e+a.e*b.e)//B+3)
    __rmul__=__mul__
    def conjugate(a): return C(a.x,-a.y,a.e)
    def re(a): return C(a.x,0,a.e)
    def im(a): return C(a.y,0,a.e)
    def inv(a):
        d=max(abs(a.x),abs(a.y))
        assert d>a.e
        r=a.x*a.x+a.y*a.y
        return C(B*B*a.x//r,-B*B*a.y//r,B*B*a.e//(d*(d-a.e))+3)
    def __truediv__(a,b): return a*c(b).inv()
    def __rtruediv__(a,b): return c(b)*a.inv()
    def sign(a):
        assert abs(a.y)<=a.e and abs(a.x)>a.e, a
        return 1 if a.x>0 else -1
def c(a):
    if isinstance(a,C):return a
    if isinstance(a,Q):return C(B*a.numerator//a.denominator,0,1)
    assert type(a)==int, type(a)
    return C(B*a)
I=C(0,B,0)
qrat=[Q(-53,61),Q(-71,63)]
z=[(1+I*r)/(1-I*r) for r in qrat]
j=5
n=12
def phase(p):
    val=c(1)
    for k,a in zip(p,z):
        for _ in range(abs(k)):
            val*=a if k>=0 else a.conjugate()
    return val
def arr(m=n,k=n):return np.full((m,k),C(),dtype=object)
def adj(m):return m.conj().T
def dot(p,q): return p.conj()@q
def barycentric(vertices):
    (x1,y1),(x2,y2),(x3,y3)=vertices
    area=(x2-x1)*(y3-y1)-(x3-x1)*(y2-y1)
    dx=[a/area for a in (y2-y3,y3-y1,y1-y2)]
    dy=[a/area for a in (x3-x2,x1-x3,x2-x1)]
    P=[{(i,i):Q(2),(i,):Q(-1)} for i in range(3)]+[{(i,k):Q(4)} for i,k in combinations(range(3),2)]
    def deriv(p,g):
        ans={}
        for powers,b in p.items():
            for l,k in enumerate(powers):
                t=powers[:l]+powers[l+1:]
                ans[t]=ans.get(t,Q(0))+b*g[k]
        return ans
    def integ(a,b):
        return abs(area)*sum(v*w*factorial((r+s).count(0))*factorial((r+s).count(1))*factorial((r+s).count(2))/factorial(len(r+s)+2)
                               for r,v in a.items() for s,w in b.items())
    X=[deriv(p,dx) for p in P]
    Y=[deriv(p,dy) for p in P]
    for i in range(6):
        for k in range(6):
            yield i,k,[integ(P[i],P[k]),integ(P[i],X[k]),integ(P[i],Y[k]),
                       integ(X[i],X[k])+Q(4,3)*integ(Y[i],Y[k])]
def mid(*v):return tuple(sum(p)/len(p) for p in zip(*v))
def symbol():
    a,b,u,d=[(Q(x),Q(y)) for x,y in ((0,0),(1,0),(0,1),(1,-1))]
    index={}
    def node(p):
        cell=tuple(x//1 for x in p)
        key=tuple(x%1 for x in p)
        return index.setdefault(key,len(index)),cell
    mats=[arr() for i in range(14)]
    for a0,b0,c0 in [(a,b,u),(b,a,d)]:
        center=mid(a0,b0,c0)
        for v,w in ((a0,b0),(b0,c0),(c0,a0)):
            tri=[v,w,center]
            nodes=[node(p) for p in tri+[mid(*pair) for pair in combinations(tri,2)]]
            for i,k,vals in barycentric([(x+y/2,y) for x,y in tri]):
                f,r=nodes[i]
                g,s=nodes[k]
                t=tuple(y-x for x,y in zip(r,s))
                val=phase(t)
                m,x,y,l=vals
                coeff=[m,-I*x,-I*y,l]
                for v0 in [I*t[0],I*t[1],-t[0]*t[0],-t[0]*t[1],-t[1]*t[1]]:
                    coeff.extend([v0*c(m),v0*(-I*y)])
                for A,val0 in zip(mats,coeff):
                    A[f,g]+=val*val0
    assert len(index)==n
    traces=[node((Q(-k,6),Q(k,3))) for k in (0,2,-2,1,-1)]
    assert len(index)==n
    return mats,traces
def gauss(m,b):
    a=m.copy()
    N=len(a)
    u=b.copy()
    for k in range(N):
        p=max(range(k,N),key=lambda i:a[i,k].norm())
        if p!=k:
            a[[k,p]]=a[[p,k]]
            u[[k,p]]=u[[p,k]]
        inv=a[k,k].inv()
        for i in range(k+1,N):
            factor=a[i,k]*inv
            a[i,k+1:]-=a[k,k+1:]*factor
            u[i]-=u[k]*factor
    for k in reversed(range(N)):
        u[k]=(u[k]-a[k,k+1:]@u[k+1:])/a[k,k]
    return u
def inertia(m):
    a=m.copy()
    N=len(a)
    count=0
    for k in range(N):
        p=max(range(k,N),key=lambda i:abs(a[i,i].x))
        if p!=k:
            a[[k,p]]=a[[p,k]]
            a[:,[k,p]]=a[:,[p,k]]
        count+=a[k,k].sign()<0
        v=a[k,k].re().inv()
        for i in range(k+1,N):
            a[i,k+1:]-=a[k,k+1:]*(a[i,k]*v)
    return count
def isolate(y,m,val,k):
    prec=1<<36
    a=int(np.floor(val*prec))-1
    b=a+3
    assert inertia(y-m*Q(a,prec))==k
    assert inertia(y-m*Q(b,prec))==k+1
    for _ in range(72):
        a,b,prec=2*a,2*b,2*prec
        mid=(a+b)//2
        if inertia(y-m*Q(mid,prec))==k:a=mid
        else:b=mid
    return C((a+b)*B//(2*prec),0,B*(b-a)//(2*prec)+1)
def near(a,low,high):
    assert (a-c(low)).sign()>0 and (c(high)-a).sign()>0, a
mats,traces=symbol()
m,x,y,l=mats[:4]
trial=geometry()(2*np.arctan(np.array(qrat,dtype=float)))
def tryspec(d):
    M,X,Y,T,W=trial
    return split((M,X,Y+d*X,T,W))[0]
def bands():
    assert inertia(10*m+x)==inertia(10*m-x)==inertia(m)==0
    vals=[isolate(y,m,v,k) for k,v in enumerate(tryspec(0))]
    print('separated eigenvalues',vals)
    vectors=[]
    for a in vals:
        A=y-m*a
        v=np.r_[np.array([c(1)],dtype=object),gauss(A[1:,1:],-A[1:,0])]
        vectors.append(v)
    u=vectors[j]
    action=l@gauss(m,x@u)-x@gauss(m,l@u)
    ratios=[]
    for k,v in enumerate(vectors):
        if k!=j:
            d=dot(v,action)/dot(v,x@u)
            assert (d.re()-c(37)).sign()==1 and abs(d.y)<=d.e
            ratios.append(d)
    print('positive ratios',ratios)
    return vals[j],u
if __name__=='__main__':
    a,u=bands()
def deriv(a,u):
    A=y-m*a
    z0=dot(u,m@u)
    g=[]
    du=[]
    for k in range(2):
        mk,yk=mats[4+2*k:6+2*k]
        r=yk-mk*a
        f=dot(u,r@u)/z0
        g.append(f.re())
        du.append(np.r_[np.array([c(0)],dtype=object),gauss(A[1:,1:],-((r-m*f)@u)[1:])])
    h=[]
    for i,k in [(0,0),(0,1),(1,1)]:
        m2,y2=mats[8+2*(i+k):10+2*(i+k)]
        mi,yi=mats[4+2*i:6+2*i]
        mk,yk=mats[4+2*k:6+2*k]
        r=(y2-m2*a-mi*g[k]-mk*g[i])@u
        r+=(yi-mi*a-m*g[i])@du[k]+(yk-mk*a-m*g[k])@du[i]
        h.append((dot(u,r)/z0).re())
    determinant=h[0]*h[2]-h[1]*h[1]
    vx=g[0]+g[1]/2
    print('gradient, transverse speed, Hessian, determinant',g,vx,h,determinant)
    near(g[1],Q(1),Q(1001,1000))
    near(vx,Q(48,100000),Q(49,100000))
    near(determinant,Q(-7,1000000),Q(-6,1000000))
    def trace(v,w=None,k=None):
        def get(p):
            ix,t=traces[p]
            r=phase(t)
            return r*v[ix] if w is None else r*(w[ix]+v[ix]*I*t[k])
        a,b,d=map(get,[0,1,3])
        return np.array([a,-3*a-b+4*d,2*a+2*b-4*d])
    def ys(r):return np.array([r[1],2*r[2],c(0)])*Q(3,2)
    def imag(r):return np.array([v.im() for v in r])
    t=trace(u)
    o=imag(t*(-I*a)+ys(t))
    d=[]
    for k in range(2):
        r=trace(u,du[k],k)
        d.append(imag(r*(-I*a)+t*(-I*g[k])+ys(r)))
    A1,B1,C1=o
    D,E,F=d[0]
    G,H,J=d[1]
    det=A1*(E*J-F*H)-B1*(D*J-F*G)+C1*(D*H-E*G)
    print('drive vector, derivative, determinant',o,d,det)
    near(det,Q(1,10000),Q(1,1000))
if __name__=='__main__':
    deriv(a,u)
def rotation():
    # Continue using checked gaps and a uniform pencil norm.
    d=Q(0)
    for k in range(512):
        T=y+x*d
        trialvals=tryspec(float(d))
        tm=Q(round(float(trialvals[5])*10**6),10**6)
        gap=Q(int(.9*min(trialvals[5]-trialvals[4],trialvals[6]-trialvals[5])*10**5),10**5)
        assert gap>Q(1,10000)
        for side in [-1,1]:
            for radius in [Q(1,10**6),gap]:
                assert inertia(T-m*(tm+side*radius))==5+(side>0),(k,tm)
        d+=gap/21
        if d>Q(49,100): break
    assert d>Q(49,100)
    print(k+1,"centers")
    assert inertia(y+x*Q(1,2)+m*Q(3,2))==5
    assert inertia(y+x*Q(1,2)-m*Q(3,2))==7
    print('separation across [0,0.49] and outer endpoint gaps passed')
    T=y+x*Q(1,2)
    # Two independent vectors on the exact kernel computed by elimination
    # on a complementary principal submatrix. Kernel dimension >=2 by the
    # local compact-edge construction in Section 4 of the paper.
    for pair in combinations(range(12),2):
        keep=[k for k in range(12) if k not in pair]
        try:
            Z=arr(12,2)
            for i,p in enumerate(pair):
                Z[p,i]=c(1)
                Z[keep,i]=gauss(T[keep,:][:,keep],-T[keep,p])
            if max(a.e for a in Z.ravel())>B//1000:continue
            R=adj(Z)@x@Z
            S=adj(Z)@m@Z
            assert inertia(R-7*S)==inertia(R+7*S)==1
            print('endpoint kernel checks passed, free indices',pair)
            return
        except AssertionError:
            continue
    raise RuntimeError("no endpoint certificate")
if __name__=='__main__':
    rotation()
def compact():
    A,B,C,D=[(Q(x),Q(y)) for x,y in ((0,0),(0,1),(1,0),(-1,1))]
    U,V=mid(A,B,C),mid(A,B,D)
    local_nodes=[U,V,mid(A,B),mid(B,U),mid(A,U),mid(C,U),mid(A,V),mid(B,V),mid(D,V)]
    for vals in [[4,4,-18,7,7,-5,7,7,-5],[4,-4,0,-8,-8,7,8,8,-7]]:
        f=dict(zip(local_nodes,vals))
        loads={}
        for a,b,c,d in [(A,B,C,U),(B,A,D,V)]:
            for v,w in [(a,b),(b,c),(c,a)]:
                tri=[v,w,d]
                nodes=tri+[mid(*p) for p in combinations(tri,2)]
                for i,k,(_,x,y,_) in barycentric([(x+y/2,y) for x,y in tri]):
                    loads[nodes[i]]=loads.get(nodes[i],0)+(x/2+y)*f.get(nodes[k],0)
        assert not any(loads.values())
    print("compact kernels checked including boundary test functions")
if __name__=='__main__':
    compact()
def drive_line(a,u):
    A=y-m*a
    g=[(dot(u,(mats[5+2*k]-mats[4+2*k]*a)@u)/dot(u,m@u)).re() for k in range(2)]
    slope=-g[0]/g[1]
    R1=mats[5]-mats[4]*a+(mats[7]-mats[6]*a)*slope
    R2=mats[9]-mats[8]*a+(mats[11]-mats[10]*a)*(2*slope)+(mats[13]-mats[12]*a)*(slope*slope)
    def invert(rhs):return np.r_[np.array([c(0)],dtype=object),gauss(A[1:,1:],-rhs[1:])]
    v=invert(R1@u)
    w0=R2@u+2*(R1@v)
    curv=-(dot(u,w0)/dot(u,(mats[7]-mats[6]*a)@u)).re()
    w=invert(w0+(mats[7]-mats[6]*a)@u*curv)
    def get(k):
        ix,t=traces[k]
        d=I*(c(t[0])+slope*t[1])
        e=I*curv*t[1]
        return np.array([u[ix],v[ix]+d*u[ix],w[ix]+2*d*v[ix]+(d*d+e)*u[ix]])*phase(t)
    zero,one,half=map(get,[0,1,3])
    h=np.array([zero,-3*zero-one+4*half,2*zero+2*one-4*half])
    s=h*(-I*a)
    s[0]+=h[1]*Q(3,2)
    s[1]+=h[2]*3
    A1,B1,C1,D,E,F,G,H,J=[x.im() for x in s.ravel()]
    det=A1*(E*J-F*H)-B1*(D*J-F*G)+C1*(D*H-E*G)
    print('iso-frequency jet',slope,curv,det)
    near(det,Q(-11,1000),Q(-10,1000))
if __name__=='__main__':
    drive_line(a,u)
def transversality():
    us=[]
    speeds=[]
    for k,v in enumerate(tryspec(0)):
        a=isolate(y,m,v,k)
        A=y-m*a
        u=np.r_[np.array([c(1)],dtype=object),gauss(A[1:,1:],-A[1:,0])]
        speeds.append([(dot(u,(mats[5+2*i]-mats[4+2*i]*a)@u)/dot(u,m@u)).re() for i in range(2)])
    r,s=speeds[5]
    dets=[r*b-s*a for k,(a,b) in enumerate(speeds) if k!=5]
    for D in dets:
        assert abs(D.x)>D.e+B//200
    print("off-band nonparallel velocity determinants",dets)
if __name__=='__main__':
    transversality()
