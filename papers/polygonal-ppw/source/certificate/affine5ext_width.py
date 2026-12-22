"""Directional chord bounds for affine endpoint metrics.
At an outer tangent vertex evaluate the affine continuation only.
"""
from affine5ext_response import R,Jet,PI,TARGET,dev,avg,time,analyze
from affine5ext_quadratic import make
from affine5ext_jet import norm,X
from affine5ext_response import np


def ball_upper(f):
    # Complete the square for the inhomogeneous quadratic part.
    r=Jet.radius
    lin=[f.terms[1][x]/2 for x in X]
    Q=[[f.terms[2][x+y]/(1 if x==y else 2) for x in X] for y in X]
    lam,U=np.linalg.eigh(np.array(Q,float))
    t=np.array(lin,float)@U
    top=max(lam[-1],0.)
    low,high=top,top+np.linalg.norm(t)/float(r)+.1
    for _ in range(18):
        mid=(low+high)/2
        if np.linalg.norm(t/(mid-lam))>float(r):
            low=mid
        else:
            high=mid
    mu=R(float(high))
    assert mu>=0
    A=[[(mu if i==j else 0)-Q[i][j] for j in range(4)] for i in range(4)]
    total=f.c+mu*r*r
    for i in range(4):
        piv=A[i][i]
        assert piv>0
        total+=lin[i]**2/piv
        for j in range(i+1,4):
            g=A[j][i]/piv
            lin[j]-=g*lin[i]
            for k in range(i+1,4):
                A[j][k]-=g*A[i][k]
    return (total+r**3*f.bound().tail[3]).upper()


def chords():
    x=[Jet.variable(i) for i in range(4)]
    def pair(k,a,b):
        v=2*PI*k/5
        c,s=v.cos(),v.sin()
        return c*a-s*b,s*a+c*b
    P=[]
    for j in range(5):
        a=pair(j,1,0)
        b=pair(2*j,*x[:2])
        c=pair(-2*j,*x[2:])
        P.append([sum(t) for t in zip(a,b,c)])
    geom=[]
    for j in range(5):
        u,v=[p-q for p,q in zip(P[j],P[(j+2)%5])]
        geom.append(((u*u+v*v)/2,(u*u-v*v)/2,u*v))
    return geom


def reduce_degree(T,q):
    return Jet(terms=T.terms[:q+1],rem=T.bound().tail[q+1])


def edge(H,M,Le,r,verbose,N=20,D='1.95',q=4,shift=None):
    d0=2*(2*PI/5).sin()
    d1=2*(PI/5).sin()
    assert d0*(PI/10).cos()-R(2).sqrt()*d1*r>d1+R(2).sqrt()*d0*r
    d=R(D)**2
    L=2*TARGET*PI**2/d
    def reduce(A):
        return [[reduce_degree(t,q) for t in row] for row in A]
    H,M=[reduce(h) for h in H],reduce(M)
    order=Jet.order
    Jet.init(q,r)
    C=chords()
    worst=None
    trials=0
    minimum_pivot=R(1000)
    cosine=(PI/N).cos()
    assert cosine>0
    def restrict(A,g,h):
        return A[0][0],A[0][1]*g+A[0][2]*h, A[1][1]*g*g+2*A[1][2]*g*h+A[2][2]*h*h
    def arc(j):
        t=PI*j/N
        return (t.cos(),t.sin(),R(1)) if j%2==0 else (t.cos(),t.sin(),1/cosine)
    for k in range(N):
        a,b,_=arc(2*k+1)
        U=[[u.c+a*v.c+b*w.c for u,v,w in zip(*rows)] for rows in zip(*H)]
        x,y=dev(U)
        m=(x*x+y*y).sqrt()
        g,h=(m-x,-y) if x<0 else (-y,m+x)
        q0=(g*g+h*h).sqrt()
        assert q0>0
        g,h=g/q0,h/q0
        V=restrict(M,g,h)
        K=[restrict(T,g,h) for T in H]
        for idx in [2*k,2*k+1,2*k+2]:
            a,b,f=arc(idx)
            y,z=a*f,b*f
            B=[u+y*v+z*w for u,v,w in zip(*K)]
            for j,(u,v,w) in enumerate(C):
                T=L*(2-(u+y*v+z*w)/d)
                if shift is not None:
                    T-=shift
                A,p,F=[x-T*t for x,t in zip(B,V)]
                pivot=-A.upper()
                assert pivot>0
                minimum_pivot=min(pivot,minimum_pivot)
                cross=p.absolute()**2/pivot
                bound=min((F.upper()+cross).upper(),ball_upper(F+p*p/pivot))
                trials+=1
                if shift is not None:
                    assert bound<0
                if worst is None or bound>worst[0]:
                    worst=(bound,k,idx,j,pivot,cross,A,p,F)
    bound,k,idx,j,pivot,cross,A,p,F=worst
    assert trials==N*3*5
    print('tests',trials,'minimum pivot',minimum_pivot.str(7),'shift',shift)
    print('width',N,D,q,'arc',k,'test',idx,'chord',j,'pivot',pivot.str(6),
          'separate bound',(F.upper()+cross).str(6),'joint bound',bound.str(7))
    if verbose:
        print('worst profiles',*[u.report() for u in (A,p,F)])
    Jet.init(order,r)
    return bound


if __name__=='__main__':
    t0=time.monotonic()
    itr=make()
    print('prepared',round(time.monotonic()-t0,2))
    analyze(itr,'.08',8,safety='2.25',edge=edge)
    print('total seconds',round(time.monotonic()-t0,2))
