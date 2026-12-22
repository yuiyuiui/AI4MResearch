"""S^5 certificate using exact intervals from s3.py."""
from s3 import S,I,L,Q,up,down,hull,req,N,X as base
from bisect import bisect_right
M=3*L/8
J0=760
end=1840
BLOCK=10
stride=5
class Node:
    def __init__(self,i):
        x=base[i]
        self.r,self.s,self.c=r,s,c=x.r,x.s,x.c
        self.Y=y=(3*r-3*s*c-2*s*s*s*c)/8
        self.A=A=s*s*s*s
        self.h=h=y/(A*s) if i else Q(1,5)
        self.g=g=h*s
        self.p=p=1-4*c*h
        self.w=w=g*g
        self.e=p*p+4*h*h
        self.G=y*p
        self.W=A*w
        self.B=(3*r*r-3*s*s-A)/8-2*self.W
        self.u=g/p

def build_cell(i):
    a,b=X[i:i+2]
    z=Cell()
    for name in ('s','c','Y','A','h','g','p','w','e','G','W'):
        setattr(z,name,hull(getattr(a,name),getattr(b,name)))
    s,c,p,h=z.s,z.c,z.p,z.h
    z.wp=2*z.g*p
    z.Hw=4*c*s*h*h
    if i<160:
        pp=I(0,(4*h*s).hi)
        hp=I(0,(h*s/c).hi)
    else:
        pp=4*(h-c*p)/s
        hp=(p-c*h)/s
    z.ep=2*p*pp+8*h*hp
    z.wpp=2*(p*p+z.g*pp)
    z.u=a.u+I(0,(b.r-a.r).hi)*(1-z.g*pp/(p*p))
    z.ss=s*s
    if i>0:
        z.H=4*c/s
        z.cf=I(4*S)/z.ss
    return z

class Cell: pass

X=[Node(i) for i in range(N+1)]
Ymax=[x.Y.hi for x in X]
req(all(a.Y.hi<b.Y.lo for a,b in zip(X,X[1:])), "volume mesh")
Z=[build_cell(i) for i in range(N)]

def small():
    v=Q(523,1000)
    limit=1050
    req(max(z.u.hi for z in Z[:J0])<=v.lo,'small u')
    req(max((v*z.ep-z.wpp).hi for z in Z[:limit])<0,'small sign')
    k0=v*X[J0].e-2*X[J0].g*X[J0].p
    total=I(0)
    for i in range(J0,N):
        z=Z[i]
        delta=up(v*z.e-z.wp-k0)
        total=total+delta*(X[i+1].Y-X[i].Y)
        if i>=limit-1: req(total.hi<=0,'small integral',i,total)
    print('small radii ok, last integral upper bound',total)

def green_bound():
    val=I(0)
    for i in range(N):
        s,c=Z[i].s,Z[i].c
        f=(2-3*c+c*c*c)/4
        z=Q(345,1000)*Z[i].A
        val+=I(max(abs((f-z).lo),abs((f-z).hi))+max(abs((1-f-z).lo),abs((1-f-z).hi)))
    req((val*L/(8*N)).hi<Q(152,1000).lo,'Green constant',val*L/(8*N))
    req((L/8).hi<Q(197,1000).lo,'unprojected')
def slope(i):
    for j,a in [(1250,213),(1300,222),(1350,226),(1400,230),
                (1500,231),(1550,227),(1600,223),(1650,217),
                (1700,211),(1750,205),(1800,196),(1850,184),
                (1900,172),(1950,160),(2001,145)]:
        if i<j:return Q(a,1000)

from functools import lru_cache
@lru_cache(None)
def MaxVolume(d):
    D=X[d]
    K=240
    Qmax=I(0)
    ct=[-x.c.hi for x in X]
    req(all(a<=b for a,b in zip(ct,ct[1:])), "cosine grid")
    for i in range(K):
        a,b=Q(i,K),Q(i+1,K)
        j=min(N,bisect_right(ct,-(a*D.c).lo))
        Qmax+=X[j].h*((2*b*b-b*b*b*b)-(2*a*a-a*a*a*a))
    u=I(min(S,(Qmax*D.s/M).hi))
    t=(1-(1-u).sqrt()).sqrt()
    return (D.r/(2*L)+(3*t-t*t*t)/4)*M
def inradius(low):
    l,h=0,N
    while l+1<h:
        d=(l+h)//2
        if MaxVolume(d).hi<low.lo:l=d
        else:h=d
    req(l>0 and MaxVolume(l).hi<low.lo,'lower radius',low)
    return l
def prep(i,j,cap,lower=0):
    u=I(min(z.u.lo for z in Z[i:j]),max(z.u.hi for z in Z[i:j]))
    req(u.lo>0 and 4*u.lo*u.lo>S*S,'positive residual',i)
    p=slope(i)
    if i<=1200:
        k=X[i].e*u-2*X[i].g*X[i].p
        chord=((X[N].G-X[i].G)*u+X[N].B-X[i].B)/(M-X[i].Y)
        p=I(max(k.hi,chord.hi))
    req(p.lo>0,"mean slope")
    low=S
    for h,z in enumerate(Z):
        a,b=X[h:h+2]
        diff=(X[i].G-b.G)*u+(X[i].B-b.B)
        low=min(low,(a.Y+diff/p).lo)
    low=max(low,X[lower].Y.lo)
    t=bisect_right(Ymax,low)-1
    req(t>0,'mean',i,t)
    b=cap.lo
    for z in Z[t:j]:
        deriv=z.e*u-z.wp-z.Hw
        if deriv.lo<0:
            b=min(b,(down(deriv)/down(z.H)).lo)
        elif z.H.hi>0:
            b=min(b,(down(deriv)/up(z.H)).lo)
    return u,t,I(b),I(low)
def large(i,j,lower=0,upper=2000):
    u,t,b,low=prep(i,j,Q(12,100),lower)
    j=min(j,upper)
    d=inradius(low)
    req(d>0 and b.lo>=0,'large premise',i,d,b)
    maximum=0
    numerator=I(0)
    bound=100*S
    for h in range(d,N):
        z=Z[h]
        W=z.w+b
        c=z.s/X[d].s
        C=z.A*z.ss*(1+c+6*z.h*z.h*(c-1))/10
        bound=min(bound,(W/C).lo)
        curvature=(u*z.ep-z.wpp-z.H*z.wp+z.cf*W)/(2*z.A)
        maximum=max(maximum,curvature.hi)
        if h>=j:
            a,q=X[h].Y,X[h+1].Y
            numerator=numerator+I(maximum)*(q-a)*(2*M-a-q)
    loss=maximum if j==N else (numerator/((M-X[j].Y)*(M-X[j].Y))).hi
    req(loss<bound,'large coefficient',i,d,b,I(loss),I(bound))
    return d,I(bound-loss)

def params(i):
    for j,b,B,H,alpha in [
            (900,0,0,450,420),(1050,0,0,550,420),
            (1200,0,60,980,450),(1300,0,70,1050,450),
            (1400,0,80,1160,450),(1500,0,89,1220,470),
            (1550,0,93,1350,500),(1600,0,100,1500,500),
            (1650,0,108,1700,500),(1700,8,110,1720,500),
            (1750,8,110,1720,500),(1790,14,145,2400,500),
            (1820,28,160,2600,500),(1840,35,170,2900,500)]:
        if i<j:return [Q(x,1000) for x in (b,B,H,alpha)]

def bounds(u,b,B,H,alpha):
    grad=Q(152,1000) if B.lo>0 else Q(197,1000)
    bias=up(H/(10 if B.lo>0 else 4))
    delta=B*B/(4*alpha)
    rows=[]
    for h,z in enumerate(Z):
        if h<2:
            rows.append((0,0))
            continue
        f1=alpha*z.w+delta
        f2=z.w+b
        f=I(max(f1.lo,f2.lo),max(f1.hi,f2.hi))
        fp=z.wp if f1.hi<f2.lo else alpha*z.wp if f2.hi<f1.lo else hull(alpha*z.wp,z.wp)
        Phi=I(max(0,(f-B*z.g).lo))
        top=up(z.A)
        if (top*Phi).hi<=(H*grad*grad).lo:
            slope=Phi/(up(z.s)*grad)
        elif Phi.lo>0:
            inner=H*(2*Phi-H*grad*grad/top)/top
            slope=inner.sqrt()/up(z.s)
        else: slope=I(0)
        curvature=(u*z.ep-z.wpp-z.H*fp+z.cf*f)/(2*z.A)
        rows.append(((curvature+bias).hi,slope.lo))
    return rows

def mesh(rows):
    knots=list(range(3,40))+list(range(40,N,stride))+[N]
    xs=[0]+[X[i].Y.lo for i in knots[:-1]]+[M.hi]
    req(all(x<y for x,y in zip(xs,xs[1:])),'grid')
    data=[(0,0)]
    for l,r in zip(knots,knots[1:]):
        data.append((max(x[0] for x in rows[l-1:r]),min(x[1] for x in rows[l-1:r])))
    U=[0]
    V=[0]
    W=[0]
    for k,(c,p) in enumerate(data):
        x,y=xs[k:k+2]
        U.append(U[-1]+2*c*(y-x))
        V.append(V[-1]+c*(y-x)*(y+x))
        W.append(W[-1]+p*(y-x))
    return xs,data,U,V,W

def verify(i,j,pars,upper=2000):
    bcap,B,H,alpha=pars
    u,t,b,low=prep(i,j,bcap)
    req(0<u.lo<=u.hi<=S and -S//2<b.lo<=b.hi<S//2 and 0<alpha.lo<=alpha.hi<S and 0<=B.lo<=B.hi<=S//4 and 0<H.lo<=H.hi<=3*S,'parameters')
    req((X[t].w*(1-alpha)+b-B*B/(4*alpha)).lo>0,'cutoff',i,t,b)
    rows=bounds(u,b,B,H,alpha)
    xs,data,U,V,W=mesh(rows)
    lo,hi=bisect_right(xs,low.lo)-1,bisect_right(xs,X[j].Y.hi)-1
    hi=min(hi,bisect_right(xs,X[upper].Y.hi)-1)
    n=len(data)
    req(3<=lo<=hi<n,'mean-range',i)
    eps=(10*X[3].r*X[3].r*X[3].r*X[3].r).hi*S*S
    left,right=0,0
    for a in range(lo,hi+1):
        v0,v1=xs[a:a+2]
        ca,pa=data[a]
        for h,(ch,ph) in enumerate(data):
            y0,y1=xs[h:h+2]
            if abs(h-a)<=2:
                near=data[min(a,h):max(a,h)+1]
                c=max(z[0] for z in near)
                req(c<=min(z[1] for z in near),'near',i,t,b,a,h,I(c))
                left=max(left,-(-max(c,0)*(v1-y0)//S))
                right=max(right,-(-max(c,0)*(y1-v0)//S))
                continue
            err=(max(0,pa-ca)*(v1-v0)**2+max(0,ph-ch)*(y1-y0)**2+3)//4
            es=(max(0,-ca)*(v1-v0)**2+max(0,-ch)*(y1-y0)**2+3)//4
            if h==0:
                err+=eps
                es+=eps
            for k in (a,a+1):
                for l in (h,h+1):
                    y=xs[l]
                    diff=y-xs[k]
                    num=y*(U[l]-U[k])-(V[l]-V[k])
                    gap=diff*(W[l]-W[k])-num-err
                    req(gap>=0,'covariance',i,t,b,a,h,I(xs[k]),I(y),I(gap//(diff*diff)))
                    need=-(-(num+es)//(abs(diff)*S))
                    if diff<0:left=max(left,need)
                    else:right=max(right,need)
    if B.lo>0:
        req(((I(left)+I(right))*Q(345,1000)).hi<=B.lo,'span',i,t,b,B,I(left+right))
    return t,b,I(left+right)
if __name__=='__main__':
    green_bound()
    small()
    failures=0
    for i in range(J0,N,BLOCK):
        j=min(i+BLOCK,N)
        try:
            if i<1650:
                result=verify(i,j,params(i))
            elif i<end:
                t=prep(i,j,Q(12,100))[1]
                result=verify(i,j,params(i),1620) if t<1620 else None
                for left in range(1620,j,20):
                    if left+20<t: continue
                    result=large(i,j,left,left+20)
            else:
                result=large(i,j)
            if i%50==0: print('OK',i,result)
        except ValueError as error:
            print('ERROR',error)
            failures+=1
    req(not failures,'failed blocks',failures)
    print('S^5 certificate OK')
