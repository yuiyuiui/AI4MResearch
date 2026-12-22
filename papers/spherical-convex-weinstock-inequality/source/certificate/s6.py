"""S^6 certificate using exact intervals from s3.py."""
from s3 import S,I,L,Q,up,down,hull,req,N,X as base
from bisect import bisect_right
M=Q(8,15)
J0=650
split=1370
end=1650
BLOCK=10
stride=3
class Node:
    def __init__(self,i):
        x=base[i]
        self.r,self.s,self.c=r,s,c=x.r,x.s,x.c
        self.Y=y=(8-15*c+10*c*c*c-3*c*c*c*c*c)/15
        self.A=A=s*s*s*s*s
        self.h=h=y/(A*s) if i else Q(1,6)
        self.g=g=h*s
        self.p=p=1-5*c*h
        self.w=w=g*g
        self.e=p*p+5*h*h
        self.G=y*p
        self.W=A*w
        self.B=2*(8*(r-s)/15-4*s*s*s/45-A/25)-2*self.W
        self.u=g/p

def build_cell(i):
    a,b=X[i:i+2]
    z=Cell()
    for name in ('s','c','Y','A','h','g','p','w','e','G','W'):
        setattr(z,name,hull(getattr(a,name),getattr(b,name)))
    s,c,p,h=z.s,z.c,z.p,z.h
    z.wp=2*z.g*p
    z.Hw=5*c*s*h*h
    if i<160:
        pp=I(0,(5*h*s).hi)
        hp=I(0,(h*s/c).hi)
    else:
        pp=5*(h-c*p)/s
        hp=(p-c*h)/s
    z.ep=2*p*pp+10*h*hp
    z.wpp=2*(p*p+z.g*pp)
    z.du=1-z.g*pp/(p*p)
    z.u=a.u+I(0,(b.r-a.r).hi)*z.du
    z.ss=s*s
    if i>0:
        z.H=5*c/s
        z.cf=I(5*S)/z.ss
    return z

class Cell: pass

X=[Node(i) for i in range(N+1)]
Ymax=[x.Y.hi for x in X]
req(all(a.Y.hi<b.Y.lo for a,b in zip(X,X[1:])), "volume mesh")
Z=[build_cell(i) for i in range(N)]

def small():
    v=Q(460,1000)
    limit=950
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

from functools import lru_cache
from s5 import X as four
from bisect import bisect_left
# Step upper bounds, normalized at the end.
def radial_kernel():
    rows=[]
    for i in range(N):
        s=Z[i].s
        f=hull(four[i].Y,four[i+1].Y)/(3*L/4)
        z=Q(426,1000)*s*s*s*s*s/(3*L/4)
        rows.append(max(abs((f-z).lo),abs((f-z).hi))+max(abs((1-f-z).lo),abs((1-f-z).hi)))
    req((I(sum(rows))*L/(10*N)).hi<=Q(1245,10000).lo,'Green constant')
    req((4*Q(355,1000)*6/(15*L)).hi<=Q(362,1000).lo,'moment')
    req((L/10).hi<Q(158,1000).lo,'unprojected')
    return rows
weights=radial_kernel()
tans=[(x.s/x.c).lo for x in X[:-1]]
@lru_cache(None)
def green(d):
    if d==0:return Q(1245,10000)
    coef=I(0)
    D=up(X[d].c/X[d].s)
    # Use exact fractions for all z endpoints.
    bins=80
    den=bins**4
    for i in range(0,N,10):
        slope=(2*D*X[i+10].s).hi
        num=0
        for j in range(1,bins+1):
            h=bisect_left(tans,-(-slope*j//bins))
            w=2*bins*bins*(2*j-1)-(j**4-(j-1)**4)
            num+=w*(M-X[N-h].Y).hi
        coef+=I(sum(weights[i:i+10]))*(I(num)/den)
    return up(3*coef*L/(16*N))
def slope(i):
    for j,a in [(1250,240),(1350,248),(1450,249),(1550,242),
                (1600,235),(1650,226),(1700,211),(1750,205),(1800,196),
                (1850,184),(1900,172),(1950,160),(2001,145)]:
        if i<j:return Q(a,1000)
ct=[-x.c.hi for x in X]
# Projection cut u=sin(angle). Its moments on the half-sphere.
def primitive(x):
    c=x.c
    return 1-c*c*c*c*c
cut=[primitive(x).lo for x in X]
req(all(a<=b for a,b in zip(cut,cut[1:])), "moment grid")
req(all(a<=b for a,b in zip(ct,ct[1:])), "cosine grid")
req(all(a<=b for a,b in zip(tans,tans[1:])), "tangent grid")
@lru_cache(None)
def MaxVolume(d):
    D=X[d]
    Qmax=I(0)
    for a,b in zip(X[::5],X[5::5]):
        j=min(N,bisect_right(ct,-(a.s*D.c).lo))
        Qmax+=X[j].h*(primitive(b)-primitive(a))
    u=min(S,(Qmax*D.s/M).hi)
    l=bisect_left(cut,u)
    return (D.r/(2*L)+(four[N].Y-four[N-l].Y)/(3*L/4))*M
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
    req(u.lo>0 and 5*u.lo*u.lo>S*S,'positive residual',i)
    p=slope(i)
    if i<=1300:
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
def by_mean(i,j,cap):
    mu=min((-z.du/(up(z.H)*up(z.A))).lo for z in Z[i:])
    req(mu>=0,'decreasing inverse eigenvalue',i,I(mu))
    b=I(min(cap.lo,(X[i].G*I(mu)).lo))
    return up(X[i].u),i,b,down(X[i].Y)
def params(i):
    for j,b,B,H,alpha in [
            (780,0,0,450,400),(900,0,0,600,400),(1020,0,68,1150,420),
            (1100,0,72,1250,450),(1200,0,76,1350,450),
            (1250,0,80,1450,450),(1300,0,85,1510,450),
            (1350,0,88,1570,470),(1400,0,93,1710,470),
            (2001,0,91,1600,470)]:
        if i<j:return [Q(x,1000) for x in (b,B,H,alpha)]
def mp(i):
    for j,b,B,H in [(1420,0,101,2170),(1460,0,106,2350),(1500,0,111,2540),
                    (1540,0,116,2750),(1580,0,121,2880),(1620,0,125,3040),
                    (1630,0,130,3210),(1640,0,135,3580),(1650,0,131,3440)]:
        if i<j:return [Q(x,1000) for x in (b,B,H,500)]
def bounds(u,b,B,H,alpha,d,angular):
    grad=green(d//10*10) if B.lo>0 else Q(158,1000)
    bias=up(H/(12 if B.lo>0 else 5))
    sd=X[d].s
    delta=B*B/(4*alpha)
    rows=[]
    for h,z in enumerate(Z):
        if h<2 or h+5<d:
            rows.append((0,0))
            continue
        if angular:
            cap=up(z.s/sd)
            C=z.A*z.ss*(1+cap+7*z.h*z.h*(cap-1))/12
            p=((z.w+b)/C).lo
            curvature=(u*z.ep-z.wpp-z.H*z.wp+z.cf*(z.w+b))/(2*z.A)
            rows.append((curvature.hi,p))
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
        if d>0 and h>=d:
            cap=up(z.s/sd)
            x=H*grad*grad
            if (x-top*Phi*(cap-1)).lo>=0:
                slope=2*(H*Phi/(top*(1+cap))).sqrt()/up(z.s)
            elif (x-top*Phi*(cap-1)).hi<=0 and (x-top*Phi*(1-I(S)/cap)).lo>=0:
                slope=((cap-1)*Phi+x/top)/((cap*cap-1).sqrt()*up(z.s)*grad)
        curvature=(u*z.ep-z.wpp-z.H*fp+z.cf*f)/(2*z.A)
        rows.append(((curvature+bias).hi,slope.lo))
    if angular:
        p=min(row[1] for row in rows[d:])
        req(p>0,'angle cap',d)
        return [(c,p) for c,_ in rows]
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

def verify(i,j,pars,by_t=False,angular=False):
    bcap,B,H,alpha=pars
    u,t,b,low=by_mean(i,j,bcap) if by_t else prep(i,j,bcap)
    upper=j if by_t else split
    if not by_t and t>=split: return ('covered',t)
    d=inradius(low) if by_t else 0
    req(0<u.lo<=u.hi<=S and -S//2<b.lo<=b.hi<S//2 and 0<alpha.lo<=alpha.hi<S and 0<=B.lo<=B.hi<=S//4 and 0<=H.lo<=H.hi<=5*S,'parameters')
    req((X[t].w*(1-alpha)+b-B*B/(4*alpha)).lo>0,'cutoff',i,t,b)
    rows=bounds(u,b,B,H,alpha,d,angular)
    xs,data,U,V,W=mesh(rows)
    lo,hi=bisect_right(xs,low.lo)-1,bisect_right(xs,X[j].Y.hi)-1
    hi=min(hi,bisect_right(xs,X[upper].Y.hi)-1,len(data)-1)
    n=len(data)
    req(3<=lo<=hi<n,'mean-range',i)
    eps=(10*X[3].r*X[3].r*X[3].r*X[3].r*X[3].r).hi*S*S
    left,right=0,0
    for a in range(lo,hi+1):
        v0,v1=xs[a:a+2]
        ca,pa=data[a]
        for h,(ch,ph) in enumerate(data):
            y0,y1=xs[h:h+2]
            if d and y1<=X[d].Y.lo and h+1<n: continue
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
        req(((I(left)+I(right))*Q(362,1000)).hi<=B.lo,'span',i,t,b,B,I(left+right))
    return t,b,I(left+right),d
def full(start=J0,top=N,do_ball=True,do_mean=True):
    failures=0
    if do_ball:
        if start==J0:small()
        for i in range(start,top,10):
            try:
                z=verify(i,i+10,params(i))
                if i%50==0: print('R',i,z)
            except ValueError as e:
                failures+=1
                print('ERROR R',e)
    if do_mean:
        for i in range(max(split,start),top,10):
            try:
                z=verify(i,i+10,mp(i),True) if i<end else verify(i,i+10,[Q(22,100),I(0),I(0),Q(1,2)],True,True)
                if i%50==0:print('t',i,z)
            except ValueError as e:
                failures+=1
                print('ERROR t',e)
    req(not failures,'failed blocks',failures)
if __name__=='__main__':
    full()
    print('S^6 certificate OK')
