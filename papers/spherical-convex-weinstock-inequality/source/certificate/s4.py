"""S^4 certificate using exact intervals from s3.py."""
from s3 import S,I,L,Q,up,down,hull,req,N,X as base
from bisect import bisect_right
M=Q(2,3)
J0=930
end=1850
BLOCK=10
stride=5
class Node:
    def __init__(self,i):
        x=base[i]
        self.r,self.s,self.c=r,s,c=x.r,x.s,x.c
        self.Y=y=(2-3*c+c*c*c)/3
        self.A=A=s*s*s
        self.h=h=y/(A*s) if i else Q(1,4)
        self.g=g=h*s
        self.p=p=1-3*c*h
        self.w=w=g*g
        self.e=p*p+3*h*h
        self.G=y*p
        self.W=A*w
        self.B=2*((2*r-2*s)/3-A/9)-2*self.W
        self.u=g/p

def build_cell(i):
    a,b=X[i:i+2]
    z=Cell()
    for name in ('s','c','Y','A','h','g','p','w','e','G','W'):
        setattr(z,name,hull(getattr(a,name),getattr(b,name)))
    s,c,p,h=z.s,z.c,z.p,z.h
    z.wp=2*z.g*p
    z.Hw=3*c*s*h*h
    if i<160:
        pp=I(0,(3*h*s).hi)
        hp=I(0,(h*s/c).hi)
    else:
        pp=3*(h-c*p)/s
        hp=(p-c*h)/s
    z.ep=2*p*pp+6*h*hp
    z.wpp=2*(p*p+z.g*pp)
    z.u=a.u+I(0,(b.r-a.r).hi)*(1-z.g*pp/(p*p))
    z.ss=s*s
    if i>0:
        z.H=3*c/s
        z.cf=I(3*S)/z.ss
    return z

class Cell: pass

X=[Node(i) for i in range(N+1)]
Ymax=[x.Y.hi for x in X]
req(all(a.Y.hi<b.Y.lo for a,b in zip(X,X[1:])), "volume mesh")
Z=[build_cell(i) for i in range(N)]

def small():
    v=Q(612,1000)
    limit=1100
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
        theta=hull(X[i].r,X[i+1].r)
        f=(theta-s*c)/(2*L)
        z=Q(52,100)*Z[i].A/L
        val+=I(max(abs((f-z).lo),abs((f-z).hi))+max(abs((1-f-z).lo),abs((1-f-z).hi)))
    req((val*L/(4*N)).hi<Q(3,10).lo,'Green constant')
    req((Q(39,100)*4/(3*L)).hi<Q(332,1000).lo,'first moment')
def slope(i):
    for j,a in [(990,100),(1040,115),(1090,133),(1150,142),(1210,160),
                (1280,177),(1350,190),(1450,201),(1650,207),(1720,199),
                (1800,190),(1850,180),(1900,174),(1960,164),(2001,155)]:
        if i<j:return Q(a,1000)
def prep(i,j,cap):
    u=I(min(z.u.lo for z in Z[i:j]),max(z.u.hi for z in Z[i:j]))
    req(u.lo>0 and 3*u.lo*u.lo>S*S,'positive residual',i)
    p=slope(i)
    if i<=1250:
        k=X[i].e*u-2*X[i].g*X[i].p
        chord=((X[N].G-X[i].G)*u+X[N].B-X[i].B)/(M-X[i].Y)
        p=I(max(k.hi,chord.hi))
    req(p.lo>0,"mean slope")
    low=S
    for h,z in enumerate(Z):
        a,b=X[h:h+2]
        diff=(X[i].G-b.G)*u+(X[i].B-b.B)
        low=min(low,(a.Y+diff/p).lo)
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
def large(i,j):
    u,t,b,low=prep(i,j,Q(12,100))
    radius=down((2*L)*(low/M-Q(1,2)))
    d=bisect_right([x.r.hi for x in X],radius.lo)-1
    req(d>0 and b.lo>=0,'large premise',i,d,b)
    maximum=0
    numerator=I(0)
    bound=100*S
    for h in range(d,N):
        z=Z[h]
        W=z.w+b
        c=z.s/X[d].s
        C=z.A*z.ss*(1+c+5*z.h*z.h*(c-1))/8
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
            (1120,0,0,350,450),(1300,0,0,500,500),
            (1420,0,65,650,500),(1550,0,90,950,500),
            (1630,0,110,1150,500),(1690,10,128,1400,500),
            (1740,25,142,1600,500),(1760,40,155,1900,500),(1780,40,165,1900,500),
            (1800,52,172,1900,500),(1820,52,162,1900,500),(1840,85,180,2220,500),(1850,85,200,2650,500)]:
        if i<j:return [Q(x,1000) for x in (b,B,H,alpha)]

def bounds(u,b,B,H,alpha):
    grad=Q(2,10) if B.lo>0 else Q(262,1000)
    bias=up(H/(8 if B.lo>0 else 3))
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

def verify(i,j,pars):
    bcap,B,H,alpha=pars
    u,t,b,low=prep(i,j,bcap)
    req(0<u.lo<=u.hi<=S and -S//2<b.lo<=b.hi<S//2 and 0<alpha.lo<=alpha.hi<S and 0<=B.lo<=B.hi<=S//4 and 0<H.lo<=H.hi<=3*S,'parameters')
    req((X[t].w*(1-alpha)+b-B*B/(4*alpha)).lo>0,'cutoff',i,t,b)
    rows=bounds(u,b,B,H,alpha)
    xs,data,U,V,W=mesh(rows)
    lo,hi=bisect_right(xs,low.lo)-1,bisect_right(xs,X[j].Y.hi)-1
    n=len(data)
    req(3<=lo<=hi<n,'mean-range',i)
    eps=(10*X[3].r*X[3].r*X[3].r).hi*S*S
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
        req(((I(left)+I(right))*Q(332,1000)).hi<=B.lo,'span',i,t,b,B,I(left+right))
    return t,b,I(left+right)
if __name__=='__main__':
    green_bound()
    small()
    failures=0
    for i in range(J0,N,BLOCK):
        j=min(i+BLOCK,N)
        try:
            result=verify(i,j,params(i)) if i<end else large(i,j)
            if i%50==0: print('OK',i,result)
        except ValueError as error:
            print('ERROR',error)
            failures+=1
    req(not failures,'failed blocks',failures)
    print('S^4 certificate OK')
