"""Arb inputs for the five-point phase box test.
Output is an integer table, one row per knot. See the corresponding derivation in the paper.
"""
from frob_phase import R, ctx, harmonic, moment
import ab_weights as ab
from functools import lru_cache
import sys

if not __debug__:
    raise RuntimeError("enable assertions")
ctx.threads=1
ctx.prec=192
S=1024
N=8192
L=2048
M=1<<36
pi=R.pi()
TH=pi*2/5
n=5
A=R(588)/100
P=[R(0),R(0),R(360)/100,R(208)/100]
ALPHA=R(27)/1000
BETA=R(22)/1000
LOCAL=R(1)/128
log=lambda *args: print(*args,file=sys.stderr,flush=True)


def floor(z):
    return int((z*M).lower().floor().unique_fmpz())


def ceil(z):
    return -floor(-z)


@lru_cache(None)
def lower():
    diag=sum(2*n**6*j*(moment(n*j-1)-moment(n*j+1)) for j in range(1,33))
    assert diag>A
    for k in (2,3):
        assert harmonic(n,k)>P[k]
    log('A, P lower',A,*P[2:])
    C=R(0)
    K=R(0)
    v=[]
    for i in range(12*S):
        t,u=R(i)/S,R(i+1)/S
        X=(t/n).sinh()**2
        y=(-2*t/n).exp()
        f=((1-y)*ab.vals(0,y)[0]/ab.u*n)**2/2*(-2*u/n).exp() if i else R(0)
        if i>1:
            z=K*n*(2*t/n).sinh()/(4*S*u.sinh()**2)
            assert z>0
            v.append((z,X))
        K+=16*(C+f/(2*S))/S
        C+=f/S
    total=sum(z for z,x in v)
    log('step function total',total.str(9))
    assert total<7
    tg=[]
    for j in range(129):
        d=R(j)/128
        a=b=R(0)
        for z,X in v:
            w=z*X/(X+d)
            a+=w
            b+=w/(X+d)
        tg.append((a,b,d))

    def iv(y):
        j=min(128,max(0,round(float(y)*128)))
        a,b,d=tg[j]
        p=a-b*(y-d)
        assert p>0
        return p

    return iv


def coeff(k,mode=0):
    d=(TH*k/2).sin()**2
    h=[]
    for j in range(1,L+1):
        l,r=R(j-1)/L,R(j)/L
        z=min(r,max(l,1-2*d))
        den=((1-z)**2+4*z*d)**2
        a,b=(1+r)*(1+r**5)/(1+l+l*l+l**3+l**4),1-l*l
        m=max((a/ALPHA).upper(), (b/BETA).upper()) if mode==0 else (a if mode==1 else b)
        h.append(ceil(4*r*m/(5*den)))
    return h


def local(C):
    iv=lower()
    Bs=[]
    F=[]
    for k in (1,2):
        z=[((k+u)*TH/2).sin()**2 for u in (-LOCAL,LOCAL)]
        dmin=min(z0.lower() for z0 in z)
        dmax=max(z0.upper() for z0 in z) if k!=3 else R(1)
        v=iv(dmax)*(pi*(1-(pi*LOCAL)**2/6))**2/((R(25)/2)*dmax)
        
        d1=TH/2*abs((k*TH).sin())
        d2=TH**2/2*(k*TH).cos()
        a=-d2/2+LOCAL*TH**3/12
        b=(d1+LOCAL*(abs(d2)/2+LOCAL*TH**3/12))**2
        h=[]
        for j,w in enumerate(C[k-1],1):
            r=R(j)/L
            h.append(max(R(0),(R(w)/M*(a+b*4*r/((1-r)**2+4*r*dmin))).upper()))
        log('local',k,'F lower',v.str(10),'phase upper',max(h).str(10))
        Bs.append(h)
        F.append(v.lower())
    def circ(row):
        a,b=row
        c,d=(5-R(5).sqrt())/2,(5+R(5).sqrt())/2
        return [c*a+d*b,d*a+c*b]
    B=[max(x.upper() for x in c) for c in zip(*(circ(r) for r in zip(*Bs)))]
    beta=max(B)*5/4*LOCAL**2/A
    assert (1-(3*beta/10).sqrt())**2>R(".97")
    q=[x-R(".97")*y for x,y in zip(B,circ(F))]
    f=(max(q)/A).sqrt()
    # On class two retain both aliased moment charges.
    c2=2*P[2]+9*P[3]/2-(P[2]-3*P[3]/2)**2/(A+(P[2]+P[3])/2)
    eps=LOCAL/2*(2*A*(TH*f+TH**2)**2+sum(P[k]*(k*TH*f+(k*TH)**2)**2 for k in (2,3))).sqrt()/min(A,c2).sqrt()
    assert TH>eps
    log('price local deficit and limits',q,(TH-eps)**2*A,(TH-eps)**2*c2)
    assert q[0]<(TH-eps)**2*A
    assert q[1]<(TH-eps)**2*c2
def write():
    C=[coeff(k) for k in (1,2)]
    local(C)
    iv=lower()
    d0=(TH*7/32).sin()**2
    f2=R(7)/((R(25)/2)*d0)*(2*pi*pi+4*pi*TH/d0.sqrt()+7*TH**2/d0)
    m2=TH**2/2/(10*BETA*d0*d0)
    log('derivative constants',f2.str(9),m2.str(9))
    
    assert f2<2000 and m2<750
    print(N,L,M)
    for k in (1,2):
        print(floor(TH/2*(TH*k).sin()),ceil(TH/2*(TH*k).sin()))
        for mode in (1,2):
            print(*coeff(k,mode))
    for j in range(n*N):
        g=R(j)/N
        c,s=(TH*g).cos(),(TH*g).sin()
        d=(1-c)/2
        b=0
        if 7*N//16<=j<=5*N-7*N//16:
            h=(pi*g).sin()
            b=max(0,floor(h*h*iv(d)/((R(25)/2)*d)))
        def knot(x):
            m=floor(x)
            assert R(m)<=M*x<=R(m+1)
            return m
        if 4*j%(5*N)==0:
            i=4*j//(5*N)
            c,s=R([1,0,-1,0][i]),R([0,1,0,-1][i])
            d=(1-c)/2
        print(knot(c),knot(s),knot(d),b)
    log('table ready')


if __name__=="__main__":
    write()

