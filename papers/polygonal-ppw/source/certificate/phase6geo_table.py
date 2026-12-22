"""Arb inputs for the six-point phase box test.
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
TH=pi/3
n=6
A=R(631)/100
P=[R(0),R(0),R(985)/10,R(159)/10,R(241)/100]
ALPHA=R(35)/1000
BETA=R(24)/1000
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
    for k in (2,3,4):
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
    d=R([0,1,3,4][k])/4
    h=[]
    for j in range(1,L+1):
        l,r=R(j-1)/L,R(j)/L
        z=min(r,max(l,1-2*d))
        den=((1-z)**2+4*z*d)**2
        a,b=(1+r**6)/(1+l*l+l**4),1-l*l
        m=max((a/ALPHA).upper(), (b/BETA).upper()) if mode==0 else (a if mode==1 else b)
        h.append(ceil(2*r*m/(3*den)))
    return h


def local(C):
    iv=lower()
    B=[R("9.98"),R("1.36"),R(".75")]
    F=[R("5.9"),R("1.05"),R(".65")]
    for k in (1,2,3):
        z=[((k+u)*TH/2).sin()**2 for u in (-LOCAL,LOCAL)]
        dmin=min(z0.lower() for z0 in z)
        dmax=max(z0.upper() for z0 in z) if k!=3 else R(1)
        v=iv(dmax)*(pi*(1-(pi*LOCAL)**2/6))**2/(18*dmax)
        assert v>F[k-1]
        d1=TH/2*abs((k*TH).sin())
        d2=TH**2/2*(k*TH).cos()
        a=-d2/2+LOCAL*TH**3/12
        b=(d1+LOCAL*(abs(d2)/2+LOCAL*TH**3/12))**2
        h=R(0)
        for j,w in enumerate(C[k-1],1):
            r=R(j)/L
            h=max(h,(R(w)/M*(a+b*4*r/((1-r)**2+4*r*dmin))).upper())
        log('local',k,'F lower',v.str(10),'phase upper',h.str(10))
        assert h<B[k-1]
    def circ(row):
        a,b,c=row
        return [a+3*b+2*c,3*(a+b),4*a+2*c]
    assert max(circ(B))<R("41.5")
    beta=R("41.5")*6/4*LOCAL**2/A
    assert (1-(beta/3).sqrt())**2>R(".97")
    q=[x-R(".97")*y for x,y in zip(circ(B),circ(F))]
    log('deficit eigenvalues',*(x.str(8) for x in q))
    assert max(q)<A*R("1.67")**2
    assert max(z*(1/A+c)/(i*i) for i,(z,c) in enumerate(zip(q,[0,2/P[2],1/P[3]]),1))<R(".90")
    loss=LOCAL/2*sum((1 if k==3 else 2)*(k*TH*R("1.67")+(k*TH)**2)**2 for k in (1,2,3)).sqrt()
    assert TH>loss
    assert (TH-loss)**2>R(".90")
    log('local response constant',((TH-loss)**2).str(10))


def write():
    C=[coeff(k) for k in (1,2,3)]
    local(C)
    iv=lower()
    d0=(TH*7/32).sin()**2
    f2=R(7)/(18*d0)*(2*pi*pi+4*pi*TH/d0.sqrt()+7*TH**2/d0)
    m2=TH**2/2/(12*BETA*d0*d0)
    log('derivative constants',f2.str(9),m2.str(9))
    assert f2<2000 and m2<750
    print(N,L,M)
    for k in (1,2,3):
        print(floor(TH/2*(TH*k).sin()),ceil(TH/2*(TH*k).sin()))
        for mode in (1,2):
            print(*coeff(k,mode))
    for j in range(n*N):
        g=R(j)/N
        c,s=(TH*g).cos(),(TH*g).sin()
        d=(1-c)/2
        b=0
        if 7*N//16<=j<=6*N-7*N//16:
            h=(pi*g).sin()
            b=max(0,floor(h*h*iv(d)/(18*d)))
        print(floor(c),floor(s),floor(d),b)
    log('table ready')


if __name__=="__main__":
    write()
