"""Check a regular polygon Hessian by a sufficient one-sided bound."""
from disk_forms import *
from pathlib import Path
import sys,json,time,resource
import flint
if not __debug__:
    raise RuntimeError("Assertions are required")
def sym_err(x):
    return R(0,x.upper())

def show(*xs):
    print(*(x.str(9) if isinstance(x,R) else x for x in xs),flush=True)

def times(label):
    show(label,'elapsed',round(time.monotonic()-start,2),'maxrss',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)

def rad(f):
    return {k:p*Poly([1,0,-1])**2 for k,p in f.items()}

def positive_sqrt_bound(x):
    assert x.upper()>=0
    return x.upper().sqrt().upper()

def reg(z,op=0):
    n=S.n
    p=product(z.f,z.f)
    def value(k,z,m,C):
        return S.form(1,R(0),R(0),k,'1',z,m,C)
    Q=value(1,p,2,z.sup**2)
    lam=Q.mid()
    norm2=value(2,rad(p),4,z.sup**2)+2*lam*value(1,rad(product(z.f,z.d)),3,z.ld*z.sup)+lam**2*dot(rad(z.d),z.d)
    error=positive_sqrt_bound(norm2)
    gap=lam-R('1.44')/[30,49][op]
    assert gap>0
    s=error/gap
    assert 0<s<R('.05')
    ev=Q+sym_err(error**2/(Q-R('1.44')/[30,49][op]))
    z.eps=R('1.001')*s
    z.Q=ev
    z.spin=op
    z.angular=dot(divided(ang(spin(z.f,-op))),ang(spin(z.f,-op)))
    assert z.angular>0
    z.ang=z.angular.sqrt()
    show('reg',op,'Q',Q,'res',error,'energy error',z.eps,'ev',ev,'periodic norm',z.ang)
    times('reg')
    return z

def startcheck(fn,P,bits):
    global S,q,U,V,n,ctx,start
    start=time.monotonic()
    ctx.prec=bits
    ctx.threads=1
    q=json.loads(Path(fn).read_text(),parse_float=R)
    n=q['n']
    show(fn,P,ctx.prec,flint.__version__)
    S=Forms(n,P)
    U=reg(Vector(n,0,q['u'],True))
    V=reg(Vector(n,1,q['v'],True),1)


def supbounds(n,j,d,a):
    # On the final dyadic subinterval bound h^(2-4/n) |log h|^k
    # at the upper endpoint of h=1-r^n, for k up to two.
    D,A=abs(d),abs(a)
    def eval_one(l,r,last=False):
        h=1-l**n
        if not last:
            hmin=1-r**n
            geom=(1-l**(2*j))/(1-l**n) if l>0 else R(1)
            # For 2j<=n this ratio is nonincreasing.
            geo2=(1-l**j)/(1-l**n)
            log=(-hmin.log())/r**n
            base=(1-l*l)**2/hmin**(R(4)/n)
        else:
            assert (2-R(4)/n)*(-h.log())>=2
            geom=geo2=R(1)
            log=(-h.log())/l**n
            base=h**(2-R(4)/n)
        y=(r**(2*j)+R(n)/(n-j))*r**(n-j)*log*A/n
        sa=2*abs(d+a/j)*r**j+2*D*geom*r**(n-j)+2*y
        sd=2*(n*D*geo2**2*r**(n-j)+A*geom*r**(n-j)+j*y)
        return (base*sa).upper(), (base*(sa*sa/2+sd)).upper()
    # Use point balls only at dyadic endpoints.
    cuts=[(R(i)/256,R(i+1)/256,False) for i in range(255)]
    for k in range(8,13):
        cuts.extend((1-R(32-i)/2**(k+5),1-R(31-i)/2**(k+5),False) for i in range(16))
    cuts.append((1-R(1)/2**13,R(1),True))
    return tuple(max(x) for x in zip(*(eval_one(*cut) for cut in cuts)))

def certificate(j,d,a):
    # d,a are the real parameters of the complex path. H and F are linear in both.
    # The physical displacement is d times exp(ij theta).
    d,a=R(d),R(a)
    def b(op,z,C,p=1,K=2,shift=0):
        return S.form(j,d,a,p,op,z,K,C,shift)
    def mass(z):
        p=product(z.f,z.f)
        return b("A2",p,z.sup**2)/2+d*b("D",p,z.sup**2)
    M,L=U.Q,V.Q
    rho=L/M
    gap=(M-L).lower()
    assert gap>0
    ca,ch=supbounds(n,j,d,a)
    show('jda',j,d,a,'CA,CH',ca,ch)
    exactmass=mass(V)-rho*mass(U)
    # D in mass has a factor d. Adjust the bound if |d|>1.
    assert abs(d)<=1
    me=ch*((2+V.eps)*V.eps+rho*(2+U.eps)*U.eps)
    va=R(n)/(n-1)*V.eps
    eang=L*(d*j)**2*((V.ang+va)**2-(U.ang-U.eps)**2)
    assert U.ang>U.eps
    pairs=q[str(j)]
    y=[[(d+a/j)*x0-a*x1/j for x1,x0 in zip(r1,r0)]
        for r1,r0 in zip(*pairs)]
    w=Vector(n,j,y)
    u=spin(U.f,j)
    z=spin({k:p.right_shift(2)*(d*j*(2*k+j)*k)
            for k,p in U.f.items() if k},j)
    # z is the metric source. Its pole at r=0 is removable.
    scale_bound=R(0)
    for m,row in enumerate(q['u'],start=-q['k']):
        scale_bound+=zernike(abs(m*n),row)[1]*abs(d*j*(2*m*n+j)*m*n)
    scale_bound/=sum(t*t for row in q['u'] for t in row).sqrt()
    uv=b('A',product(u,w.f),U.sup*w.sup)
    value=2*(uv+M*dot(z,w.f))-M*w.mass+b('1',product(w.f,w.f),w.sup**2)
    # Compute the squared Hardy bound on the residual after solving for w.
    # Write (M-T)w=b for b of density A W u + M z.
    # Residual density W(A u+w) + M (z+Delta w).
    force=add(z,w.d)
    part1=b('A2',rad(product(u,u)),U.sup**2,2,4)
    part1+=2*b('A',rad(product(u,w.f)),U.sup*w.sup,2,4)
    part1+=b('1',rad(product(w.f,w.f)),w.sup**2,2,4)
    part2=b('A',rad(product(u,force)),U.sup*(scale_bound+w.ld),1,3,2)
    part2+=b('1',rad(product(w.f,force)),w.sup*(scale_bound+w.ld),1,3,2)
    part3=dot(rad(force),force)
    # Use M.mid() in the residual to avoid interval dependency, then pay the radius.
    m=M.mid()
    res=positive_sqrt_bound(part1+2*m*part2+m*m*part3)
    met=3*abs(d)*j
    bdiff=(ca+M*met)*U.eps
    wn=w.mass.sqrt()
    res+=bdiff+M.rad()*(met*U.ang+wn)
    pay=rho*(value+2*bdiff*wn+res**2/gap)
    proj=R(0)
    if j==1:
        # Project onto the true ground. Use V for the entire dipole here.
        # In the exact pairing the factor exp(i theta) multiplies U and w is in class 1.
        c=b('A',product(u,V.f),U.sup*V.sup)+b('1',product(w.f,V.f),w.sup*V.sup)
        pe=ca*(U.eps+V.eps+U.eps*V.eps)+M*(res/gap+wn*V.eps)
        proj=(M-L)/2*((abs(c)+pe)/M)**2
    lower=exactmass-me-eang-pay-proj
    minimum_angle=L*(d*j)**2*((V.ang-va)**2-(U.ang+U.eps)**2)
    assert V.ang>va
    upper=exactmass+me-minimum_angle-rho*(value-2*bdiff*wn)
    assert lower.lower()<upper.upper()
    show('mass',exactmass,'error',me,'angle',eang,'pay',pay,'proj',proj)
    show('w',wn,'res',res,'paytest',value,'lower',lower)
    times('end')
    show("quadratic interval",lower.lower(),upper.upper())
    return lower.lower(),upper.upper()

def check():
    assert n>=5 and q['k']>0 and len(q['u'])==len(q['v'])==2*q['k']+1
    x=certificate(1,1,-1)
    assert x[0]>0
    for j in range(2,n//2+1):
        x=certificate(j,1,0)
        y=certificate(j,0,j)
        assert x[0]>0 and y[0]>0
        if 2*j==n:
            continue
        z=certificate(j,1,-j)
        lo=max((x[1].sqrt()-y[0].sqrt())**2,(y[1].sqrt()-x[0].sqrt())**2)
        hi=(x[0].sqrt()+y[0].sqrt())**2
        show('PD separation',j,z[0]-lo,hi-z[1])
        assert z[0]>lo and z[1]<hi
    show("Strict local sign checks passed",n)

if __name__=="__main__":
    startcheck(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
    if len(sys.argv)==4:
        check()
    else:
        for i in range(4,len(sys.argv),3):
            certificate(*map(int,sys.argv[i:i+3]))
