"""Two Schur constraints and trace bound for the quadrilateral."""
from six_check import R,reg,ctx,rho,dk,dual
if not __debug__: raise RuntimeError('assertions required')
ctx.prec=164
ctx.threads=1
A,B=reg.A,reg.B
def trace():
    f=reg.series(0,reg.roots[0])
    a=R('.34')
    poly=[1,-2-a,1+2*a,-a]
    q=[sum(poly[j]*f[i-j] for j in range(4) if 0<=i-j<len(f)) for i in range(len(f)+3)]
    for m in [0,1]:
        tail=R(62)/(2*128**2)
        v=tail
        for k in range(2,128):
            c,u,t=dk(k)
            z=2*A/reg.integral(0,0)*sum(b*d/((4*k+4+2*i+2*j)*(2*k+2+2*i+m)*(2*k+2+2*j+m)) for i,b in enumerate(q) for j,d in enumerate(q))+R('1e-30')
            b=z/c**2
            if m==0:b-=(1-u/c)**2
            if k==2:first=b
            v+=b
        bound=v if not m else (v*(v-first)).sqrt()
        print('trace',m,bound.str(9),flush=True)
        assert bound<R('.16')
    assert (R(105)*R.pi().sqrt()/16/(2*R('.74')))**2<62
H=R(1)/32
q=R('.4')
g=(q-rho)*1024*A
C2=dk(2)[0]*1024
C3=dk(3)[0]*1024
l2=dk(2)[1]/dk(2)[0]
l3=dk(3)[1]/dk(3)[0]
assert C3*4/9>R('2.9') and C2>C3 and l3>l2
assert (A+16*H**2-(A-q*(A+16*H**2))).sqrt()+(R(1)/80).sqrt()<R('.42')
def row(c,u):
    L=[]
    for k in range(2,128):
        f,v,t=dk(k)
        j=dual(k) if k<=12 else t/(k*k+13)
        r=(v-2*c*c*j/u)/f-rho
        if k<=6:L.append(r*f*1024)
        if k==2:a=r
        if k==3:b=r
        if k>3:assert r>b
    assert b>a and b>0 and 1-R(15)/129**2-rho-2*c*c/u*360/(129**4*(128**2+13))>b
    x=R('.14')
    t=R('.81')
    M=L[1]*4/9
    w=L[4]*10/27
    e=w*R('3.125')/(1-x*x)
    assert L[2]>2*w and L[3]>e and w>0
    h=L[0]-2*M-w*(R(4)/3+x+(1+x)**2/2)-((3+2*(1+x))*w)**2/(4*(L[2]-2*w))-e*t**2*L[3]/(L[3]-e)
    r=M+L[4]*25/81
    print('weights',*[v.str(7) for v in [c,u,a,b,r,h]],flush=True)
    return c,u,a,b,r,min(h.lower(),R(0))
def run():
    rows=[row(R(c),R(u)) for c,u in [('.4','.013'),('.45','.017'),('.5','.012'),('.38','.009')]]
    counts=[0]*(len(rows)+2)
    deepest=0
    # X = D squared, z is the lower endpoint of Z, t is the slack variable
    def scan(x,X,z,Z,t,T,depth=0):
        nonlocal deepest
        deepest=max(deepest,depth)
        r=z*z+t*t
        R1=Z*Z+T*T
        d=(1-q)*(A+H**2*x)/(1+q*H**2*R1)
        s=(1-q)*(A+H**2*x)*r/(1+q*H**2*r)
        S=(1-q)*(A+H**2*X)*R1/(1+q*H**2*R1)
        y=min(R(16),(X+S).upper())
        m=A+H**2*(x+s)
        M=A+H**2*y
        if x+s>16 or s>M*Z**2:
            counts[0]+=1
            return
        p=min((H**2*(g+q*y+2*H**2*X**2/d)/R('.0227')).upper(),(X/C2).sqrt().upper())
        assert p<1
        anchor=max((C3*4/9*(1-p*p)**2).lower(),(X/3).lower())
        if X<anchor:
            counts[0]+=1
            return
        E=max(R(0),(X-anchor).upper())
        a0=X if not 3*anchor>X else min(X,((2*anchor*E).sqrt()+E/2).upper())
        I=l3*x-(l3-l2)*C2*p*p
        delta=g+q*y-I+H**2*a0**2/d
        if delta<0:
            counts[1]+=1
            return
        a=min(((a0+R('.42')*X.sqrt()*Z)/(m-B)).upper(),
              (a0/d+T*(delta.upper()/((1-q)*m)).sqrt()).upper())
        for i,(c,u,b2,b3,r0,r2) in enumerate(rows):
            N=1+R('.59')*c*H*Z+R('1.64')*c*c*H**2*Z**2
            assert 2*c>q*N
            pr=H**2*((1-c)*a0+c*M*(1-q*rho)*a)**2/d
            base=(b3*x-(b3-b2)*C2*p*p).lower()
            if p<R('.14') and X<R('.81')**2*C3:base=max(base,(r0+r2*p*p).lower())
            # combine Z squared terms before enclosure
            w=(2*c-q*N)*d-c*c*(B+R('.607')/26)-u
            val=base+min((w*z*z).lower(),(w*Z*Z).lower())+(2*c-q*N)*d*t*t
            val-=R('.607')*c*c*R('.06')*H**2*a*a+R('.80')*c*H*X*Z
            val-=(q*N-rho)*X+g*N+pr
            if val>R('.001'):
                counts[2+i]+=1
                return
        if depth>=41:raise RuntimeError((x,X,z,Z,t,T,val))
        if X-x>=(Z-z)/2 and X-x>=(T-t)/2:
            a=(x+X)/2
            scan(x,a,z,Z,t,T,depth+1);scan(a,X,z,Z,t,T,depth+1)
        elif Z-z>=T-t:
            a=(z+Z)/2
            scan(x,X,z,a,t,T,depth+1);scan(x,X,a,Z,t,T,depth+1)
        else:
            a=(t+T)/2
            scan(x,X,z,Z,t,a,depth+1);scan(x,X,z,Z,a,T,depth+1)
    scan(R('2.875'),R(16),R(0),R(13),R(0),R(13))
    print('cover',counts,'depth',deepest,flush=True)
if __name__=='__main__':
    trace()
    run()
