"""First-mode angular integration by parts. Arb on the stretched cylinder."""
from sixth_regular import *
from math import ceil
from functools import lru_cache
if not __debug__:raise RuntimeError('assertions required')
ctx.threads=1
def project(n,N,T=14):
    a=row(n)
    h=R(1)/n
    q=hc.V.Q/hc.U.Q
    rt=R(2).sqrt()
    R0=2*R('.847')*R('14.69')
    J,A,B=[tuple(map(R,x)) for x in [
        ('.865','.1081','.0874'),('.629','.0787','.0714'),('.530','.0663','.0648'),('.476','.0595','.0624')]][min(n,12)-9]
    def trial(z,i):
        k=spin({k:p for k,p in z.f.items() if k!=i},-i)
        if integral({0:z.f[i]})<0:k=scale(k,-1)
        m=max(k)//n
        r=[]
        for l in range(1,m+1):
            b=n*l-i
            p=k[n*l]+k[-n*l]
            assert all(v.is_zero() for j,v in enumerate(p.coeffs()) if j<b or (j-b)%2)
            r.append((b,Poly(p.coeffs()[b::2])*(n**4/R0)))
        return r
    fs=trial(hc.U,0)
    gs=trial(hc.V,1)
    m=len(fs)
    assert m==len(gs)
    @lru_cache(None)
    def pol(i):
        p=Poly([R(i)/16,1])
        return [[(l,y(p)) for l,y in mat] for mat in [fs,gs]]
    def get(r):
        u=r*r
        k=round(float(u)*16)
        x=u-R(k)/16
        return [[r**l*p(x) for l,p in mat] for mat in pol(k)]
    def coefs(s):
        a=[R(1)]
        for i in range(1100+2*m+2):a.append(a[-1]*(i+s)/(i+1))
        return a
    c1=coefs(2*h)
    c2=coefs(4*h)
    @lru_cache(None)
    def series(M,i):
        f=c1 if i==1 else c2
        return [Poly([f[j]*f[j+k] for j in range(M)]) for k in range(0,(m+2 if i==1 else 2*m+1)+1)]
    def weights(t,z,i):
        M=2
        while M<1024 and M*float(t)<12:M*=2
        tail=R(0,(z**(2*M)/(1-z*z)).upper())
        return [(p(z*z)+tail)*z**k for k,p in enumerate(series(M,i))]
    def val(t,v):
        # t is the exact lower endpoint
        u=t.union(v)
        r=(-h*u).exp()
        z=(-u).exp()
        a0=ab.vals(0,r*r)[0]
        a1=ab.vals(1,r*r)[0]
        U=(1-r*r)/rt*a0/ab.u
        G=r*ab.d*a1/a0
        f,g=get(r)
        w=[r*(G*y-q*x) for x,y in zip(f,g)]
        x=Poly(w[::-1]+[R(0)]+w)
        xx=x*x
        s1=weights(t,z,1)
        s2=weights(t,z,2)
        def avg(l,p,maxk,c):return sum(p[k+maxk]*c[abs(k-l)] for k in range(-maxk,maxk+1))
        a,b,c=[avg(i,x,m,s1) for i in range(3)]
        p0=avg(0,xx,2*m,s2)-a*a
        p1=avg(1,xx,2*m,s2)-2*a*b
        c0=-R('.22')*rt*h*u**2*(-(1+3*h)*u).exp()/(r*U)
        y=c0*u*(1+u)
        d=c0*(3+4*u-(1+3*h)*u*(1+u))
        X=p0+2*rt*b*d+d*d
        Y=p1+rt*c*d
        z1=(v/2).tanh()
        n0=min((A*v).upper(),B.upper())
        u0=min(n0,(J*z1/4).upper())
        u1=(t/2).tanh().union(z1)
        p=2*u0*((X-Y)/u1+u1*y*y-rt*y*c)
        r=2*u0*((X+Y)*u1+y*y/u1+rt*y*c)
        assert p.is_finite() and r.is_finite(),(t,v,U,G)
        return max(p.upper(),r.upper(),R(0))
    lower=R(1)/64
    def boundary(mat):
        z=(-2*h*lower).exp().union(R(1))
        return (sum(abs(2*h*p.derivative()(Poly([1,1]))(z-1)).upper()**2 for _,p in mat)*2).sqrt()
    b=boundary(gs)+q*boundary(fs)
    assert (R('.22')*(3+4*lower+(1+3*h)*lower*(1+lower)))<R('.8')
    small=J*(b*2**(4*h)*lower**(R('1.5')-4*h)/(3-8*h).sqrt()+R('.81')*lower**R('1.5')/R(3).sqrt())**2
    def tail(mat):
        return (sum(2*sum(v*(-h*T*(2*l+2*j)).exp()/(h*(2*l+2*j)) for j,v in enumerate((p*p).coeffs())) for l,p in mat)).sqrt()
    eta=(tail(gs)+q*tail(fs))*(1-(-R(T)).exp())**(-4*h)
    # d^2+y^2 <= (.22*4*t^3)^2 exp(-2t) for t>=10
    far=J*(eta+R('.88')*T**3*(-R(T)).exp()/(2-R(6)/T).sqrt())**2
    assert N%64==0
    s=sum(val(R(i)/N,R(i+1)/N) for i in range(N//64,N*T))/N
    e=2*J.sqrt()/R0*(R('14.69')*a[11]*((1-h)**(-2)+64*h*h).sqrt()+R('.3945')*6*a[2]*(1+64*h*h).sqrt())
    w=(s+small+far).sqrt()
    from cylinder_data import values
    assert w.is_finite() and w+e<values(n)['ang']
    print(n,N,*[p.str(8) for p in [b,small,far,w,e,w+e]],flush=True)
if __name__=='__main__':
    for n in [12,11,10,9,14,13]:
        project(n,128)

