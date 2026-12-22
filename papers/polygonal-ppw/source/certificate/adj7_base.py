"""One-sided adjoint bound for the angular term at n=7, using Arb interval cells."""
from seventh_regular import R, Poly, ctx, ab, integral, row, hc, spin, scale
from functools import lru_cache
if not __debug__:raise RuntimeError('assertions required')
ctx.threads=1
def project(N=2048):
    n=7
    T=14
    a=row(n)
    h=R(1)/n
    q=hc.V.Q/hc.U.Q
    assert 0<q<R('.3945') and ctx.prec==320
    rt=R(2).sqrt()
    R0=2*R('.847')*R('14.69')
    J,A,B,L0=map(R,['.54','.0675','.050','.27'])
    vel,pref,power,decay,w=map(R,['.249','1.197','3.151','1.033','.668'])
    rad=R("3.46")
    stop=10
    def multiplier(t):return pref*t**power/(1+(t/rad)**2)**decay
    plateau=multiplier(R(stop))
    # The coefficients are those of the energy-unit trials, including
    # both sides of each pair of frequencies after removing the carrier.
    def trial(z,i):
        k=spin({k:p for k,p in z.f.items() if k!=i},-i)
        sign=integral({0:z.f[i]})
        assert abs(sign)>0
        if sign<0:k=scale(k,-1)
        m=max(k)//n
        assert set(k)=={n*l for l in range(-m,m+1) if l}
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
    assert m==len(gs)==18
    @lru_cache(None)
    def pol(i):
        p=Poly([R(i)/16,1])
        return [[(l,y(p)) for l,y in mat] for mat in [fs,gs]]
    def get(r):
        u=r*r
        k=round(float(u)*16)
        x=u-R(k)/16
        return [[r**l*p(x) for l,p in mat] for mat in pol(k)]
    # The three powers of |1-zC|^(-2) are 2h, 4h and 1+2h.
    def coefs(s):
        a=[R(1)]
        for i in range(1100+2*m+2):a.append(a[-1]*(i+s)/(i+1))
        return a
    c1=coefs(2*h)
    c2=coefs(4*h)
    c3=coefs(1+2*h)
    @lru_cache(None)
    def series(M,i):
        f=(None,c1,c2,c3)[i]
        return [Poly([f[j]*f[j+k] for j in range(M)]) for k in range(0,{1:m+2,2:2*m+1,3:m+1}[i]+1)]
    def weights(t,z,i):
        M=2
        while M<1024 and M*float(t)<12:M*=2
        if i==3:
            ratio=z*z*(1+2*h/(M+1))**2
            assert ratio<1
            tail=R(0,(z**(2*M)*c3[M]*c3[M+m+1]/(1-ratio)).upper())
        else:
            tail=R(0,(z**(2*M)/(1-z*z)).upper())
        return [(p(z*z)+tail)*z**k for k,p in enumerate(series(M,i))]
    # Enclose D, F and the direct cost on a whole cell.
    def val(t,v,primitive):
        # t is the exact lower endpoint
        u=t.union(v)
        r=(-h*u).exp()
        z=(-u).exp()
        a0=ab.vals(0,r*r)[0]
        a1=ab.vals(1,r*r)[0]
        U=(1-r*r)/rt*a0/ab.u
        G=r*ab.d*a1/a0
        f,g=get(r)
        vec=[r*(G*y-q*x) for x,y in zip(f,g)]
        x=Poly(vec[::-1]+[R(0)]+vec)
        xx=x*x
        s1=weights(t,z,1)
        s2=weights(t,z,2)
        def avg(l,p,maxk,c):return sum(p[k+maxk]*c[abs(k-l)] for k in range(-maxk,maxk+1))
        a,b,c=[avg(i,x,m,s1) for i in range(3)]
        p0=avg(0,xx,2*m,s2)-a*a
        p1=avg(1,xx,2*m,s2)-2*a*b
        c0=-vel*rt*h*u**2*(-(1+3*h)*u).exp()/(r*U)
        y=c0*u*(1+u)
        d=c0*(3+4*u-(1+3*h)*u*(1+u))
        X=p0+2*rt*b*d+d*d
        Y=p1+rt*c*d
        z1=(v/2).tanh()
        n0=min((A*v).upper(),B.upper())
        u0=min(n0,(J*z1/4).upper(),(L0*v.tanh()/4).upper())
        u1=(t/2).tanh().union(z1)
        xi1=2*((X-Y)/u1+u1*y*y-rt*y*c)
        xi2=2*((X+Y)*u1+y*y/u1+rt*y*c)
        xi=max(R(0),xi1.upper(),xi2.upper())
        s3=weights(t,z,3)
        a3,b3=[avg(i,x,m,s3) for i in range(2)]
        alpha=(1-z*z)*(d-y+rt*(b3-z*a3))
        lm=r*U/h
        if t>=stop:
            coef=plateau
            dr=R(0)
        else:
            coef=multiplier(u)
            dr=abs(coef*(power/u-2*decay*u/(rad*rad+u*u))/lm).upper()
        g=coef/(lm*u.sinh())
        ze=u/u.sinh()**2
        sigma=(ze/14).sqrt()
        adj=2*w*primitive/(lm*u.sinh())
        proj=abs(g-alpha-adj*(1-z*z)).upper()
        comp=max(R(0),(xi-alpha*alpha).upper()).sqrt()+adj*z*(1-z*z).sqrt()
        cross=u0.sqrt()*dr*proj
        cost=u0*(proj**2+comp**2)+cross*sigma
        field=dr**2+cross/sigma-8*w*coef
        assert lm>0 and cost.is_finite() and field.is_finite()
        return cost.upper(),field.upper(),(u0*xi).upper()
    assert N%64==0 and N>0 and N&(N-1)==0
    # The first cell uses powers of t. The last interval after T uses
    # integrated trial squares and exponentially decreasing envelopes.
    split=R(5)
    lower=R(1)/64
    def boundary(mat):
        z=(-2*h*lower).exp().union(R(1))
        return (sum(abs(2*h*p.derivative()(Poly([1,1]))(z-1)).upper()**2 for _,p in mat)*2).sqrt()
    b=boundary(gs)+q*boundary(fs)
    assert vel*(3+4*lower+(1+3*h)*lower*(1+lower)+lower*(1+lower))<R('.81')
    b0=b*2**(4*h)+R('.81')*lower**(4*h)
    small_plain=J*b0**2*lower**(3-8*h)/(3-8*h)
    u0=pref*(2*h*lower).exp()/rt
    e0=R('.5')-4*h
    assert 4*lower/(lower/2).tanh()<9 and power>2+e0 and power>2*decay
    v0=3*b0+u0*lower**(power-2-e0)+(4*w/3)*(2*h*lower).exp()/rt*lower**(1-e0)
    m0=A.sqrt()*power*u0*v0*lower**(power-1+e0)/(power-1+e0)
    small=A*v0**2*lower**(2+2*e0)/(2+2*e0)+m0/R(14).sqrt()
    small_field=(power*u0)**2*lower**(2*power-4)/(2*power-4)+m0*R(14).sqrt()
    def tail(mat):
        return (sum(2*sum(v*(-h*T*(2*l+2*j)).exp()/(h*(2*l+2*j)) for j,v in enumerate((p*p).coeffs())) for l,p in mat)).sqrt()
    eta=(tail(gs)+q*tail(fs))*(1-(-R(T)).exp())**(-4*h)
    assert ((1+3*h)*(1+R(1)/T)+R(4)/T+R(3)/T**2+1+R(1)/T)<4
    far_plain=J.sqrt()*(eta+4*vel*T**3*(-R(T)).exp()/(2-R(6)/T).sqrt())
    far=(far_plain+B.sqrt()*rt*(plateau+2*w*n**3/5)*(-(1-2*h)*T).exp()/(T*(1-(-2*R(T)).exp())*(2-4*h).sqrt()))**2
    cost=small+far
    plain=small_plain+far_plain**2
    # K(t) is a double primitive. Only upper bounds are needed.
    K=8*lower**4/3
    area=2*lower**3/3
    area_lo=R(0)
    left=[]
    right=[]
    harm={i:[R(0),R(0)] for i in range(2,6)}
    T2=32
    for i in range(N//64,T2*N):
        t=R(i)/N
        v=R(i+1)/N
        u=t.union(v)
        y0=(-2*h*t).exp()
        y=(-2*h*v).exp()
        upper=(y0*((1-y)*ab.vals(0,y)[0]/(h*rt*ab.u))**2).upper()
        lowerMu=(y*((1-y0)*ab.vals(0,y0)[0]/(h*rt*ab.u))**2).lower()
        if t<T:
            d,f,x=val(t,v,area_lo.union(area+upper/N))
            cost+=d/N
            plain+=x/N
        else:
            f=-8*w*plateau
        area_lo+=lowerMu/N
        K+=16*(area+upper/(2*N))/N
        area+=upper/N
        # Separate p_2 through p_5. The complement uses D and p_5.
        sh2=u.sinh()**2
        for k in harm:
            k0=n-k
            def numer(t0):return ((2*h*k0*t0).sinh()-k0*(2*h*t0).sinh())/2
            pk=numer(t).union(numer(v))/sh2
            assert pk>0
            harm[k][0]+=(f*pk).upper()/N
            harm[k][1]+=(K*pk).upper()/N
        if t<split:
            weight=(2*h*u).sinh()/(2*h*sh2)
            dst=left
        else:
            weight=((4*h*u).sinh()-2*(2*h*u).sinh())/(2*sh2)
            dst=right
        assert weight>0
        dst.append(((f*weight).upper()/N,(K*weight).upper()/N))
    def tailK(k):
        p=2*k*h
        return 16*n**3/R(5)*(1+p*T2)*(-p*T2).exp()/(p**2*(1-(-2*R(T2)).exp())**2)
    lowK=2*lower**4/3
    lambdas=[]
    for k,(num,den) in harm.items():
        z=n-k
        ratio=((2*h*z*lower).sinh()-z*(2*h*lower).sinh())/(2*lower)
        lambdas.append((-(num+ratio*small_field)/(den+ratio*lowK+tailK(k))).lower())
    # Moving away from the split gives suffixes on the left and
    # prefixes on the right. Weights in both denominators are positive.
    def check(pairs):
        x=y=R(0)
        out=R(1000)
        for a1,a2 in pairs:
            x+=a1
            y+=a2
            assert y>0
            out=min(out,(-x/y).lower())
        return out
    left.reverse()
    ratio=(2*h*lower).sinh()/(2*h*lower)
    left.append((ratio*small_field,ratio*lowK))
    right.append((R(0),tailK(5)))
    lo,hi=check(left),check(right)
    err=2*J.sqrt()/R0*(R('14.69')*a[11]*((1-h)**(-2)+64*h*h).sqrt()+R('.3945')*6*a[2]*(1+64*h*h).sqrt())
    gamma=R('.33')+(1+R('.33')**2).sqrt()
    final=w/(2*gamma)+(cost-min(lo,hi,*lambdas))/(2*w*gamma)+err
    def show(tag,*a):print(tag,*[x.str(10) for x in a],flush=True)
    print('n',n,'N',N,'split',split.str(5),'bit precision',ctx.prec)
    show('boundary small far',b,small,far)
    show('D lambda_left lambda_right',cost,lo,hi)
    show('lambda_2 to lambda_5',*lambdas)
    show('error plain_bound one_sided_at_j=1',err,plain.sqrt()+err,final)
    assert e0>-1 and power>2 and power-1+e0>0
    assert cost<R('.01635') and err<R('.00583') and plain.sqrt()+err<R('.2033')
    assert min(lo,hi)>R('.3503')
    assert lambdas[0]>R('.3548') and min(lambdas[1:])>R('.4276')
    assert lambdas[2]>R('.4652') and lambdas[3]>R('.4826')
    print('Base bounds passed.')
if __name__=='__main__':project()
