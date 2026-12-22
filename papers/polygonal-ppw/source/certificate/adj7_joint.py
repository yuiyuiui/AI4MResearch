"""Joint weighted and signed adjoint bound for the angular term at n=7, using Arb interval cells."""
from seventh_regular import R, Poly, ctx, ab, integral, row, hc, spin, scale
from functools import lru_cache
from pathlib import Path
import json
if not __debug__:raise RuntimeError('assertions required')
ctx.threads=1
rows=[
    [1500,27516,18304,11709,7625,5923,4409],
    [1319,18901,13098,8450,5408,6821,2939],
    [1285,13237,8801,5502,3418,8671,1776],
    [1285,10200,6539,4029,2524,10450,1400],
    [1249,6806,4080,2584,1851,14059,3514],
    [1295,3759,2157,1899,2125,20858,8138],
    [1516,1762,1319,2376,3659,32669,15503],
    [2096,821,1566,4029,6502,55769,26906],
]
def project(N=8192, name="adj7_functions.json"):
    n=7
    T=14
    a=row(n)
    h=R(1)/n
    q=hc.V.Q/hc.U.Q
    assert 0<q<R('.3945') and ctx.prec==320
    rt=R(2).sqrt()
    R0=2*R('.847')*R('14.69')
    J,A,B,L0=map(R,['.54','.0675','.050','.27'])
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
    # Angular enclosures shared by all multiplier tests.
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
        vec=[r*(G*y-q*x) for x,y in zip(f,g)]
        x=Poly(vec[::-1]+[R(0)]+vec)
        xx=x*x
        s1=weights(t,z,1)
        s2=weights(t,z,2)
        def avg(l,p,maxk,c):return sum(p[k+maxk]*c[abs(k-l)] for k in range(-maxk,maxk+1))
        a,b,c=[avg(i,x,m,s1) for i in range(3)]
        p0=avg(0,xx,2*m,s2)-a*a
        p1=avg(1,xx,2*m,s2)-2*a*b
        c0=-rt*h*u**2*(-(1+3*h)*u).exp()/(r*U)
        y=c0*u*(1+u)
        d=c0*(3+4*u-(1+3*h)*u*(1+u))
        z1=(v/2).tanh()
        nu=min((A*v).upper(),B.upper(),(J*z1/4).upper(),(L0*v.tanh()/4).upper())
        u1=(t/2).tanh().union(z1)
        s3=weights(t,z,3)
        a3,b3=[avg(i,x,m,s3) for i in range(2)]
        proj=rt*(b3-z*a3)
        lm=r*U/h
        delta=1-z*z
        den=lm*u.sinh()
        assert lm>0 and delta>0
        def evaluate(vel):
            yv=y*vel
            dv=d*vel
            X=p0+2*rt*b*dv+dv*dv
            Y=p1+rt*c*dv
            xi1=2*((X-Y)/u1+u1*yv*yv-rt*yv*c)
            xi2=2*((X+Y)*u1+yv*yv/u1+rt*yv*c)
            xi=max(R(0),xi1.upper(),xi2.upper())
            alpha=delta*(dv-yv+proj)
            return alpha,max(R(0),(xi-alpha*alpha).upper()).sqrt()
        return evaluate,nu,lm,delta,den,z*delta.sqrt()
    assert N>=128 and N&(N-1)==0
    lower=R(1)/128
    beta=R('.874')
    arr=[int(line.split()[2]) for line in Path('seventh_weights.txt').read_text().splitlines()]
    assert len(arr)==12*128 and min(arr)>0
    assert all(x>=y for x,y in zip(arr[1:],arr[2:]))
    beta_values=[h*x/(rt*R0*10**6) for x in arr]
    beta0=beta_values[0]*R('1.000001')
    assert beta0*lower**(-beta)>beta_values[1]
    # Bounds on the trial and phase correction at both ends.
    def boundary(mat):
        z=(-2*h*lower).exp().union(R(1))
        return (sum(abs(2*h*p.derivative()(Poly([1,1]))(z-1)).upper()**2 for _,p in mat)*2).sqrt()
    b=boundary(gs)+q*boundary(fs)
    b0=b*2**(4*h)+lower**(4*h)
    e0=R('.5')-4*h
    assert 4*lower/(lower/2).tanh()<9 and e0>-1 and 1-beta-e0>0
    def tail(mat):
        return (sum(2*sum(v*(-h*T*(2*l+2*j)).exp()/(h*(2*l+2*j)) for j,v in enumerate((p*p).coeffs())) for l,p in mat)).sqrt()
    eta=(tail(gs)+q*tail(fs))*(1-(-R(T)).exp())**(-4*h)
    assert ((1+3*h)*(1+R(1)/T)+R(4)/T+R(3)/T**2+1+R(1)/T)<4
    params=json.loads(Path(name).read_text())
    knots=[R(j)/8 for j in params['knots_eighths']]
    M=len(knots)
    assert knots[0]==0 and knots[-1]==T and knots[1]>=lower
    assert all(t<v for t,v in zip(knots,knots[1:]))
    # Z_zeta interpolates in zeta on this geometric mesh.
    zetas=[R('.045')]
    while zetas[-1]<R('.8'):zetas.append(zetas[-1]*5/4)
    zetas.append(R(1))
    rho=R(81)/80
    assert all(l<u for l,u in zip(zetas,zetas[1:]))
    # The ratio between adjacent zetas is exactly 5/4 until the last one.
    assert zetas[-2]>R('.8') and (R('.48')*R.pi()/n).sin()**2>zetas[0]
    def shapes(t,v):
        den_t=t.sinh()**2
        den_v=v.sinh()**2
        main=[]
        for k in range(2,6):
            k0=n-k
            def numer(s):return ((2*h*k0*s).sinh()-k0*(2*h*s).sinh())/2
            main.append((numer(t)/den_v).union(numer(v)/den_t))
        Z0=((2*h*t).sinh()/(2*h*den_v)).union((2*h*v).sinh()/(2*h*den_t))
        main.append(Z0)
        def off(s,d):
            x=(h*s).sinh()**2
            return x/(x+d)
        main.extend((Z0.lower()*off(t,d)).union(Z0.upper()*off(v,d)) for d in zetas)
        assert min(q.lower() for q in main)>0,(t,v,main)
        return main
    Zlow=lower/lower.sinh()**2
    ratios=[x/Zlow for x in shapes(lower,lower)]
    class Test:
        def __init__(self,row):
            vel,sa,sb,ws,fs=row
            self.vel=vel=R(vel)/1000
            self.sa=R(sa)/10**8
            self.sb=R(sb)/10**8
            assert 0<vel and self.sa>0 and self.sb>0
            assert len(ws)==len(fs)==M and min(ws)>0 and min(fs)>=0 and fs[-1]==0
            self.ws=ws=[R(w)/10000 for w in ws]
            self.fs=fs=[R(f)/10000 for f in fs]
            self.wslopes=[(ws[j+1]-ws[j])/(knots[j+1]-knots[j]) for j in range(M-1)]
            self.fslopes=[(fs[j+1]-fs[j])/(knots[j+1]-knots[j]) for j in range(M-1)]
            self.cs=[R(0)]
            for j in range(M-1):
                self.cs.append(self.primitive(j,knots[j+1]-knots[j]))
            assert vel*(3+4*lower+(2+3*h)*lower*(1+lower))<1
            r=((2*h*lower).exp()/rt)
            wmin,wmax=self.lin(0,R(0).union(lower),True)
            fmax=self.lin(0,R(0).union(lower),False)[1]
            # H0 bounds the weighted primitive via H(t)<=H0*t^(3-beta).
            H0=2*wmax*lower**beta/3+4*beta0/(3-beta)
            self.H=R(0).union((H0*lower**(3-beta)).upper())
            self.K=(16*H0*lower**(4-beta)/(4-beta)).upper()
            # Near zero: |b| <= b1*t and g <= b1*t/3.
            b1=r*fmax
            v0=3*b0+b1*lower**(1-e0)/3+2*r*H0*lower**(1-beta-e0)
            su=(self.sa*ratios[0]+self.sb*ratios[4]).sqrt()
            sl=self.sb.sqrt()
            cross=A.sqrt()*v0*b1*lower**(2+e0)/(2+e0)
            self.D=(A*v0**2*lower**(2+2*e0)/(2+2*e0)+cross*su)/(2*wmin)
            lowF=self.K/(2*(4-beta))+(b1**2*lower**2/2+cross/sl)/(2*wmin)
            self.acc=[(lowF*x*(rho if k>=5 else 1)).upper() for k,x in enumerate(ratios)]
            self.far0=J.sqrt()*(eta+4*vel*T**3*(-R(T)).exp()/(2-R(6)/T).sqrt())
        def primitive(self,j,d):
            a=knots[j]
            return self.cs[j]+self.fs[j]*d*(a*a+a*d+d*d/3)+self.fslopes[j]*d*d*(a*a/2+2*a*d/3+d*d/4)
        def lin(self,j,d,weight):
            if weight:x=self.ws[j]+self.wslopes[j]*d
            else:x=self.fs[j]+self.fslopes[j]*d
            return x.lower(),x.upper()
        def step(self,t,v,j,beta_t,lo,up,angular,basis):
            delta=v-t
            if t<T:
                u=t.union(v)
                d=u-knots[j]
                wmin,wmax=self.lin(j,d,True)
                assert wmin>0
                fmax=self.lin(j,d,False)[1]
                c=self.primitive(j,t-knots[j]).union(self.primitive(j,v-knots[j]))
            else:
                wmin=wmax=self.ws[-1]
                c=self.cs[-1]
            rate=((wmin+2*beta_t)*lo).union((wmax+2*beta_t)*up)
            hnext=self.H+delta*rate
            self.K=(self.K+16*delta*(self.H.upper()+delta*rate.upper()/2)).upper()
            F=self.K/2-4*c
            if t<T:
                f,nu,lm,delta0,den,perp=angular
                alpha,err=f(self.vel)
                adj=2*self.H.union(hnext)/den
                coef=abs(c/den-alpha-adj*delta0).upper()
                comp=err+adj*perp
                dr=(u*u*fmax/lm).upper()
                sigma=(self.sa*basis[0]+self.sb*basis[4]).sqrt()
                cross=nu.sqrt()*dr*coef
                cost=nu*(coef*coef+comp**2)+cross*sigma
                self.D+=(cost/(2*wmin)).upper()*delta
                F+=(dr*dr+cross/sigma)/(2*wmin)
            elif t==T:
                self.Hmax=(self.H.upper()+(wmax+2*beta_t)*n**3/5).upper()
                far=(self.far0+B.sqrt()*rt*(c+2*self.Hmax)*(-(1-2*h)*T).exp()/(T*(1-(-2*R(T)).exp())*(2-4*h).sqrt()))**2
                self.D+=(far/(2*wmin)).upper()
            self.H=hnext
            f=F.upper()*delta
            fo=f if f<0 else rho*f
            for i,p in enumerate(basis):
                self.acc[i]+=((fo if i>=5 else f)*p).upper()
    tests=[Test(t) for t in params['tests']]
    T2=32
    den=[R(0)]*len(ratios)
    area=K=R(0)
    j=0
    for left,right,N0 in ((0,T,N),(T,T2,256)):
        step=R(1)/N0
        for i in range(max(left*N0,N0//128),right*N0):
            t=R(i)/N0
            v=t+step
            while j<M-1 and t>=knots[j+1]:j+=1
            assert t>=T or v<=knots[j+1]
            y0=(-2*h*t).exp()
            y=(-2*h*v).exp()
            up=(y0*((1-y)*ab.vals(0,y)[0]/(h*rt*ab.u))**2).upper()
            lo=(y*((1-y0)*ab.vals(0,y0)[0]/(h*rt*ab.u))**2).lower()
            assert lo>0
            basis=shapes(t,v)
            angular=val(t,v) if t<T else None
            beta_t=beta_values[min((128*i)//N0,len(beta_values)-1)]
            for k,p in enumerate(basis):den[k]+=(K*p).lower()*step
            K=(K+16*step*(area+lo*step/2)).lower()
            area=(area+lo*step).lower()
            for test in tests:test.step(t,v,j,beta_t,lo,up,angular,basis)
    assert min(d.lower() for d in den)>0
    def tail(k):
        p=2*k*h
        return (1+p*T2)*(-p*T2).exp()/(p**2*(1-(-2*R(T2)).exp())**2)
    tailweights=[tail(k) for k in range(2,6)]+[n*tail(6)]+[rho*n*tail(6)]*len(zetas)
    err=2*J.sqrt()/R0*(R('14.69')*a[11]*((1-h)**(-2)+64*h*h).sqrt()+R('.3945')*6*a[2]*(1+64*h*h).sqrt())
    assert err<R('.00583')
    print('n',n,'N',N,'bits',ctx.prec,'error',err.str(10),'zeta mesh',len(zetas))
    print('row D F2 F3 F4 F5 FD FO',flush=True)
    assert len(tests)==len(rows)
    for i,test in enumerate(tests):
        integral_bounds=[(num+8*test.Hmax*tw).upper() for num,tw in zip(test.acc,tailweights)]
        charges=[max(R(0),(x/y).upper()) for x,y in zip(integral_bounds,den)]
        fees=[test.D.upper(),*charges[:5],max(charges[5:])]
        assert all(f.is_finite() for f in fees)
        print(i+1,*[f.str(9) for f in fees],flush=True)
        assert len(fees)==len(rows[i])
        assert all(f<R(cap)/100000 for f,cap in zip(fees,rows[i]))
    print("Joint bounds passed.")
if __name__=='__main__':project()

