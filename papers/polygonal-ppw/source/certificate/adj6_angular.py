"""Enclose angular savings for the signed Taylor remainder, in 64 intervals."""
from hexagon_regular import *
from hexagon_joint import high
from hexagon_ade4 import env,D
from pathlib import Path
ctx.threads=1
if not __debug__:raise RuntimeError("assertions required")
def calculate(n=6):
    assert n==6
    bt.regular(6)
    E,A,B,v0,beta,rf,rg=map(R,['.42','.074','.047','2.39','1.11','.755','1.993'])
    h=R(1)/n
    bounds,F,H=high(n)
    v,_=env(n,E,True)
    vl=env(n,E)
    T=12
    rt=R(2).sqrt()
    m=18
    mf=R(6)
    mg=R(15)
    q=hc.V.Q/hc.U.Q
    assert q<R('.395')
    def trial(z,i):
        s=spin(z.f,-i)
        if integral({0:s[0]})<0:s=scale(s,-1)
        assert max(s)==n*m and min(s)==-n*m
        out=[]
        for j in range(1,m+1):
            u=s[j*n]+s[-j*n]
            d=n*j-i
            assert all(v.is_zero() for k,v in enumerate(u.coeffs()) if k<d or (k-d)%2)
            out.append((d,Poly(u.coeffs()[d::2])))
        return out,z.eps*(sum(1/(2*R(abs(n*j+i))) for j in range(-m,m+1) if j)).sqrt()
    assert E>=R('.1954')
    g0,e0=trial(hc.U,0)
    g1,e1=trial(hc.V,1)
    @lru_cache(None)
    def shift(k):
        p=Poly([R(k)/32,1])
        return [[(d,f(p)) for d,f in t] for t in (g0,g1)]
    def get(t,v):
        u=t.union(v)
        r=(-h*u).exp()
        y=r*r
        k=round(float(y)*32)
        f=ab.vals(0,y)[0]
        U=(1-y)*f/ab.u/rt
        G=r*ab.d*ab.vals(1,y)[0]/f
        x=y-R(k)/32
        return U,G,*[[r**d*p(x)*n**3/U for d,p in z] for z in shift(k)]
    m0=((1-h)**2-15*h*h).sqrt()
    coef=(1+R('2.1')*h**3)/h
    base=coef*h*4*(2*h).exp()*((m0-h-1).exp()/(m0-h)/4*R(m)**(-2+2*h)/(2-2*h)+h/2*R(m)**(-1+2*h)/(1-2*h))
    c=60*h**3/(((m+1-h)**2-15*h*h).sqrt()+h+R('.35'))*H
    H0=mf*H
    H1=mg*H

    arr=[int(line.split()[2]) for line in Path('hexagon_weights.txt').read_text().splitlines()]
    assert len(arr)==T*D and min(arr)>0
    ratio=h/(rt*2*R('.847')*R('14.69'))
    def angle(t,y):
        if y==0:return R(0)
        if y==cells:return R.pi()
        return 2*((R.pi()*y/(2*cells)).tan()/(t/2).tanh()).atan()
    def arc(t,k,s):
        # alpha=arg(-B), with 0<=alpha<=pi.
        a=angle(t,k)
        return (a+s*a.sin())/R.pi()
    def weights(i):
        if i==0 or i==T*D-1:return (0,0,0,0,0)
        t=R(i)/D
        up=R(i+1)/D
        U,G,z0,z1=get(t,up)
        ext=base*min(R(1),(2*(-(m+1)*(m0-h)*t/2).exp()).upper())+c*(-R('.35')*t).exp()
        err0=(e0*n**3/U).upper()+mf*ext
        err1=(e1*n**3/U).upper()+mg*ext
        z=min(v[i].upper(),(v0*t**(-beta)).upper()) if i<=D else v[i]
        l=vl[i]
        z0c,z1c=z0,z1
        ar=R('-.130').union(R('.755'))
        br=R('-.327').union(R('1.993'))
        z0=(-t).exp()
        # max over the beta ranges
        theta=(-up).exp().union(z0)
        z1=(-up).exp()
        cap=R(arr[i])/10**6
        sums=[R(0),R(0)]
        second=[R(0),R(0)]
        maximum=R(0)
        for k,(a0,a1,cos) in enumerate(table):
            top=((1-z0)**2+2*z1*(1-a1))**(-2*h)
            low=((1-z1)**2+2*z0*(1-a0))**(-2*h)
            R0=sum(x*y for x,y in zip(z0c,cos))+R(0,err0.upper())
            R1=sum(x*y for x,y in zip(z1c,cos))+R(0,err1.upper())
            neg=(2*(q*(1+ar*h**3)*R0-(G+br*h**3)*R1)+h**3*(q*R0**2-R1**2)).upper()
            if neg>=0:
                d=(z/top).log()
                T0=(2*top*(d.exp()-1-d)/(d*d)).upper() if abs(d)>R('.001') else ((2*top+z)/3).upper()
            else:
                T0=min(low.lower(),l.lower())
            assert T0>0
            saving=max(R(0),((cap-neg*T0)*ratio).lower())
            maximum=max(maximum,saving)
            for j,s in enumerate([-1,1]):
                weight=max(R(0),min((arc(q0,k+1,s)-arc(q0,k,s)).lower() for q0 in [t,up]))
                sums[j]+=saving*weight
                second[j]+=saving*saving*weight
        def down(y):
            a=max(0,int(float(y)*10**10)-1)
            assert R(a)/10**10<=y
            return a
        def above(y):
            a=int(float(y)*10**10)+1
            assert R(a)/10**10>y
            return a
        return [down(sums[0]),down(sums[1]),above(second[0]),above(second[1]),above(maximum)]
    table=[]
    cells=64
    for k in range(cells):
        a=R.pi()*k/cells
        b=R.pi()*(k+1)/cells
        cos=[(a.union(b)*l).cos() for l in range(1,m+1)]
        table.append((b.cos().lower(),a.cos().upper(),cos))
    vals=[weights(i) for i in range(T*D)]
    out=Path("adj6_angular.txt")
    content="".join(" ".join(map(str,row))+"\n" for row in vals)
    if out.exists():assert content==out.read_text()
    else:
        with out.open('x') as g:g.write(content)
    print("Shapes",len(vals),vals[128],vals[256],vals[512])
if __name__=='__main__':calculate()

