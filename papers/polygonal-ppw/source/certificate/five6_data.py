"""Stream radial and trigonometric interval input to five6_int.cpp."""
from five18_regular import *
from contextlib import redirect_stdout
import sys, os, struct, math, time
if not __debug__:raise RuntimeError('enable assertions')
def emit(vals):
    data=[]
    for v in vals:
        if isinstance(v,(int,float)):
            data.extend([v,v])
            continue
        a=math.nextafter(float(v.lower()),-math.inf)
        b=math.nextafter(float(v.upper()),math.inf)
        assert math.isfinite(a) and math.isfinite(b)
        assert R(a)<=v.lower() and R(b)>=v.upper()
        data.extend((a,b))
    sys.stdout.buffer.write(struct.pack('='+str(len(data))+'d',*data))
def grid(N):
    z=[R(1)/65536]
    for p in range(-16,-2):
        x=R(2)**p
        K=max(N//32,N//(8 if p< -5 else 4))
        z.extend(x*(1+R(i+1)/K) for i in range(K))
    for lo,hi,d in [(R(1)/4,1,2*N),(1,4,N),(4,8,N//2),(8,16,N//4),(16,28,N//16)]:
        assert z[-1]==lo
        z.extend(lo+R(i+1)/d for i in range(int(float((hi-lo)*d))) if True)
    return z
def sup(x):return x.upper()
h=R(1)/5
rt=R(2).sqrt()
def weights(T,k3):
    n=5
    m=len(T)-1
    r=[(-h*t).exp() for t in T]
    result=[]
    for s in [1,-1]:
        x=[1-s*v**4 for v in r]
        w=[R(0)]*(m+1)
        for k,cap in [(2,R('.0291')),(3,k3)]:
            b=8-k
            y=lambda v:v**k-R(k)/b*v**b
            g=r[m]**k/(x[m]**2 if s==1 else 1)
            u=y(r[m])
            w[m]+=g*4/k*cap
            for i in range(m-1,-1,-1):
                v=y(r[i])
                g+=(v-u)/x[i+(s<0)]**2
                u=v
                w[i]+=g*4/k*cap
        result.append([v**(-1)*(s*y).exp() for v,y in zip(x,w)])
    def cap(i):
        a=max(R('.451'),result[1][i].lower())
        b=min((R('2.227')*max(R(1),T[i]**(-R('1.110')))).upper(),result[0][i].upper())
        z=(-T[i]).exp()
        c=(1-z)**(-4*h)
        assert 0<a<b and b>c
        return a,b,((b-c)/(b/c).log()).upper()
    return list(map(cap,range(m)))
def fterms():
    data=[]
    for i,w in enumerate((hc.U,hc.V)):
        sg=1 if integral({0:w.f[i]})>0 else -1
        ar=[]
        for j in range(-18,19):
            k=abs(5*j+i)
            p=w.f[5*j+i]
            assert all(a.is_zero() for l,a in enumerate(p.coeffs()) if l<k or (l-k)%2)
            y=Poly(p.coeffs()[k::2])
            assert y(R(1)).contains(0)
            v=[]
            a=R(0)
            for c in y.coeffs()[:-1]:
                a+=c
                v.append(sg*a)
            ar.append((k,Poly(v)))
        data.append(ar)
    @lru_cache(None)
    def shift(j):
        v=Poly([R(j)/128,1])
        return [[(k,y(v)) for k,y in part] for part in data]
    def get(r,t):
        y=r*r
        j=round(float(y)*128)
        u=y-R(j)/128
        f=ab.vals(0,y)[0]
        m=rt*ab.u/f
        U=(1-y)/m
        G=r*ab.d*ab.vals(1,y)[0]/f
        a,b=[[r**k*v(u)*m for k,v in part] for part in shift(j)]
        # On a proper subinterval use the mean and high error estimates separately.
        def err(i):
            ep=(hc.U,hc.V)[i].eps
            lam=[6,15][i]
            return min((ep*((h*t).sqrt()+((1+R(k).log())/(5-i)).sqrt())/U+
                    lam*h**3*(2*R(k)**(-R('1.2'))*min(R(1),(2*(-R('.48')*k*t).exp()).upper())+
                    R('1.03')/k*(-t/2).exp())).upper() for k in [128,512,2048,4096])
        A=[a[18+j]+a[18-j] for j in range(1,19)]
        B=[b[18+j]+b[18-j] for j in range(1,19)]
        C=[b[18+j]-b[18-j] for j in range(1,19)]
        return [U,G,a[18],b[18],err(0),err(1),*A,*B,*C]
    return get
def generate(N,M,k3):
    with redirect_stdout(sys.stderr):bt.regular(5)
    assert ctx.prec==320 and ctx.threads==1
    ctx.prec=172
    T=grid(N)
    vel=3
    mat=weights(T,k3)
    get=fterms()
    sys.stdout.buffer.write(struct.pack('=iii',len(T)-1,M,N))
    emit([hc.V.Q/hc.U.Q])
    for j in range(M):
        a=R(j)**2/M**2
        b=R(j+1)**2/M**2
        y=a.union(b)
        emit([b-a,(y/2).sin_pi(),(y/2).cos_pi(),*[ (k*y).cos_pi() for k in range(1,19)],*[(k*y).sin_pi() for k in range(1,19)]])
    for i,(p,q) in enumerate(zip(T,T[1:])):
        t=p.union(q)
        r=(-h*t).exp()
        z=(-t).exp()
        v=get(r,t)
        m=r*v[0]/h
        U=(2*h*t).sinh()
        D=t.sinh()
        u=(h*t).sinh()**2
        trial=[]
        for j in range(1,vel+1):
            a=j+3*h
            y=-rt*t*t*(-a*t).exp()/m
            trial.extend([y*(3+4*t-a*t*(1+t)),j*y*t*(1+t)])
        v0=min(R('.033'),(R('.052')*t.tanh()).upper())
        emit([p,q,r,z,m,D,v0,*mat[i],2*U**3/D**2,2*U*u/D**2,U/(2*h*D**2),u,*trial,*v[1:]])
    sys.stdout.buffer.flush()
if __name__=='__main__':
    a=time.time()
    generate(int(os.environ.get('N','128')),int(os.environ.get('W','128')),R(os.environ.get('M3','.338')))
    print('seconds',time.time()-a,file=sys.stderr)

