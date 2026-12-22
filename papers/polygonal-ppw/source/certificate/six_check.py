"""A six-sided nonpositive-turn test. Companion to convolution_check.py."""
from convolution_check import R,ctx,reg,rho,rad,hc,np,dk,arb_poly,redirect_stdout,StringIO,comb
from functools import lru_cache
import ab_weights as ab
ctx.prec=164
ctx.threads=1
if not __debug__:raise RuntimeError('assertions required')

@lru_cache(None)
def dual(k):
    f=reg.series(0,reg.roots[0])
    a=R('.34')
    c=[1,-2-a,1+2*a,-a]
    q=[sum(c[j]*f[i-j] for j in range(4) if 0<=i-j<len(f)) for i in range(len(f)+3)]
    return 2*reg.A/reg.integral(0,0)*sum(u*v/((2*k+4+2*i+2*j)*(2*k+2+2*i)*(2*k+2+2*j)) for i,u in enumerate(q) for j,v in enumerate(q))+R('1e-30')

def profile():
    v=R(0)
    l=R(1)
    N=4096
    for j in range(N):
        x=(R(2*j+1)+R(0,1))/(2*N)
        f,fp,fpp=ab.vals(0,x)
        g,gp,gpp=ab.vals(1,x)
        c=ab.d*g/f
        cp=(ab.d*gp-c*fp)/f
        cpp=(ab.d*gpp-c*fpp-2*cp*fp)/f
        l=min(l,(2*cp**2+2*c*cpp).lower())
        v+=((x*c*c-rho)*(1-x)*f)**2
    u=2*(v/N*reg.A/reg.integral(0,0)/30).sqrt()/reg.B
    assert l>R('.68') and u<R('.59')
    print('profile curvature',l.str(9),'energy linear',u.str(8))
    b=R('.34')
    c=(arb_poly([1,-1])**4*arb_poly([1,-b])**2).coeffs()
    t0=t1=R(60)/(R('.74')*2*128**2)
    for k in range(2,128):
        d=dk(k)[0]
        t0+=sum(a*(R(1)/(4*(k+j+1)**2)-dk(k+j)[0]) for j,a in enumerate(c))/d
        t1+=sum(a/(4*(k+j+1)*(k+j+2)) for j,a in enumerate(c))/d
    print('trace radial and angular',t0.str(8),t1.str(8))
    assert t0<R('.36') and t1<R('.36')
    assert reg.value(2,R(26))>0 and reg.value(3,R(40))>0
    assert rad.mu(1,1)>R('.0227') and reg.integral(0,0)>R('.2')
    assert all(2*(k+1)**3*dk(k)[0]>R('.74') for k in range(2,5))
def rate(n,par):
    rm,xm,bm,zm,tm,wm=par
    r,x,b,z,t,w=[R(a)/m for a,m in zip(par,(1000,100,100,1000,100,100))]
    assert r>R('.021') and x<R('.32')
    d=[R(0),R(0)]
    for k in range(2,128):
        u,v,q=dk(k)
        J=dual(k) if k<=12 else q/(k*k+13)
        cost=n**3*(v-(rho+x-(b if k==2 else 0))*u-2*J/r)
        assert cost>0,(n,par,k,cost)
        d.append(z*(-2*k*t/n).exp()/cost)
    if not zm:return r,x,b,z
    assert t>R('1.06') and z<R('1.7')
    # k>=128, f_k >= .27/(2(k+1)^3). Upper-bound weighted and raw tails.
    M,L=416,12
    def bound(k):return 2*z*(k+1)**3*(-2*k*t/n).exp()/(n**3*R('.27'))
    d += [bound(k) for k in range(128,M)]
    y=R('.10')
    assert ((y-2*t/n).exp()*(R(M+2)/(M+1))**3)<R('.84')
    D=sum(d)+bound(M)/R('.16')
    D1=sum(q*(i*y).exp() for i,q in enumerate(d))+bound(M)*(M*y).exp()/R('.16')
    a=D.sqrt()/n
    assert 0<a<R('.65')
    d=arb_poly(d)
    p=arb_poly([1])
    rows=[]
    for j in range(1,L+1):
        p=(p*d).truncate(M)
        u=j*j*n**(2*j-2)
        rows.append([p[k]/u for k in range(M)]+[(-M*y).exp()*D1**j/u])
    tail=D.sqrt()*a**L/((L+1)*(1-a))
    weights=[max(q.upper() for q in row).sqrt() for row in rows[1:]]
    weights=[w]+[(1-w)*q/sum(weights) for q in weights]
    value=max(sum(q/u for q,u in zip(col,weights)).upper() for col in zip(*rows))
    a=1-R(1)/n
    S=4/a**2*sum((-2*a*t*j).exp()/j**2 for j in range(1,25))
    slack=S-(value.sqrt()+tail)**2
    assert slack>0,(n,par,slack)
    return r,x,b,z


params=[
(28,-20,40,1510,135,92),(34,-20,40,1527,135,92),(34,-8,40,1237,130,92),
(34,4,40,921,122,92),(34,12,60,697,113,92),(40,-20,40,1539,135,92),
(40,-12,40,1357,135,92),(40,-4,40,1156,130,92),(46,-20,40,1547,135,92),
(46,-8,40,1271,135,92),(46,4,40,967,126,92),(46,12,60,750,117,92),
(46,16,60,633,113,92),(46,20,60,508,108,92),(58,-4,40,1188,135,92),
(58,16,60,663,117,92),(64,4,40,995,130,92),(64,12,60,790,122,92),
(64,16,60,674,117,92),(64,20,60,557,113,92),(70,16,60,683,113,88),
(90,-20,40,1553,135,92),(90,8,40,913,130,92),(90,16,60,700,122,92),
(22,22,55,0,0,0),(28,26,45,0,0,0),(34,28,34,0,0,0),
(40,30,27,0,0,0),(46,31,23,0,0,0),(52,31,20,0,0,0)]
def check(m):
    n=6
    g=R('.990')
    with redirect_stdout(StringIO()):hc.startcheck('trial_6_14_9.json',950,256)
    assert hc.n==n and (hc.V.Q-rho*hc.U.Q)*n**5<g
    ctx.prec=164
    H=R(1)/(R(n)**5).sqrt()
    C=R('.21')
    eps=g*H**2/reg.B**2
    assert eps<R('.047')
    cap=reg.A*((2*C*eps).exp()-1)/H**2
    M=reg.A+cap*H**2
    gap=reg.A-(rho+g*H**2/reg.A)*M
    assert cap<16 and gap>R('.1038') and M<R('.175')
    assert (M-gap).sqrt()+(R(1)/40).sqrt()<R('.426')
    assert M*(1-rho)<R('.107') and reg.A-reg.B>R('.104')
    assert 2*(reg.B-R(1)/26)<R('.06')
    arr=[rate(n,p) for p in params]
    r,x,b,u=np.array([[float(q) for q in row] for row in arr]).T
    cu=dk(2)[0]
    worst=R(1)
    for i in range(m):
        d,D=R(4*i)/m,R(4*(i+1))/m
        if d*d>cap:continue
        zz=np.arange(m)*13/m
        ps=float(H)*(1.005+.394*np.minimum(float(cap),float(D)**2+.175*(zz+13/m)**2)+.214*float(H)**2*((float(D)**2+.426*float(D)*(zz+13/m))/.104)**2)/.0227
        idx=(u[:,None]+np.minimum(x*float(d)**2,x*float(D)**2)[:,None]-r[:,None]*zz**2-b[:,None]*float(cu)*ps**2).argmax(axis=0)
        for j in range(m):
            z,Z=R(13*j)/m,R(13*(j+1))/m
            if d*d+gap*z*z>cap:continue
            rr,xx,bb,v=arr[idx[j]]
            N=1+R('.59')*H*Z+R('1.64')*H**2*Z**2
            J=(D**2+R('.426')*D*Z)/R('.104')
            C=R('1.394')*J+R('1.28')*Z**2
            Q=(2-rho*N)*gap-reg.B-rr
            V=min(cap.upper(),(D**2+M*Z**2).upper())
            gs=g*(1+V*H**2/reg.A)
            P2=H*(gs+rho*V+R('.214')*H**2*J**2)/R('.0227')
            val=v+min((xx*d*d).lower(),(xx*D*D).lower())+min((Q*z*z).lower(),(Q*Z*Z).lower())-bb*cu*P2**2
            val-=R('1.20')*H*D*D*Z+rho*(N-1)*D**2+R('.107')*H**2*C**2+gs*N
            val-=R('.607')*(Z**2/26+R('.06')*H**2*J**2)
            if val.lower()<worst:
                worst=val.lower()
                where=[i,j,int(idx[j])]
    print(n,m,'cap',cap.str(9),'gap',gap.str(9),'margin',worst.str(9),where,flush=True)
    assert worst>0
if __name__=='__main__':
    profile()
    check(256)

