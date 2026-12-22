"""A six-sided spectral budget with source-wise radial comparisons. See the corresponding derivation in the paper."""
import sys
from math import factorial
from flint import arb_poly
from balance_repair import R,ctx,reg,dk,rho,profile,modes
from projection_check import partial
from hexagon_regular import refined,hc

if not __debug__:
    raise RuntimeError('assertions required')
precision=int(sys.argv[1]) if len(sys.argv)>1 else 164
assert precision>=164
ctx.prec=precision
ctx.threads=1
n=6
h=R(1)/n
H2=h**5
H=H2.sqrt()
kap0=R('3.81')*70/(70-R('3.81'))
kap=R('3.81')*140/(140-R('3.81'))
b=R('3.30')
D=1024
T=20
M=D*T
N=n-1
zero=R(0)
one=R(1)
quarter=R('.25')
def printrow(key,*a):
    print(key,*[z.str(9) for z in a],flush=True)
def cost(y):
    a=strength(y)
    delta=R('14.69')*(1+R('1.20')*reg.A**2/R('.0179'))+R('6.3')-2*a+2*kap+R('1.30')*kap0
    assert delta>0 and a>2*kap and a>R('1.30')*kap0
    return delta*y*y+6*y
def strength(y):
    return ((1-6*R('.46')**2*y*H2/R('.0179'))/(reg.B+y*H2)).lower()
def positive_trace():
    # (152) with U-V on the nonzero orders, keeping the old trace on the mean.
    p=[x-y for x,y in zip(profile(0),profile(1))]
    out=R(62)/(2*128**2)
    for k in range(2,128):
        row=[(z/(2*k+i+3),2*k+i+2) for i,z in enumerate(p) if not z.is_zero()]
        s=(sum(c*d/(i+j) for c,i in row for d,j in row)+R('1e-29'))/dk(k)[0]**2
        if k==2:
            first=s
        out+=s
    val=(out*(out-first)).sqrt()
    printrow('positive trace',val)
    assert val<R('.045')

def preliminary():
    refined(n)
    top=((hc.V.Q-rho*hc.U.Q)*n**5).upper()
    assert hc.V.Q>rho*hc.U.Q
    ma=(hc.U.Q-reg.A)*n**5
    ctx.prec=precision
    g=reg.binomial(n,100)
    low=(n**5*sum(g[k]**2*(dk(k*n)[1]-rho*dk(k*n)[0]) for k in range(1,101))).lower()
    base=(n**5*sum(g[k]**2/(n*k+b)**6 for k in range(1,51))).lower()
    printrow('regular T, ma, M4, M6',top,ma,low,base)
    positive_trace()
    assert ma>0 and ma<2 and top+rho*ma<2
    assert top<R('.990') and top/reg.A<6 and rho+8*H2<R('.395')
    lm=R('.395')*(reg.A+16*H2)
    gap=reg.A-lm
    assert gap>R('.1037') and R('.395')/gap<R('3.81')
    assert reg.A*gap>R('.0179') and lm+16*H2<R('.072')
    assert R('14.69')>1/reg.B
    assert 1/R(52).sqrt()+R('.072').sqrt()+4*H<R('.46')
    assert 1+R('8.91')/30<R('1.30')
    a=strength(R(16))
    assert a>R('12.1') and a-2*kap>3 and a-R('1.30')*kap0>6
    printrow('gap, pivot, a0, kappa0, kappa',gap,reg.A*gap,a,kap0,kap)
    return top,low,base

def sources():
    # Bracket integrals against K for U and for V.
    L=48
    def rows(i):
        def u(j):
            return dk(j)[i]/j**2
        val=[4*n**5*sum((l+1)*(u(n*l+k)-(n-k)*(u(n*l+n-1)-u(n*l+n+1))-u(n*l+2*n-k)) for l in range(L)) for k in range(2,5)]
        val.append(2*n**6*sum(l*(u(n*l-1)-u(n*l+1)) for l in range(1,L+1)))
        add=[2*(1+one/L)/(3*(L-1)**3)]*3+[n*(1-one/(n*L))**(-2)/(3*L**3)]
        return [(v.lower(),(v+z).upper()) for v,z in zip(val,add)]
    U,V=rows(0),rows(1)
    low=[(v[0]/u[1]-rho).lower() for u,v in zip(U,V)]
    high=[(v[1]/u[0]-rho).upper() for u,v in zip(U,V)]
    low.append(low[2])
    high.append(high[3])
    printrow('source mass U lower',*[x for x,y in U])
    printrow('signed lower',*low)
    printrow('signed upper',*high)
    assert min(low)>0 and max(high)<1-rho
    return U,low,high

def factors(plus,U):
    # (167) with a squared degree-five polynomial in place of |1 - s z^5|^2.
    start=D if plus else 0
    s=1 if plus else -1
    a,b=(R('.29'),R('.08')) if plus else (R('.27'),R('.16'))
    poly=[one,a,b,-s*b,-s*a,-s*one]
    c=[sum(x*y for x,y in zip(poly,poly[i:])) for i in range(6)]
    assert all(-s*c[k]>0 for k in range(3,6))
    ref=[4*(R(2)*k*(N-k)/N**2)**2/(k*k*U[k-2][0]) for k in range(2,N)]
    ans=[(zero,)*4]*(M+1)
    # Integrate the numerators exactly with respect to dr/r.
    def powers(r):
        return [r**k for k in range(11)]
    def intsum(q):
        val=[sum(c[j]*(2 if j else 1)*q[5+j]/(5+j) for j in range(6))]
        for k in range(2,5):
            val.append(sum(-s*c[j]*(q[5+k-j]/(5+k-j)-q[5-k+j]/(5-k+j)) for j in range(k+1,6)))
        return val
    left=powers(zero)
    old=ints=[zero]*4
    for i in range(M,start-1,-1):
        right=powers((-h*i/D).exp())
        denom=sum(u*(x if u>=0 else y) for x,y,u in zip(left,right,poly))
        val=intsum(right)
        assert denom>0 and all(x>y for x,y in zip(val,old))
        ints=[(w+(x-y)/denom**2).upper() for w,x,y in zip(ints,val,old)]
        ans[i]=((2*s*ints[0]).exp(),*[4*z*z/U[j][0] for j,z in enumerate(ints[1:])])
        old,left=val,right
    return ans,ref

def envelope(fac,amounts,plus=False):
    a,c,d=amounts[:3]
    if plus:
        return [lead*(2*(a*f+c*g+d*w).sqrt()).exp() if i>=D else zero for i,(lead,f,g,w) in enumerate(fac)]
    return [max(quarter,(lead*(-2*(a*f+c*g+d*w).sqrt()).exp()).lower()) for lead,f,g,w in fac]

def multipliers():
    knots=[0,1,2,3,4,5,6,8,10,12,14,16,20,24,28,32,40,48,56,64,80] # quarter units
    m4=[17,17,17,21,26,30,34,38,40,41,42,43,47,53,62,74,103,153,222,300,450]
    m6=[20,17,16,20,23,25,27,29,29,28,26,24,21,19,17,17,18,21,26,47,65]
    def generate(ys):
        for j in range(len(knots)-1):
            a,c=knots[j]*D//4,knots[j+1]*D//4
            step=R(ys[j+1]-ys[j])/(100*(c-a))
            for i in range(a,c):
                lo=R(ys[j])/100+(i-a)*step
                hi=lo+step
                yield min(lo.lower(),hi.lower()),max(lo.upper(),hi.upper()),D*step
        s=R(ys[-1])/100
        assert 0<2*h*(s+1/s)/3<1
    return list(generate(m4)),list(generate(m6))

def kernels():
    shape=multipliers()
    state=[(zero,)*5]*2
    K=a0=zero
    out=[]
    maxima=[zero,zero]
    for i in range(M):
        t,v=R(i)/D,R(i+1)/D
        x,y=2*h*t,2*h*v
        f=partial(y)
        K+=4*n**3*f[1]/D
        a1=(1-(-2*v).exp())**(4*h)
        q=(t/t.sinh())**2 if i else one
        vals=[]
        for j in (0,1):
            L,U,F,G,prev=state[j]
            now=(1-(-b*y).exp()*sum((b*y)**k/factorial(k) for k in range(6)))/b**6 if j else f[3]
            if j or y<=1:
                m,z=prev,now
            else:
                err=(y-x)*y*y*(-x).exp()
                m,z=prev-err,prev+err
            assert m>=0
            if i:
                da=a1-a0
                assert 2*h*da<D*a0 and da>0
                lu=L+(m+2*h*F)/(D*a1)
                lf=F+da*L
                uu=(U+(z+2*h*G)/(D*a0))/(1-2*h*da/(D*a0))
                ug=G+da*uu
                C=x+t*(m+2*h*F)/(a1*uu)
            else:
                lu=lf=C=zero
                uu=y.exp()*v/a1*(y**6/(720*(7-4*h)) if j else y**3/(3*(4-4*h)))
                ug=uu*a1
            if 2*v<=1:
                C=max(C.lower(),((7-4*h-b*y) if j else (1-R('1.275')*y**2)*(4-4*h-2*y)).lower())
            assert C>1
            low,high,slope=shape[j][i]
            delta=2*h*(high**2+q)/(low*(C-1)+slope*(v if slope<0 else t))
            assert 0<delta<1,(i,j,delta)
            maxima[j]=max(maxima[j],delta.upper())
            vals.append((n**3*(16 if j else 4*(1-rho))*a0*L*(1-delta)/(1+delta)/D).lower())
            state[j]=lu,uu,lf,ug,now
        a0=a1
        if not i:
            continue
        # Opposite endpoints for positive, increasing numerator and denominator.
        di=lambda u:n*(2*h*u).sinh()/4
        pk=lambda u,j:((2*h*(n-j)*u).sinh()-(n-j)*(2*h*u).sinh())/2
        lo,hi=t.sinh()**2,v.sinh()**2
        sup=[(pk(t,j)/hi).lower() for j in range(2,5)]+[(di(t)/hi).lower()]
        assert min(sup)>0
        z=(h*t).sinh()**2
        m=(h*v).sinh()**2
        a=R('.105')
        d=(K*di(v)/(D*lo)).upper()
        out.append((*vals,*sup,d,sup[-1]*z/(z+a),d*m/(m+a),sup[-1]*z/(z+1),d*m/(m+1)))
    printrow('Hardy delta upper',*maxima)
    return out

def price(data,W,U,split4,split6):
    first=(R(8)/3*(1+(h/D)**2)/(8*D**4)).upper()
    tail=(16*n**3*reg.A*T*n/2*(-10*h*T).exp()/(1-(-R(2)*T).exp())**2/(10*h-1/R(T))).upper()
    def test(j,split):
        val=[(W[i+1]*row[j]).lower() for i,row in enumerate(data)]
        cost=[(sum(a*row[l+2] for a,row in zip(val,data))/U[l][1]).lower() for l in range(4)]
        def check(split_at,col):
            a=c=zero
            left=R(10)
            for i in range(split_at-2,-1,-1):
                a+=val[i]*data[i][col]
                c+=data[i][col+1]
                left=min(left,(a/c).lower())
            left=min(left,(a/(c+first)).lower())
            a=c=zero
            right=R(10)
            for i in range(split_at-1,M-1):
                a+=val[i]*data[i][col+2]
                c+=data[i][col+3]
                right=min(right,(a/c).lower())
            right=min(right,(a/(c+tail)).lower())
            return min(left,right)
        cost.append(min(check(split[0],5),check(split[1],7)))
        assert min(cost)>0
        return cost
    return test(0,split4),test(1,split6)

def sigma(k):
    choices=['.255','.19','.145','.116','.095','.079','.067','.057','.05','.043','.038','.034','.031','.029','.026']
    return R(choices[k-2] if k<=16 else '.020' if k<32 else '.014')
def alpha(k,a):
    return a-kap*(1+sigma(k))*(1+one/(k*k+13))
def primitives():
    p=profile(1)
    out={}
    for k in range(2,20):
        def f(j):
            return arb_poly([x/(2*k+2+i+j) for i,x in enumerate(p)])
        r=f(-1)**2+f(1)**2
        z=2*k+4
        antiderivative=arb_poly([x/(z+i) for i,x in enumerate(r.coeffs())])
        def primitive(i):
            radius=(-h*i/D).exp()
            return radius**z*antiderivative(radius)
        step=D//256
        nodes=[primitive(i) for i in range(0,M+1,step)]
        assert nodes[-1]>0 and all(a>b for a,b in zip(nodes,nodes[1:]))
        out[k]=[(a-c).lower() for a,c in zip(nodes,nodes[1:])]+[nodes[-1].lower()]
    return out

def minrate(a,W,prim):
    assert a>R('12.1') and a<R('14.69')
    rates=[]
    step=D//256
    for k in range(2,128):
        u,v=modes(k)
        assert alpha(k,a)>0 and alpha(k+1,a)>alpha(k,a)
        if k in prim:
            weighted=sum(val*W[j*step] for j,val in enumerate(prim[k]))-R('1e-27')
        else:
            weighted=v*W[0]
        x=alpha(k,a)*weighted-kap*(1+1/sigma(k))*u
        rates.append(((k+b)**6*x).lower())
    tail=130*(alpha(128,a)*W[0]*(R(5)/8-4*R('14.69')/(128*130))-kap*(1+1/sigma(128))*432/(128*130**3))
    rates.append(tail.lower())
    rt=min(rates)
    assert rt>0, (rt,rates.index(rt)+2)
    return rt,rates.index(rt)+2

def budget():
    print('working bits',precision,flush=True)
    top,low,base=preliminary()
    U,lo,hi=sources()
    y=R(16)
    def direct(r):
        return min([((dk(k)[1]+r/(k+b)**6)/dk(k)[0]-rho).lower() for k in range(2,128)]+[(dk(128)[1]/dk(128)[0]-rho).lower()])
    r,k=minrate(strength(y),[quarter],{})
    printrow('initial rate',r)
    assert direct(r)>0
    for _ in range(5):
        y=((top+cost(y)*H2)/direct(r)).upper()
        assert y<16
    printrow('initial y',y)
    prim=primitives()
    data=kernels()
    fac,_=factors(False,U)
    W=[quarter]*(M+1)
    for j in range(9):
        r,k=minrate(strength(y),W,prim)
        p,q=price(data,W,U,(3*D,155*D//64),(8*D,8*D))
        m=(top-low+cost(y)*H2-r*base).upper()
        assert m>0
        price0=[(x+r*z).lower() for x,z in zip(p,q)]
        caps=[(m/x).upper() for x in price0]
        e=max(caps)
        er=max((x*z).upper() for x,z in zip(hi,caps))
        budget6=(n*max(caps[3:])).upper()
        assert direct(r)>0
        yn=((top+cost(y)*H2)/direct(r)).upper()
        assert 0<yn<16
        printrow('step %i rate at %s, w, r, m, d/H, E, ER, 6W'%(j,k),W[0],r,m,yn.sqrt(),e,er,budget6)
        y=yn
        W=envelope(fac,caps)
    printrow('direct moment ratio lower',direct(r))
    assert direct(r)>R('.6005')
    printrow('fourth',*p)
    printrow('sixth',*q)
    printrow('joint',*price0)
    printrow('caps',*caps)
    fp,betas=factors(True,U)
    beta=R(4)/N+2*sum(x*z for x,z in zip(caps,betas)).sqrt()
    wp=envelope(fp,caps,True)
    printrow('W-, W+(1), beta',W[0],wp[D],beta)

    amax=R('1.415')
    betaA=R(4)/N+(beta-R(4)/N)*(1-R('6.31063')*(amax-1)**2/(5*caps[3])).sqrt()
    x=R('0.17')*h
    remainder=amax/n*x.sinh()*sum(one/(1-(j*R.pi()*R('.458')/n).cos()) for j in range(1,n))
    betaB=2*x*amax/n/(x/2).tanh()
    betaC=4*x/((N*x).exp()-1)+beta-R(4)/N
    printrow('beta A, B, tail, C',betaA,betaB,remainder,betaC)
    def P(t):
        y=(-2*h*t).exp()
        return (1-y)**2*(1-R('.34')*y)
    v=R('2.006')
    bet=R('.944')
    e=max((P(R(i+1)/D)*max((wp[i]-1).upper(),(1-W[i]).upper())).upper() for i in range(D,M))
    e=max(e,(wp[-1]-1).upper(),(1-W[-1]).upper())
    printrow('D0 eta after one',e)
    for i in range(1,D):
        e=max(e,(P(R(i+1)/D)*(v*(R(i)/D)**(-bet)-1)).upper())
    e=max(e,(4*h*h*v*(one/D)**(2-bet)).upper())
    printrow('e_*',e)
    assert r>R('87.37') and m<R('.22878')
    assert all(x>R(z) for x,z in zip(p,['.2626','.3009','.3168','.3226','.3186']))
    assert all(x>R(z) for x,z in zip(q,['.003158','.002541','.002187','.001280','.001274']))
    assert all(x<R(z) for x,z in zip(caps,['.4248','.4375','.4504','.5264','.5321']))
    assert y.sqrt()<R('1.293') and er<R('.2541') and budget6<R('3.193')
    assert min(W)>R('.502') and wp[D]<R('2.005') and beta<R('.985')
    assert remainder<1 and max(betaA,betaB,betaC)<bet and e<R('.070')
    print('checked all budget and density inequalities',flush=True)

if __name__=='__main__':
    budget()
