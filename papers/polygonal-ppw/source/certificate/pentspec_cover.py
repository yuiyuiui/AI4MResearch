"""A five-sided spectral budget with source-wise radial comparisons. See the corresponding derivation in the paper."""
import sys
from math import factorial
from flint import arb_poly
from balance_repair import R,ctx,reg,dk,rho,profile,modes
from projection_check import partial

if not __debug__:
    raise RuntimeError('assertions required')
precision=int(sys.argv[1]) if len(sys.argv)>1 else 164
assert precision>=164
ctx.prec=precision
ctx.threads=1
n=5
h=R(1)/n
H2=h**5
H=H2.sqrt()
qref=1/R('2.52683872972')
eta=R('1.32')
b=R('3.34')
D=1024
T=20
M=D*T
N=n-1
zero=R(0)
one=R(1)
quarter=R('.25')
def printrow(key,*a):
    print(key,*[z.str(9) for z in a],flush=True)
def initial():
    # (149) on d/H in [2,5.5], without invoking a sign restriction.
    g=R('1.01')
    c=R('.4')
    eps=g*H2/reg.B**2
    cap=reg.A*((R('.78')*eps).exp()-1)/H2
    assert eps<R('.11') and cap<R('30.2')
    best=R(10)
    grid=128
    assert dk(2)[0]*n**5<R('42.88') and dk(1)[1]>R('.0227')
    assert 2*c>rho*(1+R('.59')*c*H*18+R('1.64')*c*c*H2*18**2)
    for i in range(grid):
        d=2+R(7*i)/(2*grid)
        D=2+R(7*(i+1))/(2*grid)
        den=R('.1006')+H2*d*d
        for j in range(grid):
            z,Z=R(18*j)/grid,R(18*(j+1))/grid
            if d*d+den*z*z>R('30.2'):
                break
            val=1+R('.59')*c*H*Z+R('1.64')*c*c*H2*Z**2
            y=min(R('30.2'),(D**2+R('.183')*Z**2).upper())
            J=(D**2+R('.401')*D*Z)/R('.104')
            gs=g*(1+H2*y/reg.A)
            p=(gs+rho*y+2*H2*D**4/den)*H2/R('.0227')
            projection=H2*((1-c)*D*D+c*R('.155')*J)**2/den
            base=max((R('.232')*d*d).lower(),(R('.366')*d*d-R('.134')*R('42.88')*p**2).lower())
            v=(2*c-rho*val)*den-c*c*(reg.B+R('.607')/26)-R('.013')
            margin=base+min((v*z*z).lower(),(v*Z*Z).lower())-c*c*R('.607')*R('.06')*H2*J**2
            margin-=R('1.20')*c*H*D*D*Z+rho*(val-1)*D**2+projection+gs*val
            best=min(best,margin.lower())
    printrow('initial d/H >= 2 exclusion',best)
    assert best>R('.261')

def params(y):
    # The centered variance inequality for this y, iterated from the global cap.
    M=reg.A+R('30.2')*H2
    for _ in range(6):
        gap=(reg.A-qref*M).lower()
        assert gap>0
        J=(1/R(52).sqrt()+(M-reg.A+qref*M).sqrt()+y.sqrt()*H).upper()
        M=(reg.A+y*H2*(1+J**2/gap)).upper()
    assert M<reg.A+R(12)*H2 and gap>R('.1025') and J<R('.447')
    K=(qref/gap).upper()
    global kap0,kap,a
    kap0=(K*60/(60-K)).upper()
    kap=(K*120/(120-K)).upper()
    pivot=(reg.A*gap).lower()
    a=((1-eta/(eta-1)*J**2*y*H2/pivot)/(reg.B+y*H2)).lower()
    g1=(R('14.69')-a+R('1.30')*kap0).upper()
    gp=(R('14.69')*eta*reg.A**2/pivot-a+2*kap).upper()
    assert a>R('12.1') and a>2*kap and a>R('1.30')*kap0
    assert g1>0 and gp>0
    def charge(i):
        return (g1*i*i+gp*y*i+R('5.4')*y*y+R('5.795')*y).upper()
    p=(H2*(R('1.002')*M/reg.A+rho*(M-reg.A)/H2+2*H2*y*y/gap)/R('.0227')).upper()
    return charge,p,((M-reg.A)/H2).upper(),g1,gp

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
    assert val<R('.04414')

def preliminary():
    q=qref
    top=((q-rho)*reg.A*n**5).upper()
    g=reg.binomial(n,100)
    low=(n**5*sum(g[k]**2*(dk(k*n)[1]-rho*dk(k*n)[0]) for k in range(1,101))).lower()
    base=(n**5*sum(g[k]**2/(n*k+b)**6 for k in range(1,51))).lower()
    printrow('regular g, M4, M6',top,low,base)
    positive_trace()
    assert q>rho and top<R('1.002') and q<R('.396')
    assert low>R('.5723552') and base>R('.00153439')
    assert top/reg.A<R('5.795')
    assert R('14.69')>1/reg.B and 1+R('8.91')/30<R('1.30')
    return top,low,base

def sources():
    # Bracket integrals against K for U and for V.
    L=48
    def rows(i):
        def u(j):
            return dk(j)[i]/j**2
        val=[4*n**5*sum((l+1)*(u(n*l+k)-(n-k)*(u(n*l+n-1)-u(n*l+n+1))-u(n*l+2*n-k)) for l in range(L)) for k in range(2,4)]
        val.append(2*n**6*sum(l*(u(n*l-1)-u(n*l+1)) for l in range(1,L+1)))
        add=[2*(1+one/L)/(3*(L-1)**3)]*2+[n*(1-one/(n*L))**(-2)/(3*L**3)]
        return [(v.lower(),(v+z).upper()) for v,z in zip(val,add)]
    U,V=rows(0),rows(1)
    low=[(v[0]/u[1]-rho).lower() for u,v in zip(U,V)]
    high=[(v[1]/u[0]-rho).upper() for u,v in zip(U,V)]
    low.append(low[1])
    high.append(high[2])
    printrow('source mass U lower',*[x for x,y in U])
    printrow('signed lower',*low)
    printrow('signed upper',*high)
    assert min(low)>0 and max(high)<1-rho
    assert all(x[0]>R(v) for x,v in zip(U,['36.19413','4.205900','5.88336']))
    assert U[0][1]<R('36.195')
    assert all(x<R(v) for x,v in zip(high,['.307878','.357670','.444879','.444879']))
    return U,low,high

def factors(plus,U,a=None,b=None):
    # (167) with a squared degree-four polynomial in place of |1 - s z^4|^2.
    start=D if plus else 0
    s=1 if plus else -1
    if a is None:a,b=(R('.3'),zero) if plus else (R('.3'),R('.2'))
    poly=[one,a,b,-s*a,-s*one]
    c=[sum(x*y for x,y in zip(poly,poly[i:])) for i in range(5)]
    assert all(-s*c[k]>=0 for k in range(3,5))
    ref=[4*(R(2)*k*(N-k)/N**2)**2/(k*k*U[k-2][0]) for k in range(2,N)]
    ans=[(zero,)*5]*(M+1)
    # Integrate the numerators exactly with respect to dr/r.
    def powers(r):
        return [r**k for k in range(11)]
    def intsum(q):
        val=[sum(c[j]*(2 if j else 1)*q[4+j]/(4+j) for j in range(5))]
        for k in range(2,4):
            val.append(sum(-s*c[j]*(q[4+k-j]/(4+k-j)-q[4-k+j]/(4-k+j)) for j in range(k+1,5)))
        return val
    left=powers(zero)
    old=ints=[zero]*3
    extra=zero
    for i in range(M,start-1,-1):
        right=powers((-h*i/D).exp())
        denom=sum(u*(x if u>=0 else y) for x,y,u in zip(left,right,poly))
        val=intsum(right)
        assert denom>0 and all(x>y for x,y in zip(val,old))
        ints=[(w+(x-y)/denom**2).upper() for w,x,y in zip(ints,val,old)]
        if not plus:
            sup=sum(x*u for x,u in zip(right,poly))
            nr=right[1]
            extra=(extra+(right[4]-left[4])*(1-nr)/(2*(1+nr)*sup**2)).lower()
        ans[i]=(2*s*ints[0],*[4*z*z/U[j][0] for j,z in enumerate(ints[1:])],extra,c[0])
        old,left=val,right
    return ans,ref,sum(c[k]**2/U[k-2][0] for k in range(2,4))

def envelope(fac,amounts,plus=False):
    a,c=amounts[:2]
    if plus:
        return [(lead+2*(a*f+c*g).sqrt()).exp() if i>=D else zero for i,(lead,f,g,_,_) in enumerate(fac)]
    return [max(quarter,(lead-2*(a*f+c*g).sqrt()).exp().lower()) for lead,f,g,_,_ in fac]

def multipliers():
    knots=[0,1,2,3,4,5,6,8,10,12,14,16,20,24,28,32,40,48,56,64,80] # quarter units
    m4=[23,21,21,23,27,31,35,40,45,48,53,59,80,118,180,260,370,410,420,430,450]
    m6=[20,15,13,17,21,25,27,29,30,29,27,26,25,25,27,30,37,49,67,69,75]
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
    K=a0=Klo=last=zero
    out=[]
    maxima=[zero,zero]
    for i in range(M):
        t,v=R(i)/D,R(i+1)/D
        x,y=2*h*t,2*h*v
        f=partial(y)
        lower=Klo
        Klo+=4*n**3*last/D
        last=f[1]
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
        sup=[(pk(t,j)/hi).lower() for j in range(2,4)]+[(di(t)/hi).lower()]
        assert min(sup)>0
        z=(h*t).sinh()**2
        m=(h*v).sinh()**2
        a=R('.105')
        d=(K*di(v)/(D*lo)).upper()
        out.append((*vals,*sup,d,sup[-1]*z/(z+a),d*m/(m+a),sup[-1]*z/(z+1),d*m/(m+1),z,(lower*sup[-1]/D).lower()))
    printrow('Hardy delta upper',*maxima)
    assert maxima[0]<R('.918') and maxima[1]<R('.604')
    return out

def price(data,W,U,split4,split6,c=None):
    first=(R(8)/3*(1+(h/D)**2)/(8*D**4)).upper()
    tail=(16*n**3*reg.A*T*n/2*(-8*h*T).exp()/(1-(-R(2)*T).exp())**2/(8*h-1/R(T))).upper()
    def test(j,split):
        val=[(W[i+1]*(row[j] if c is None else row[0]+c*row[1])).lower() for i,row in enumerate(data)]
        cost=[(sum(a*row[l+2] for a,row in zip(val,data))/U[l][1]).lower() for l in range(3)]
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
        cost.append(min(check(split[0],4),check(split[1],6)))
        assert min(cost)>0
        return cost
    if c is not None:return test(0,split4)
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

def radial_moments(W,prim):
    step=D//256
    out=[]
    for k in range(2,128):
        _,v=modes(k)
        if k in prim:
            weighted=sum(val*W[j*step] for j,val in enumerate(prim[k]))-R('1e-27')
        else:
            weighted=v*W[0]
        out.append(weighted.lower())
    return out

def minrate(W,rad):
    rates=[]
    for k in range(2,128):
        u=modes(k)[0]
        assert alpha(k,a)>0 and alpha(k+1,a)>alpha(k,a)
        x=alpha(k,a)*rad[k-2]-kap*(1+1/sigma(k))*u
        rates.append(((k+b)**6*x).lower())
    tail=130*(alpha(128,a)*W[0]*(R(5)/8-4*R('14.69')/(128*130))-kap*(1+1/sigma(128))*432/(128*130**3))
    rates.append(tail.lower())
    rt=min(rates)
    assert rt>0,(rt,rates.index(rt)+2)
    return rt

def direct(r):
    return min([((dk(k)[1]+r/(k+b)**6)/dk(k)[0]-rho).lower() for k in range(2,128)]+[(dk(128)[1]/dk(128)[0]-rho).lower()])

def stepped(y,W,rad,top,low,base,steps):
    for _ in range(steps):
        charge,p,M0,g1,gp=params(y)
        c=minrate(W,rad)
        assert direct(c)>0
        i=y
        for j in range(3):
            raw=(rho*y+top+H2*charge(i)-c*base).upper()
            i=raw if j==2 else min(y,raw)
            assert i>0
        cost=charge(i)*H2
        m=(top-low+cost-c*base).upper()
        c_eff=(c*(1+H2*(g1*i+gp*y))).lower()
        yn=((top+cost)/direct(c)).upper()
        assert 0<yn<4
        y=min(y,yn)
    return y,p,c_eff,m,M0

def setup():
    print('working bits',precision,flush=True)
    initial()
    top,low,base=preliminary()
    U,lo,hi=sources()
    prim=primitives()
    data=kernels()
    fac,_,_=factors(False,U)
    W=[quarter]*(M+1)
    y=R(4)
    for j in range(6):
        y,p,c,m,M0=stepped(y,W,radial_moments(W,prim),top,low,base,4)
        prices=price(data,W,U,(8*D,8*D),None,c)
        assert m>0
        caps=[(m/x).upper() for x in prices]
        printrow('step %i w, c, m, d/H, p2, EL, E'%j,W[0],c,m,y.sqrt(),p,max(caps[:2]),max(caps))
        W=envelope(fac,caps)
    return top,low,base,U,hi,prim,data,y,p,max(caps[:2])
def spacing(data,U):
    def f(g):
        y=(R.pi()*g/n).sin()**2
        return 2*((R.pi()*g).sin()/n)**2/y*sum(row[-1]*row[-2]/(row[-2]+y) for row in data)
    A=U[2][0]
    F0=f(R('.425')).lower()
    F=f(R('.45')).lower()
    I=sum(row[-1]*row[-2]/(row[-2]+1) for row in data).lower()
    assert 2*A>F0>F and I>R('1.49')
    a=10*A/3
    c=2*I/25*(1-(R.pi()*R('.425')).cos())
    d=c**2/(4*(2*A-F))
    assert a+F>2*c+4*d
    first=a*F0/(a+F0)
    second=a-25*d-(-2*a+5*c+20*d)**2/(4*(a+F-2*c-4*d))
    printrow('gap I(1), F0, F, exclusion costs',I,F0,F,first,second)
    assert I>R('1.497') and F0>R('4.842') and F>R('4.366')
    assert first>R('3.883') and second>R('3.820')
    return min(first.lower(),second.lower())
