"""Check physical angular prices on a whole neighborhood. Standard library only."""
from fractions import Fraction as F
import itertools as it, math
from collections import Counter
D=10**6
t,g,mu,lam,nu,dif,more=[F(x,D) for x in (642585,105090,859436,-21952,602152,17846,36201)]
h=F(55,1000)
tau=F(3,10)*h*h
delta=F(27,10000)
S=[(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]
E=[tuple(int(i==j)for j in range(3))for i in range(3)]
axis=[tuple(2*i for i in e)for e in E]
pairs=list(it.combinations(range(4),2))
attach=list(it.permutations(range(4),2))
order=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
D6=[2]*3+[1]*3
z0=(0,)*6
basis=[tuple(int(j==i) for j in range(6))for i in range(6)]
A=F(20711,100000)
def check_domain():
    a=F(969,1000)
    b=F(1031,1000)
    assert all((1+2/u)*(u-1)**2>delta for u in [a,b])
    assert 2*delta<h*h*a*a*(1+1/b**2)
    assert F(52,1000)**2>delta
    assert (b+F(26,1000))**2*delta<h*h
    assert delta/(2*a*(a+1))<tau
    assert 2*(A+F(1,2))**2>1
def dot(u,v):return sum(x*y for x,y in zip(u,v))
def norm(u):return dot(u,u)
def plus(u,v,s=1):return tuple(x+s*y for x,y in zip(u,v))
def scale(u,x):return tuple(x*a for a in u)
def root(q):
    assert q>=0
    if not q:return F(0)
    m=10**10
    return F(1+math.isqrt((q*m*m)//1),m)
def mat(x):
    return ((x[0],x[3],x[4]),(0,x[1],x[5]),(0,0,x[2]))
def mt(x,y):
    return tuple(dot(r,y) for r in zip(*mat(x)))
def project(x):
    mean=sum(x[:3])/F(3)
    return tuple(y-(mean if i<3 else 0) for i,y in enumerate(x)),mean
def dsq(x):return sum(a*a/F(b)for a,b in zip(x,D6))
def reducevalues(data):
    x=data[0]
    p,o=project([y-x for y in data[1:]])
    return x-h*root(dsq(p))+tau*min(o,0)
def parameters(x):
    z=mat((0,0,0,*x[3:]))
    T=[t+lam*a for a in x[:3]]
    R=[1+a-y for a,y in zip(x,T)]
    W=[x[5],x[4],x[3]]
    P=[]
    for s in S:
        P.append(tuple((s[i]*T[i]+dot(s,col)+mu*W[i])/8 for i,col in enumerate(zip(*z))))
    m=[dot(p,s)for p,s in zip(P,S)]
    e=[g+nu*(a-3*t/8)for a in m]
    c=[a-dif for a in e]
    f=[a+more for a in e]
    return construct(P,R,c,e,f)
def construct(P,R,c,e,f):
    m=[dot(p,s)for p,s in zip(P,S)]
    rows=[];checks=list(R)
    for d in S+axis:
        cost=[(1 if dot(s,d)>0 else -1)*dot(p,d) for s,p in zip(S,P)]
        if d in S:
            for i,y in enumerate(cost):checks.extend([y-m[i]/4,y+e[i]+c[i]-m[i]])
        else:
            for i,y in enumerate(cost):checks.append(y-f[i])
        rows.append((cost,d))
    for i,j in pairs:
        col=list(c)
        col[i]=m[i]+dot(P[i],S[j])
        col[j]=m[j]+dot(P[j],S[i])
        rows.append((col,plus(S[i],S[j],-1)))
    rows.append((e,(2,2,2)))
    rows.append((plus(m,e,-1),(3,3,3)))
    for i,j in attach:
        w=list(plus(m,c,-1))
        w[i]=m[i]-f[i];w[j]=m[j]-e[j]
        rows.append((w,plus(scale(S[i],2),S[j])))
    for k in range(3):rows.append((f,tuple(0 if i==k else 2 for i in range(3))))
    for i in range(4):
        checks.extend((m[i],m[i]/2-e[i],c[i]-m[i]/4,5*m[i]/8-f[i],e[i]-c[i],f[i]-e[i],2*c[i]-f[i]))
    terms=[]
    for cost,d in rows:
        alpha=tuple(F(min(a%4,(-a)%4),2) for a in d)
        terms.append(tuple(cost)+tuple(r*u for r,u in zip(R,alpha)))
    return checks,terms
def support(prices,signs):
    return tuple(sum(s*p*v[i] for s,p,v in zip(signs,prices,S+E))for i in range(3))
def positive(mat0):
    # Sylvester criterion, fraction-free elimination on a common denominator.
    d=math.lcm(*(v.denominator for r in mat0 for v in r))
    m=[[int(v*d) for v in r]for r in mat0]
    old=1
    for j in range(len(m)):
        p=m[j][j]
        if p<=0:return False
        for i in range(j+1,len(m)):
            for l in range(j+1,len(m)):
                val=p*m[i][l]-m[i][j]*m[j][l]
                assert val%old==0
                m[i][l]=val//old
        old=p
    return True
def test(u,row,detail=False):
    Y=[support(pr,u)for pr in row]
    a=Y[0]
    L0=[plus(plus(v,a,-1),tuple(dot(m,a) for m in mat(q)),-1)for v,q in zip(Y[1:],basis)]
    o=scale(tuple(map(sum,zip(*L0[:3]))),F(1,3))
    L=[plus(v,o,-1)if i<3 else v for i,v in enumerate(L0)]
    n=root(sum(norm(v)/z for v,z in zip(L,D6)))
    radius=(h*n+tau*root(norm(o)))/(1-h)
    error=(tau*root(norm(o))+h*h*n)/(1-h)
    return a,L,o,n,radius,error
def certify(info,k):
    a,L,o,n,radius,error=info
    odd=(k<4 or 14<=k<=26)
    ws=it.product([-A,0,A],repeat=3)if odd else [(0,0,0)]
    methods=Counter()
    for w in ws:
        y=plus(a,w)
        b=sum((F(1,2)+abs(x))**2 for x in w)if odd else F(1)
        margin=b-norm(y)
        assert margin>=0
        if radius==0:
            if margin==0:assert k<7
            methods['fixed']+=1;continue
        v=root(norm(y))
        if (v+radius)**2<b:
            methods['triangle']+=1;continue
        lin=[dot(y,x) for x in L]
        l=root(dsq(lin))
        if 2*h*l+2*v*error+radius**2<margin:
            methods['linear']+=1;continue
        tail=2*tau*max(0,dot(y,o))+2*tau*v*h*n/3+2*h*(n+v)*error+error**2
        Z=[mt(project(x)[0],y)for x in basis]
        M=[[dot(z,l1)+dot(z1,l)-dot(l,l1)for l1,z1 in zip(L,Z)]for l,z in zip(L,Z)]
        center=(l*20)//h
        for step in range(161):
            i=center+((step+1)//2)*(-1 if step%2 else 1)
            if i<=0:continue
            mu0=F(i,20)
            if margin<=tail+mu0*h*h:continue
            mat0=[[v0+(mu0*D6[p] if p==q else 0)for q,v0 in enumerate(vec)]+[lin[p]]for p,vec in enumerate(M)]
            mat0.append(lin+[margin-tail-mu0*h*h])
            if positive(mat0):
                methods['quadratic']+=1;break
        else:raise ValueError((k,w,a,float(margin),float(l),float(tail)))
    return methods
def run():
    if not __debug__:raise RuntimeError('enable assertions')
    check_domain()
    objs=[parameters(x)for x in [z0]+basis]
    checks=list(map(reducevalues,zip(*(x[0]for x in objs))))
    assert min(checks)>0
    print('affine inequalities',len(checks),'margin',float(min(checks)),flush=True)
    results=Counter()
    for k,row in enumerate(zip(*(x[1]for x in objs))):
        for sign in it.product([-1,1],repeat=6):
            data=test((-1,*sign),row)
            results.update(certify(data,k))
    assert sum(results.values())==(17*27+13)*64
    print(results)
    print('verified radius',h,'trace excess',delta)
if __name__=='__main__':run()
