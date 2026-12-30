"""Standalone rational replay of the two half-space lists on the trace slice."""
from fractions import Fraction as F
from math import isqrt,lcm
from itertools import product,combinations,permutations
from pathlib import Path
from functools import lru_cache
from collections import Counter
import json
if not __debug__:raise RuntimeError('Assertions required')
root=Path(__file__).resolve().parent
edge=list(combinations(range(4),2))
cut=[tuple(int(i==a)-int(i==b) for i in range(3))for a,b in edge]
sign=[(1,i,j)for i in (1,-1)for j in (1,-1)]+[(2,0,0),(0,2,0),(0,0,2)]
group=[(2*i+d,2*j+d,2*k+d)for i,j,k,d in product(range(2),range(4),range(4),range(2))]
def reduce(d):
    def one(x):
        t=4*(x[0]//4)
        return tuple((u-t)%8 for u in x)
    return min(one(d),one([-i for i in d]))
classes=sorted(set(map(reduce,group)))
indices={c:i for i,c in enumerate(classes)}
assert len(group)==64 and len(classes)==36 and classes[0]==(0,0,0)
def idx(d):return indices[reduce(d)]
triangles=sorted(set((idx(x),idx(y),idx([i+j for i,j in zip(x,y)]))for x,y in product(group,repeat=2)))
def dot(x,y):return sum(i*j for i,j in zip(x,y))
def mv(M,x):return tuple(dot(r,x)for r in M)
def det(M):
    (a,b,c),(d,e,f),(g,h,i)=M
    return a*e*i+b*f*g+c*d*h-a*f*h-b*d*i-c*e*g
def pos(M):
    assert len(M)==3 and all(len(r)==3 and all(type(x)==int for x in r)for r in M)
    assert all(M[i][j]==M[j][i]for i,j in combinations(range(3),2))
    assert M[0][0]>0 and M[0][0]*M[1][1]>M[0][1]**2 and det(M)>0
def upward(x):return -((-x)//1)
D=10**8
coef=10**12
binary=list(product((0,1),repeat=3))[1:]
def elementary(record):
    kind,*terms=record
    if kind=='L':
        x,=terms
        assert tuple(x)in binary
        return [dot(u,x)**2 for u in cut],3
    if kind=='T':
        c,=terms
        assert len(c)==3 and all(tuple(x)in binary for x in c) and det(c)%2
        assert max(927**2+2*265**2,2*662**2+350**2,3*577**2)<10**6
        return [sum(dot(u,x)**2 for x in c)*10**6 for u in cut],3*2781**2
    assert kind=='P'
    weights,H=terms
    assert len(weights)==28 and all(type(y)==int and y>=0 for y in weights)and sum(weights)>0
    pos(H)
    labels=[(u,i)for u in binary for i,x in enumerate(binary)if dot(u,x)%2]
    for d in binary:
        b=[0]*7
        for (u,i),w in zip(labels,weights):
            if dot(u,d)%2:b[i]+=w
        for sig in product((1,-1),repeat=6):
            z=[sum(v*p*x[j]for v,p,x in zip((1,)+sig,b,binary))for j in range(3)]
            pos([[D*a-z[i]*z[j] for j,a in enumerate(r)]for i,r in enumerate(H)])
    return [D*dot(u,mv(H,u))for u in cut],3*sum(weights)**2
def upper(row,m):
    assert len(row)==5 and all(type(x)==int for x in row)
    a,b,c,e,f=(F(x,m)for x in row)
    assert min(a,e)>0
    return ((a,b,c),(0,e,f),(0,0,1/(a*e)))
def pull(H,v):
    a,b,c=H[0]
    _,e,f=H[1]
    x=F(v[0])/a;y=(v[1]-b*x)/e
    return x,y,a*e*(v[2]-c*x-f*y)
def encode(rows):
    v=lcm(*(F(x).denominator for r in rows for x in r))
    return tuple(tuple(int(x*v)for x in r)for r in rows),v
def payment(Y):
    a,b,c=(Y[j][j]for j in range(3))
    v=max(a,b,c);S=a*b+a*c+b*c
    assert min(a,b,c)>0 and a*b*c==1 and v>=1
    cap=F('.0123')
    if v*F('.875')**2>1:gain=cap
    else:
        k=next(F(q,1000) for t,q in [(910,299),(900,301),(875,310)]if v*t*t<=10**6)
        m=10**25
        x=F(isqrt((m*m*v)//1),m);y=x+F(1,m)
        assert x*x<=v<y*y
        low=(S-3)/10+F('.457')*(2*x+1/v-3)-(2*k-F('.114'))*(v-1/y)**2/6
        # No earlier payment library is used.
        gain=min(low,cap)
    return F('1.671372')+gain-S/2
def basis(j):
    assert type(j)==int and 0<=j<=6
    def to(v):
        if j==0:return tuple(v)
        h=(j-1)//2
        a,b,c=(v[(i+h)%3]for i in range(3))
        if not j%2:b=-b
        return ((a-b+c)/2,(a-b-c)/2,a+b)
    cols=[to([F(int(i==k))for i in range(3)])for k in range(3)]
    # Rows of the automorphism. The map above is its transpose.
    assert abs(det(cols))==1
    for v in ((1,1,1),(2,0,0),(0,2,0),(0,0,2)):
        x=mv(cols,v)
        assert all(t.denominator==1 and (t-x[0])%2==0 for t in x)
    return to
def term(t,H):
    if len(t)==4:
        j,l,k,w=t
        assert all(type(i)==int for i in t) and l in (0,1,2)and k>0
        e=F(k,1000)
        Y=tuple(tuple((e**-2 if i==l else e)*int(r==i)for i in range(3))for r in range(3))
        order=(0,1,2)
    else:
        assert len(t) in (7,8)
        j=t[0] if len(t)==8 else 0
        order=t[-7]
        assert sorted(order)==[0,1,2] and all(type(x)==int for x in order)
        Y=upper(t[-6:-1],10**7)
        w=t[-1]
    assert type(w)==int and w>=0
    fn=basis(j)
    cols=[]
    for a in H:
        p=fn(a)
        cols.append(pull(Y,[p[i]for i in order]))
    M,d=encode(list(zip(*cols)))
    def flag(v):
        if not j:return v[0]%2
        i=(j-1)//2
        return ((v[i]+(1 if j%2 else -1)*v[(i+1)%3])//2)%2
    return M,d,[w*flag(x) for x in classes],w*payment(Y)
R=10**10
def cost(X,Y,Z,d):
    # Dual upper bound on 2 R h of the vector after division by d.
    a,b,c=sorted((abs(X)*R,abs(Y)*R,abs(Z)*R),reverse=True)
    tau=1+isqrt(max(a*a+b*b+c*c,4*(a*a+b*b)//3,2*a*a))
    num=4*tau*tau
    for q in (a,b,c):num+=4*q*(q-tau)if 2*q>tau else -tau*tau
    assert num>=0 and d>0
    den=4*tau*d
    return (num+den-1)//den
def angles(g,terms,M,U,pad):
    divs,v=encode([mv(M,x)for x in sign])
    limit=(2*R*(D+pad))**2
    entries=[(a,b,c,d,col) for (a,b,c),d,col,_ in terms]
    @lru_cache(None)
    def test(n):
        x,y,z=n
        a,b,c,d,e,f,h=[(2*R*abs(i*x+j*y+k*z)+v-1)//v for i,j,k in divs]
        bins=[0]*len(g)
        for i,j,k,s,col in entries:
            val=cost(i[0]*x+i[1]*y+i[2]*z,j[0]*x+j[1]*y+j[2]*z,k[0]*x+k[1]*y+k[2]*z,s)
            for j0,t in enumerate(col):bins[j0]+=t*val
        top=max(A*a+B*b+C*c+E*d+F0*e+G*f+H*h+t for (A,B,C,E,F0,G,H),t in zip(g,bins))
        u=mv(U,n)
        assert top**2*D<limit*dot(n,u),n
        return top,u
    def mid(a,b):
        x,y,z=(i+j for i,j in zip(a,b))
        assert not ((x|y|z)&1)
        return x//2,y//2,z//2
    L=2**18
    todo=[((L,0,0),(0,y*L,0),(0,0,z*L))for y,z in product((-1,1),repeat=2)]
    cnt=0
    while todo:
        a,b,c=todo.pop()
        A,_=test(a);B,p=test(b);C,q=test(c)
        if (A*B*D<limit*dot(a,p)and A*C*D<limit*dot(a,q)and B*C*D<limit*dot(b,q)):
            cnt+=1
        else:
            x=mid(a,b);y=mid(b,c);z=mid(c,a)
            todo.extend([(a,x,z),(x,b,y),(z,y,c),(x,y,z)])
    count=test.cache_info().misses
    test.cache_clear()
    return cnt,count
def angular(rec,check=True):
    g=[[0]*7]+rec['g']
    assert len(g)==len(classes)and all(len(r)==7 and all(type(i)==int and i>=0 for i in r)for r in g)
    for i,j,k in triangles:
        assert all(x+y>=z for x,y,z in zip(g[i],g[j],g[k]))
    if 'M'in rec:
        H=upper([10**6,0,0,10**6,0],10**6)
        U=rec['M'];pad=0
    else:
        H=upper(rec['A'],10**6)
        U=rec.get('U',[[D*int(i==j)for i in range(3)]for j in range(3)])
        pad=rec['pad']
    pos(U)
    assert type(pad)==int and pad>=0
    terms=[term(h,H)for h in rec['h']]
    T=F(sum(g[idx(d)][j]for j,d in enumerate(sign)))+sum(t[-1]for t in terms)
    assert T>0
    used=angles(g,terms,H,U,pad)if check else (0,0)
    r=[]
    for e in cut:
        x=pull(H,tuple(sum(e)-i for i in e))
        r.append(dot(x,mv(U,x))/D)
    return r,12*(T/(D+pad))**2,used
def rebuild(check=True):
    out=[];n1=n2=0
    for i,line in enumerate((root/'witness.jsonl').read_text().splitlines()):
        v=json.loads(line)
        if v[0]=='A':
            m,d,(s,t)=angular(v[1],check);n1+=s;n2+=t
        else:m,d=elementary(v)
        assert min(m)>=0 and d>0
        row=[upward(F(coef*x,d))for x in m]+[-coef]
        assert all(type(x)==int and abs(x)<2**63 for x in row)
        out.append(row)
        if i%50==49:print('read',i+1,n1,n2,flush=True)
    print('all rows',len(out),'triangles',n1,'visits',n2,flush=True)
    return out
