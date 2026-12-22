"""Second order coefficient bounds for the map from turn data to vertices.
Signed complex logarithm multipliers are evaluated only off the diagonal.
"""
from flint import arb as R,acb,ctx
if not __debug__:
    raise RuntimeError("assertions required")
ctx.prec=164
ctx.threads=1
PI=R.pi()
one=R(1)
F=R(5)
q=R(2)/5
root5=F.sqrt()
root2=R(2).sqrt()
c0=(PI/5).sin()
omega=[acb(0,2*PI*k/5).exp() for k in range(5)]
R0=(one/5).gamma()*(R(3)/5).gamma()/(5*(R(4)/5).gamma())
end=32
assert R0>R('1.17445')


def norm(*args):
    return sum(abs(a).upper()**2 for a in args).sqrt().upper()


def max0(x):
    return max(R(0),x.upper())


def endpoint(l):
    r=1-(-l).exp()
    D=[]
    for k in range(1,5):
        total=sum((omega[(-j*k)%5]*(1-omega[j]*r).log()).real for j in range(1,5))
        D.append(q*(l-total))
    T=[1-2*sum(r**j for j in range(k,5))/sum(r**j for j in range(5)) for k in range(1,5)]
    density=(-(1-q)*l).exp()*sum(r**j for j in range(5))**(-q)/R0
    return r,D,T,density


def interval(left,right):
    r=left[0].union(right[0])
    D=[a.union(b) for a,b in zip(left[1],right[1])]
    T=[a.union(b) for a,b in zip(left[2],right[2])]
    weight=left[3].union(right[3])
    A=[D[0]+T[0],D[1],D[2],D[3]-T[3],*T]
    z=[r*omega[j] for j in range(1,5)]
    def kernel(n):
        v=[w/(1-w)**n for w in z]
        return [sum((omega[(-j*k)%5]*f).real for j,f in enumerate(v,1))/5 for k in range(5)]
    H,G=kernel(1),kernel(2)
    B={}
    def active(j):
        if j==1:
            return [(0,1),(4,1)]
        if j==4:
            return [(3,-1),(7,1)]
        return [(j+3,1)]
    def append(i,j,v):
        idx=(min(i,j),max(i,j))
        B[idx]=B.get(idx,0)+v
    for k in range(1,5):
        for l in range(1,5):
            h=(k+l)%5
            v=G[0]-G[k]-G[l]+G[h]
            for j,w in active(l):
                append(k-1,j,2*w*(H[k]-H[h]))
                for i,u in active(k):
                    append(i,j,v*w*u)
    return A,B,weight

pairs=[(i,j) for i in range(8) for j in range(i,8)]
index=(0,1,1,0,2,3,3,2)
compressed=[(i,j) for i in range(4) for j in range(i,4)]


def pack(i,j):
    a,b=index[i],index[j]
    return min(a,b),max(a,b)


def degree(i,j):
    return (2+i%4+j%4)%5


class Radial:
    def __init__(self,n=64,step=8):
        assert n%step==0
        self.rows=[]
        total={key:R(0) for key in pairs}
        a=endpoint(R(0))
        for l in range(n*end):
            b=endpoint(R(l+1)/n)
            A,B,W=interval(a,b)
            if l%step==0:
                angles=[R(0)]*8
                vals={key:R(0) for key in pairs}
                weight=R(0)
            for i,j in pairs:
                v=B.get((i,j),R(0))
                total[i,j]+=(v+A[i]*A[j]/(1 if i!=j else 2))*W/n
                vals[i,j]=max(vals[i,j],abs(v).upper())
            angles=[max(x,abs(y).upper()) for x,y in zip(angles,A)]
            weight+=W.upper()/n
            if (l+1)%step==0:
                q2={z:[R(0)]*5 for z in compressed}
                for i,j in pairs:
                    q2[pack(i,j)][degree(i,j)]+=vals[i,j]/2
                u=[norm(*q2[z]) for z in compressed]
                r=b[0]
                shape=r/((1-r)**2+4*r*c0*c0)
                self.rows.append((weight.upper(),angles,u,shape.upper()))
            a=b
        self.coef=[[R(0)]*10 for _ in range(5)]
        for i,j in pairs:
            k=compressed.index(pack(i,j))
            self.coef[degree(i,j)][k]+=abs(total[i,j]).upper()/2
        self.tail=self.tail_bound()

    def tail_bound(self):
        e,b,u=R('.40'),R('.413'),R('.701')
        y=2*(PI/5-R('.281')).sin()
        vmax=1+2*b*e
        B=q*(R(50).sqrt()*b*u/(2*c0)+vmax*5*R(7).sqrt()*u**2/(2*y**2))
        a=R(end)
        J=b*(2+q*a)+u+e*B
        z=1-q-root5*e*q*b
        assert z>0
        return ((-(1-q)*a).exp()/R0*(B/(1-q)+root5/2*(root5*e*J).exp()*
                (J*J/z+2*J*q*b/z**2+2*(q*b)**2/z**3))).upper()

    def coefficient(self,v):
        return norm(*(sum(a*b for a,b in zip(row,v)) for row in self.coef))

    def remainder(self,e,b,u,w1,w2,z,u2):
        assert e<R('.40') and b<R('.413') and u<R('.701')
        # z bounds sqrt(2) times the first Fourier error divided by s.
        vmax=1+2*b*e
        delta=min(R('1.4').upper(),(R(10).sqrt()*u).upper())*e
        diam=(c0/(PI/5-delta/2).sin())**3/c0
        c3=q*5*R(7).sqrt()*u*u*(b+vmax*R(10).sqrt()*u*diam/6)
        v=[w1,w2,z,u2]
        x=[v[i]*v[j] for i,j in compressed]
        total=R(0)
        for weight,A,B,shape in self.rows:
            a=norm(A[0]*w1+A[4]*z,A[3]*w1+A[7]*z,
                   A[1]*w2+A[5]*u2,A[2]*w2+A[6]*u2)/root2
            q3=c3*shape
            q2=sum(j*k for j,k in zip(B,x))
            h=q2+e*q3
            J=a+e*h
            t=(root5*e*J).upper()
            f=(t.exp()-1-t-t*t/2)/t**3 if t>R('.01') else t.exp()/6
            total+=weight*e*(q3+root5*h*(a+e*h/2)+5*J**3*f)
        return self.coefficient(x),total.upper(),self.tail


if __name__=='__main__':
    rad=Radial()
    print('radial mass',R0.str(12),'tail',rad.tail.str(9))
    for row in rad.coef:
        print(' '.join(f'{float(v):.7f}' for v in row))
    print([c.str(8) for c in rad.remainder(*map(R,['.23','.32','.30','.32','.11','.053','.07']))])
