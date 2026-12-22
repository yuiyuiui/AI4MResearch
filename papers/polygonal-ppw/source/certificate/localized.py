"""Localized high corrections and weighted angular error bounds."""
from sixth_regular import *
from hermite_w import env,D
if not __debug__:raise RuntimeError('assertions required')
ctx.prec=164
ctx.threads=1
def high(n):
    h=R(1)/n
    L,M=12,40
    c=reg.binomial(n,M+L)
    coef=(1+R('1.9')*h**3)/h
    data=[]
    for j in range(2):
        arr=[]
        lam=R(15 if j else 6)
        for l in range(1,L+1):
            values=[]
            for s in [-1,1]:
                m=((l+s*j*h)**2-lam*h*h).sqrt()
                assert m+2*h>=l or n==9 and j==1 and l==1 and s==-1
                u=m+l+2*h
                x=sum(c[d]*c[d+l]/(u+2*d)**2 for d in range(M+1))
                y=sum(c[d]*c[d+l]/(2*(u+2*d)) for d in range(M+1))
                tail=h*h*(4*h).exp()
                x+=tail*R(M)**(4*h-3)/(3-4*h)
                y+=tail*R(M)**(4*h-2)/(2-4*h)
                values.append((coef*x,coef*y,m-h))
            arr.append(values)
        data.append(arr)
    def hi(t,a,b,m):
        y=1/m-a/b
        if y.upper()<=t.lower():return ((a+b*t)*(-m*t).exp()).upper()
        return ((a+b*y)*(-m*y).exp()).upper()
    m=((1-h)**2-15*h*h).sqrt()
    f0=60*h**3/(m+h)
    assert 15*((n-1)**(-R(2))+16*h**3)<1
    tail=coef*h*4*(2*h).exp()*((m-h-1).exp()/(m-h)/4*R(L)**(-2+2*h)/(2-2*h)+h/2*R(L)**(-1+2*h)/(1-2*h))
    def bounds(t):
        ar=[]
        for xs in data:
            z=[sum(hi(t,*v) for v in pair) for pair in xs]
            ar.append([z[0],z[1],sum(z)+tail])
        return [max(v).upper() for v in zip(*ar)]
    u,v,w=bounds(R(0))
    feedback=w*f0/(1-f0)
    print(n,'high',*[z.str(8) for z in [u,v,w,feedback,feedback+w,tail]],flush=True)
    return bounds,feedback,feedback+w

def params(n):
    return tuple(map(R,[('.510','.1081','.0874','1.630','.681','.727','1.881'),
                       ('.361','.0787','.0714','1.507','.591','.653','1.681'),
                       ('.274','.0663','.0648','1.425','.523','.594','1.526'),
                       ('.210','.0595','.0624','1.363','.468','.546','1.401')][min(n,12)-9]))
def calculate(n):
    E,A,B,v0,beta,rf,rg=params(n)
    h=R(1)/n
    bounds,F,H=high(n)
    v,_=env(n,E,True)
    T=12
    rt=R(2).sqrt()
    @lru_cache(None)
    def data(i):
        a,b,c=bounds(R(i)/32)
        q=R('.3945')
        d0=30*(1+rg*h**3)*(a+F)+q*(12*(1+rf*h**3)*F+h**3*(6*H)**2)
        d1=30*(1+rg*h**3)*(b+F)+q*(12*(1+rf*h**3)*H+h**3*(6*H)**2)
        w=rf+rg+21*F+max((15*c+6*b).upper(),(6*c+15*b).upper(),(15*a).upper())
        return d0,d1,w
    def weights(i):
        d0,d1,w=data(i//(D//32))
        t=R(i)/D
        z=min(v0.upper(),v[i].upper()) if i>=D else v0*t**(-beta) if i else v0
        m=max((d0*(2+z)/3).upper(),(d1*z).upper())
        return [R(1),z-1 if i else z,m,(w*z)**2]
    arr=[weights(i) for i in range(T*D)]
    for i in range(len(arr)-2,0,-1):
        arr[i]=[max(x.upper(),y.upper()) for x,y in zip(arr[i],arr[i+1])]
    def ecc(t):
        if t==0:return R(2).zeta()
        z=(-2*t).exp()
        return z.polylog(2)-t*(1-z).log()
    def U2(t):
        y=(-2*h*t).exp()
        return ((1-y)*ab.vals(0,y)[0]/ab.u/h)**2/2
    S=[R(0)]*4
    X=[R(0)]*4
    Y=[R(0)]*4
    denom=R(0)
    a=R(1)/D
    for j,b in enumerate([R(0),beta,beta,2*beta]):
        w=R('1.000001')*arr[0][j]
        assert w*a**(-b)>=arr[1][j] or not j
        phi=2*w/(3-b)
        S[j]=phi*a**(3-b)
        X[j]=S[j]*ecc(R(0))
        Y[j]=4*A*(4*h*a).exp()*phi**2*a**(5-2*b)/(5-2*b)
    for i in range(1,len(arr)):
        t=R(i)/D
        v1=R(i+1)/D
        lo=U2(t)*(-2*h*v1).exp()
        up=U2(v1)*(-2*h*t).exp()
        denom+=lo*ecc(v1)/D
        x=up/D
        z=ecc(t)
        b=16*min((A*v1).upper(),B.upper())/((2*t).exp()-1)/(lo*D)
        for j,w in enumerate(arr[i]):
            S[j]+=x*w
            X[j]+=x*w*z
            Y[j]+=S[j]**2*b
    for j,w in enumerate(arr[-1]):
        Y[j]+=8*B*R('1.01')*(S[j]/T**3+2*w/3)**2*T**4*(-(2-4*h)*T).exp()/(2-4*h-R(4)/T)
    X=[R(1)]+[u/denom for u in X[1:]]
    Y=[u.sqrt() for u in Y]
    gamma=Y[0]+(1+Y[0]**2).sqrt()
    print(n,'localized',*[z.str(7) for z in [denom,gamma,*X,*Y]],flush=True)
    print('at j=1',*[z.str(7) for z in [x+2*y*gamma for x,y in zip(X,Y)]],flush=True)
    from cylinder_data import values
    vals=values(n)
    for k,vv in zip('H x1 x2 x3 y0 y1 y2 y3'.split(),[H,*X[1:],*Y]):
        assert vv<vals[k],(n,k,vv,vals[k])
    return X,Y
if __name__=='__main__':
    for n in range(14,8,-1):calculate(n)

