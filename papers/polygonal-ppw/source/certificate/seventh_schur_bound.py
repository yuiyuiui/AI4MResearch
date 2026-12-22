"""Schur integral for the nonlinear volume on the regular cylinder."""
from adjoint_mass import R,ctx,D
import ab_weights as ab
if not __debug__:raise RuntimeError
ctx.prec=164
ctx.threads=1
def schur(n=7):
    h=R(1)/n
    T=12
    A,B,beta=map(R,['.0625','.045','.874'])
    with open('seventh_weights.txt') as f:
        arr=[[R(x)/10**6 for x in line.split()] for line in f]
    assert len(arr)==D*T
    a=R(1)/D
    w0=R('1.000001')*arr[0][3]
    wt=arr[-1][3]
    tail=wt*(-2*h*T).exp()*(1+2*h*T)/(4*h*h)
    last=R(0)
    for i in range(T*D-1,0,-1):
        t=R(i)/D
        w=arr[i][3]
        arr[i][3]=tail+(-2*h*t).exp()*w*(t+a/2)*a
        tail=arr[i][3]
    arr[0][3]=tail+w0*a**(2-2*beta)/(2-2*beta)
    pre=w0*a**(3-2*beta)/(3-2*beta)
    for i in range(1,T*D):
        t=R(i)/D
        v=arr[i][3]
        u=arr[i+1][3] if i+1<T*D else wt*(-2*h*T).exp()*(1+2*h*T)/(4*h*h)
        arr[i][3]+=pre/t
        pre+=(v-u)*(t*t+t*a+a*a/3)/(t+a/2)
        assert arr[i][3]<arr[i-1][3]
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
    for j,b in enumerate([R(0),beta,beta,R(0)]):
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
        b=16*min((A*v1.tanh()).upper(),B.upper())/((2*t).exp()-1)/(lo*D)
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
    for value,cap in zip(X[1:]+Y,['.624','13.61','578','.302','.185','3.89','164']):
        assert value<R(cap)
if __name__=='__main__':schur()

