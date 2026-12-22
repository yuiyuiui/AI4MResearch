"""Positive-turn density enclosures, including the weighted uniform deviation."""
from pentspec_cover import R, D, M, one, zero, printrow, h
def density(a,b,d,full):
    c=(b/(1-a*a)).upper()
    assert c<1
    f=min(one,((d+a*a+a*c*b)/((1-a*a)*(1-c*c))).upper())
    W=[None]*(M+1)
    V=[None]*(M+1) if full else None
    for i in range(M,-1,-1):
        r=(-R(i)/(5*D)).exp()
        t=r*(f+r)/(1+r*f)
        t=r*(c+t)/(1+c*t)
        B=r*r*(a+t)/(1+a*t)
        if i==M:
            assert 0<B<1
            v=2*B
            u=2*B/(1-B)
        else:
            v+=4*B/(5*D*(1+B))
            if full and i>=D:
                assert 0<B<1
                u+=4*B/(5*D*(1-B))
        W[i]=(-v).exp().lower()
        if full and i>=D: V[i]=u.exp().upper()
    assert W[0]>0 and all(W[i+1]>W[i] for i in range(M))
    return W,V

def boundary(a,b,turn):
    x=R('.06')
    rem=turn*h*x.sinh()*sum(one/(1-(j*R.pi()*R('.45')/5).cos()) for j in range(1,5))
    assert rem<1
    short=2*x*h*turn/(x/2).tanh()
    medium=4*x/((4*x).exp()-1)+a+b/2
    beta=max(short.upper(),medium.upper())
    assert 0<beta<R('1.110')
    printrow('outer remainder, short, medium',rem,short,medium)
    return beta

def product(W,V,beta):
    def P(i):
        y=(-2*h*i/D).exp()
        return (1-y)**2*(1-R('.34')*y)
    e=max((P(i+1)*max((V[i]-1).upper(),(1-W[i]).upper())).upper() for i in range(D,M))
    e=max(e,(V[M]-1).upper(),(1-W[M]).upper())
    for i in range(1,D):
        e=max(e,(P(i+1)*max(one,(V[D]*(R(i)/D)**(-beta)-1).upper())).upper())
    e=max(e,(4*h*h*V[D]*(one/D)**(2-beta)).upper())
    return e
