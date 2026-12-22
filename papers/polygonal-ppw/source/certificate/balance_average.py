from balance_arithmetic import R,ctx,rho,factorial
def avg(n,d=R('1.89')):
    h=R(1)/n
    def I(k):return R(2)**(1-k)*factorial(k)*R(k).zeta()
    # use worst kernel for both signed mass and ground
    den=I(5)-R('1.2')*h*I(6)-R('3.34')*h*h*I(7)
    def val(t):
        return t*h-(1-R(12).sqrt()*d*h**R('2.5')/(1-(-2*h*t).exp())**2).log()
    D=512
    rows=[(k,val(R(k)/20)) for k in range(30,121)]
    # precompute increasing W envelope
    W=[R(0)]*(10*D+1)
    for t,b in rows:
        i=t*D//20
        W[i]=max(W[i],(-2*b+2*h*(R(i)/D)).exp().lower())
    for i in range(1,len(W)):
        W[i]=max(W[i],W[i-1])
    for i in range(len(W)-2,-1,-1):
        W[i]=max(W[i],(W[i+1]*(-2*h/D).exp()).lower())
    loss=R('.001')
    for i in range(10*D):
        a=R(i)/D
        b=R(i+1)/D
        loss+=b**3*(a/a.sinh() if i else 1)**2*(1-R('1.2')*h*a+R('.8')*h*h*b*b)*(1-W[i])/D
    c=1-loss/den
    alpha=2*h/R("1.2").sqrt()
    return W[0],c,c*(1-alpha)/(1+alpha)
if __name__=='__main__':
    for n in range(18,32):print(n,*[t.str(8) for t in avg(n)])
