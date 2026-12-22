"""Interval check of the two disk moments for the conformal correction."""
from ab_weights import R,ctx,vals,d
from sys import argv
ctx.prec=150
if not __debug__:raise RuntimeError('assertions required')
for n in [2048,4096]:
    den=num=loss=R(0)
    for j in range(n):
        x=(R(2*j+1)+R(0,1))/(2*n)
        f,df,_=vals(0,x)
        g=vals(1,x)[0]
        assert df<0
        h2=x*(d*g/f)**2
        w=x**2*((1-x)*f)**2
        den+=w
        num+=w*h2
        loss+=w*(1-h2)**2
    print(n,num/den,loss/den)
    assert num/den>R(".71") and loss/den<R(".12")
