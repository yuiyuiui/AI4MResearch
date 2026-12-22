"""Check explicit differential and slope bounds for the comparison functions."""
from flint import arb as R, ctx
import sys
ctx.prec=int(sys.argv[1]) if len(sys.argv)>1 else 128
ctx.threads=1
if not __debug__:raise RuntimeError('assertions required')
N=36
ab=[R(x)+R(0,'1.01e-20') for x in ['5.78318596294678452117','14.68197064212389325721']]
def ratio_coeff(i):
    t=R(1)
    a=[t]
    for k in range(1,N+1):
        t=-t*ab[i]/(4*k*(k+i))
        a.append(a[-1]+t)
    assert abs(t)<R("1e-39")
    return a
coef=[ratio_coeff(i) for i in range(2)]
def vals(i,x):
    y,z,w=[R(0)]*3
    for a in reversed(coef[i]):
        y,z,w=x*y+a,x*z+y,x*w+2*z
    return tuple(v+R(0,'1e-31') for v in (y,z,w))
u=vals(0,R(1))[0]
v=vals(1,R(1))[0]
d=u/v
scale=ab[0].sqrt()/(2*R.pi().sqrt()*u)
gap=ab[1]-ab[0]
def test(x,r):
    f,df,ddf=vals(0,x)
    g,dg,ddg=vals(1,x)
    c=d*g/f
    dc=(d*dg-c*df)/f
    ddc=(d*ddg-c*ddf-2*dc*df)/f
    H=c+2*x*dc
    Zx=2*H*(3*dc+2*x*ddc)+2*c*dc*(1-gap*x)-gap*c*c
    ux=scale*(-f+(1-x)*df)
    assert f>0 and -ux>0 and dc<0
    return -Zx+R('1.4')*ux,scale*(1+r)*f,2*r*(-ux)
def main(k):
    out=[]
    for j in range(k):
        x=(R(2*j+1)+R(0,1))/(2*k)
        r=x.sqrt() if j else (R(1)+R(0,1))*(R(1)/k).sqrt()/2
        out.append(test(x,r))
        if 4*j>=k: assert out[-1][1]>R("1.35")
    low1,low2,high=min(t[0].lower() for t in out),min(t[1].lower() for t in out),max(t[2].upper() for t in out)
    print(k,low1,low2,high)
    assert low1>0 and low2>R("1.08") and high<R("1.53")
if __name__=='__main__':
    print('bits',ctx.prec,'scale',scale)
    main(4096)
    main(8192)
