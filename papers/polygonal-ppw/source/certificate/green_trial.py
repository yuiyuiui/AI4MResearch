"""Capacity test on a centered disk. Companion to the manuscript."""
from green_bounds import R,ctx,profile,lam,pi,scale,vals
if not __debug__:raise RuntimeError('assertions required')
ctx.prec=164
ctx.threads=1
def run(m):
    n=m*400
    first=81*m
    last=396*m
    y0=R(81)/400
    def g(y):
        return (y/(1-y)).log()+1/(1-y)
    base=g(y0)
    def theta(y):
        f,df,_=vals(0,y)
        v=scale*(1-y)*f
        vr=2*y.sqrt()*scale*((1-y)*df-f)
        ph=-y.log()/(2*v)
        der=(-1/y.sqrt()-ph*vr)/v
        return der**2+lam*ph**2
    y=R(1)/n
    plus=(1+lam*y*y.log()**2/4)/y0
    minus=-R(6)*R('1.2')*y/y0
    assert profile(R(0))[1]<6 and scale**2<R('1.2')
    assert theta(R('.99'))<R('3.2') and profile(R('.99'))[1]<0
    plus+=n*R('3.2')*R('1.2')*2*R('.01')**2/2
    for i in range(1,last):
        low=R(i)/n
        y=(2*i+R(1)+R(0,1))/(2*n)
        v,Z=profile(y)
        w=y/y0 if i<first else 1+(1-y0)**2*(g(y)-base)
        plus+=theta(low).upper()*(v*v*w).upper()
        minus-= (Z*v*v*w).upper()
    assert minus>0
    ratio=plus/minus
    P=R('.405')*R('.225')/(2*pi*(1-R('.29')*R('.225')))*ratio
    cap=1024*((2*P).exp()-1)/lam
    print('mesh, ratio, log radius, cap',n,ratio.str(9),P.str(9),cap.str(9),flush=True)
    assert ratio<R('2.76') and cap<16
if __name__=='__main__':run(20)
