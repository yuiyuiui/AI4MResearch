"""Interval-gradient shape boxes for the same all-phase Rayleigh test."""

from fractions import Fraction as F
import math

import HESSIAN_BRIDGE_CERTIFICATE as bridge
import HESSIAN_REAL_CELL_CERTIFICATE as pilot
from MID_FIBER_INTERVAL import Interval, ONE, PI, SCALE, exp_interval
import TRANSPORT_BRIDGE_CERTIFICATE as transport


def gradient_range(delta,x,y,weights,coefficients):
    action=PI*delta/2
    dx=Interval.point(0)
    dy=Interval.point(0)
    for m,n in bridge.PAIR_KEYS:
        eta=(m+x*n)/y
        q=-action*weights[m,n]*coefficients[m,n]
        dx+=q*(2*n*eta)
        dy+=q*(n*n-eta.square())
    return pilot.max_abs(dx),pilot.max_abs(dy)


def taylor_margin(dlo,dhi,x,y,w,xc,yc,rx,ry,trial,alo,bhi,err):
    center=(Interval.point(xc),Interval.point(yc))
    lower=math.inf
    for delta,weights,coefficients in zip((dlo,dhi),w,trial):
        center_weights=bridge.weights(delta,*center)
        midpoint=alo-bhi+sum(center_weights[k]*coefficients[k] for k in bridge.PAIR_KEYS)
        xgrad,ygrad=gradient_range(delta,x,y,weights,coefficients)
        lower=min(lower,F(midpoint.lo,SCALE)-rx*xgrad-ry*ygrad)
    return lower-(alo+bhi)*err


def shape_tree(dlo,dhi,alo,bhi,err,radius,section):
    ratio=bhi/alo
    length=exp_interval(Interval.point(radius))
    cosh=(length+ONE/length)/2
    assert bridge.cusp_ratio(dhi,section.height)>ratio
    boxes=[(F(0),F(1,2),bridge.LEAST_HEIGHT,section.height,0,None)]
    counts=dict(local=0,reduced_excluded=0,cusp_excluded=0,rayleigh=0,split=0)
    minimum=math.inf
    trials=0
    while boxes:
        x0,x1,y0,y1,depth,previous=boxes.pop()
        if x1*x1+y1*y1<1:
            counts["reduced_excluded"]+=1
            continue
        x,y=Interval.hull(x0,x1),Interval.hull(y0,y1)
        if bridge.local_contains(x,y,cosh):
            counts["local"]+=1
            continue
        if bridge.cusp_ratio(dhi,y0)>ratio:
            counts["cusp_excluded"]+=1
            continue
        w=[bridge.weights(d,x,y) for d in (dlo,dhi)]
        value=bridge.joint_margin(w,previous,alo,bhi,err) if previous else -math.inf
        xc,yc=(x0+x1)/2,(y0+y1)/2
        rx,ry=(x1-x0)/2,(y1-y0)/2
        if value<=0 and previous and depth>=8:
            value=max(value,taylor_margin(dlo,dhi,x,y,w,xc,yc,rx,ry,previous,alo,bhi,err))
        if value<=0:
            trial=bridge.joint_coefficients(dlo,dhi,xc,yc,alo,bhi,section)
            trials+=1
            stronger=bridge.joint_margin(w,trial,alo,bhi,err)
            if stronger<=0 and depth>=8:
                stronger=max(stronger,taylor_margin(dlo,dhi,x,y,w,xc,yc,rx,ry,trial,alo,bhi,err))
            if stronger>value:
                value,previous=stronger,trial
        if value>0:
            counts["rayleigh"]+=1
            minimum=min(minimum,value)
            continue
        if depth>=26 or counts["split"]>=15000:
            raise ArithmeticError(f"Unresolved shape cell {(dlo,dhi,x0,x1,y0,y1)} at depth {depth}, splits {counts['split']}: margin {float(value)}")
        counts["split"]+=1
        if x1-x0>y1-y0:
            boxes.extend(((x0,xc,y0,y1,depth+1,previous),(xc,x1,y0,y1,depth+1,previous)))
        else:
            boxes.extend(((x0,x1,y0,yc,depth+1,previous),(x0,x1,yc,y1,depth+1,previous)))
    assert counts["rayleigh"]>0 and sum(counts.values())==2*counts["split"]+1
    return counts,minimum,trials


if __name__=="__main__":
    bridge.shape_tree=shape_tree
    transport.main()
