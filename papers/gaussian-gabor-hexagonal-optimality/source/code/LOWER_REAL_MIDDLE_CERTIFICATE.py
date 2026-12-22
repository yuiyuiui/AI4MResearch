"""All-phase real-cell certificate with density-dependent local radii."""

from fractions import Fraction as F
from functools import lru_cache
import json
import math
import sys
import time

import numpy as np

import REAL_MIDDLE_CERTIFICATE as base
from MID_FIBER_INTERVAL import Interval, ONE, PI, SCALE, cis, exp_interval
from SHELL_ENDPOINT_CERTIFICATE import exp_bounds


PHASE_SCALE = 2**20
WITNESS_SCALE = 10**6
LOCAL_REGIMES = (
    (F(3), F(2,5)),
    (F(29,10), F(7,20)),
    (F(68,25), F(1,4)),
)


def check_constants():
    # Uniform for delta in [3/2,7/4], including the optional choice Y=23/20.
    assert F(5,4)/F(433,500)+F(433,500)<F(5,2)
    assert F(5,4)/base.YMAX+base.YMAX<F(5,2)
    assert F(314159,100000)*F(3,8)>F(7,6)
    s0,s2,s4 = (
        (1 if p==0 else 0)
        + 2*sum(n**p*exp_bounds(-F(7,6)*n*n)[1] for n in range(1,5))
        + 4*5**p*exp_bounds(-F(7,6)*25)[1] for p in (0,2,4)
    )
    assert s0*s2<F(6,5)
    assert 2*s0*s4+2*s2**2<5
    w=exp_bounds(-LOCAL_REGIMES[-1][0])[1]
    assert w<F(1,15)
    assert 6*(w**2+w**3)+12*w**6+144*w**8/(1-w)**2<F(1,20)
    jsum=6*w+18*w**3+24*w**4+84*w**7+16*81*w**9/(1-2*w)
    assert F(2,3)*jsum<F(3,10)
    j2sum=6*w+54*w**3+96*w**4+588*w**7+16*729*w**9/(1-2*w)
    assert F(22,7)**2*j2sum/3<10

    for a,d in LOCAL_REGIMES:
        tlo,thi=exp_bounds(d)
        qm=1/thi
        qp=(3*tlo+qm)/4
        qs=(thi+3/tlo)/4
        assert thi<F(3,2)
        assert 3*a*qm>=6
        assert 1+F(1,4)*a*a-3*a*F(433,500)<0
        # (X-1)/(X-2) decreases in X, with X >= 6-a for the minus sign.
        x=3*a*qm-a
        assert x>2 and 6>(x-1)/(x-2)
        x=2*a
        assert 3*a/4>(x-1)/(x-2)
        gain=(exp_bounds(a*(1-thi))[0]+2*exp_bounds(a*(1-qs))[0]-3)/3
        assert gain>0
        tail=sum(
            F(count,3)*(
                exp_bounds(a*(1-j*qm))[1]+2*exp_bounds(a*(1-j*qp))[1]
                -3*exp_bounds(-a*(j-1))[0])
            for j,count in ((3,6),(4,6),(7,12))
        )
        r=exp_bounds(-a*qm)[1]
        tail+=exp_bounds(a)[1]*144*r**9/(1-r)**2
        assert tail<F(23,10)*gain


@lru_cache(maxsize=10000)
def metric_box(x,y):
    xlo,xhi,ylo,yhi=(F(v,SCALE) for v in (x.lo,x.hi,y.lo,y.hi))
    coeff={}
    for m,n in base.PAIRS:
        v0,v1=sorted((m+n*xlo,m+n*xhi))
        lower=F(0) if v0<=0<=v1 else min(abs(v0),abs(v1))
        upper=max(abs(v0),abs(v1))
        ys=min(yhi,max(ylo,lower/abs(n))) if n else yhi
        lo=lower**2/ys+ys*n*n
        hi=max(upper**2/y+y*n*n for y in (ylo,yhi))
        coeff[m,n]=Interval.hull(lo,hi)
    return coeff


def weights(delta,x,y):
    coeff=metric_box(x,y)
    answer={}
    for k,v in coeff.items():
        z=(-PI*delta/2)*v
        lower=exp_interval(Interval(z.lo,z.lo))
        upper=exp_interval(Interval(z.hi,z.hi))
        answer[k]=Interval(lower.lo,upper.hi)
    return answer


@lru_cache(maxsize=6400)
def integer_cis(phase):
    values=[]
    for r in cis(phase):
        k=(r.lo+r.hi)*PHASE_SCALE//(2*SCALE)
        assert abs(k)<=PHASE_SCALE+1
        assert max(k*SCALE-r.lo*PHASE_SCALE,r.hi*PHASE_SCALE-k*SCALE)<=2*SCALE
        values.append(k)
    return values


@lru_cache(maxsize=192)
def phase_kernel(delta,phase,length):
    answer=[]
    for m in range(base.N+1):
        ns=range(-base.N,base.N+1) if m else range(1,base.N+1)
        row=[]
        for n in ns:
            angles=((n*(phase+delta*(j-F(m,2))))%1 for j in range(m-length,length+1))
            row.append([integer_cis(a) for a in angles])
        answer.append(np.array(row,dtype=np.int64))
    return answer


def contraction(delta,phase,vector):
    assert np.isfinite(vector).all() and np.abs(vector).max()<1.1
    a=np.rint(WITNESS_SCALE*vector.real).astype(np.int64)
    b=np.rint(WITNESS_SCALE*vector.imag).astype(np.int64)
    den=sum(int(u)**2+int(v)**2 for u,v in zip(a,b))
    assert 0<den<=2*WITNESS_SCALE**2
    assert 2*(PHASE_SCALE+1)*den<2**63
    out={}
    error=F(8,PHASE_SCALE)
    for m,entries in enumerate(phase_kernel(delta,phase,base.INNER_L)):
        i=slice(m,len(a))
        j=slice(0,len(a)-m)
        real=a[i]*a[j]+b[i]*b[j]
        imag=a[i]*b[j]-b[i]*a[j]
        vals=entries[:,:,0]@real-entries[:,:,1]@imag
        ns=range(-base.N,base.N+1) if m else range(1,base.N+1)
        for n,k in zip(ns,vals):
            center=F(2*int(k),PHASE_SCALE*den)
            out[m,n]=Interval.hull(center-error,center+error)
    return out


def trial_bounds(dlo,dhi,x,y,old_trial_bounds):
    a,b=old_trial_bounds(dlo,dhi,x,y)
    extra=F(12*base.INNER_L**2+20,8)*(dhi-dlo)**2
    return a+extra,b-extra


def reference_at(delta):
    coeff=weights(delta,Interval.point(F(1,2)),base.HEXY)
    lower,upper=math.inf,-math.inf
    matrices=[]
    for j in range(base.GRID//2+1):
        matrix=base.lower_matrix(delta,F(j,base.GRID),base.REFERENCE_L,coeff)
        matrices.append(matrix)
        edges=np.linalg.eigvalsh(base.convert(matrix))
        lower=min(lower,F(math.floor(float(edges[0])*10**8)-10000,10**8))
        upper=max(upper,F(math.ceil(float(edges[-1])*10**8)+10000,10**8))
    assert all(base.positive(matrix,lower,1) and base.positive(matrix,upper,-1) for matrix in matrices)
    return lower,upper


def configure(start,end,step,reference_l,inner_l,grid,ycut,local_floor):
    assert F(3,2)<=start<end<=F(7,4)
    base.START,base.STEP,base.REFERENCE_L,base.INNER_L,base.GRID,base.YMAX=(
        start,step,reference_l,inner_l,grid,ycut
    )
    assert F(1)<ycut<=F(13,10)
    assert exp_interval(-PI*start/(2*ycut)).hi<SCALE//2
    a0,d0=next((a,d) for a,d in LOCAL_REGIMES if a==local_floor)
    assert (PI*start/base.HEXY/2).lo>=Interval.point(a0).hi
    w=exp_interval(Interval.point(d0))
    cosh=(w+ONE/w)/2

    def local_box(x,y):
        u=(F(1,2)-x).square()
        for endpoint in (y.lo,y.hi):
            value=Interval(endpoint,endpoint)
            if ((value+(F(3,4)+u)/value)/(2*base.HEXY)).hi>cosh.lo:
                return False
        return True

    previous=base.trial_bounds
    base.local_box=local_box
    base.weights=weights
    base.contraction=contraction
    base.trial_bounds=lambda dlo,dhi,x,y: trial_bounds(dlo,dhi,x,y,previous)


def main():
    start,end,step,ylimit=map(F,sys.argv[1:5])
    lr,li,g,low,high=map(int,sys.argv[5:10])
    local_floor=F(sys.argv[10])
    assert 0<=low<high and end==start+step*high
    configure(start,end,step,lr,li,g,ylimit,local_floor)
    check_constants()
    elapsed=time.monotonic()
    bounds=reference_at(start+step*low)
    for i in range(low,high):
        dlo,dhi=start+step*i,start+step*(i+1)
        next_bounds=reference_at(dhi)
        error=F(3,8*lr**2)+F(3,2*g**2)+base.TAIL+F(12*lr**2+10,8)*step**2
        a_ref=min(bounds[0],next_bounds[0])-error
        b_ref=max(bounds[1],next_bounds[1])+error
        assert 0<a_ref<b_ref<3*a_ref
        count,margin=base.cover(dlo,dhi,a_ref,b_ref)
        print(json.dumps(dict(
            status="VERIFIED_CELL",i=i,density_lo=str(dlo),density_hi=str(dhi),
            a_reference_floor=str(a_ref),b_reference_ceiling=str(b_ref),
            shape_tree=count,minimum_margin=margin,elapsed_seconds=time.monotonic()-elapsed,
        )),flush=True)
        bounds=next_bounds


if __name__=="__main__":
    main()
