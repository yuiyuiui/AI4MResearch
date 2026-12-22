"""Exact interval coverage of real-density cells for the Hessian bridge."""

from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
import argparse
import json
import math
import time

import numpy as np
from scipy.linalg import eig_banded

import BRIDGE_BANDED_INTERVAL as bands
import HESSIAN_REAL_CELL_CERTIFICATE as pilot
import HESSIAN_SLICE_CERTIFICATE as slice_proof
import LOWER_REAL_MIDDLE_CERTIFICATE as lower
import REAL_MIDDLE_CERTIFICATE as base
from MID_FIBER_INTERVAL import Interval, ONE, PI, SCALE, exp_interval


HEX_X=Interval.point(F(1,2))
SQ_PI=F(PI.square().hi,SCALE)
TAIL=F(1,10**9)
EXP_GRID=1024
PAIR_KEYS=base.PAIRS
LEAST_HEIGHT=F(433,500)
SHELLS={
    j:sum(m*m+m*n+n*n==j for m in range(-6,7) for n in range(-6,7))
    for j in range(1,16)
}
assert F(3,4)*49>15


@dataclass(frozen=True)
class Section:
    reference: int
    witness: int
    grid: int
    height: F
    phase_grid: int


@lru_cache(maxsize=1)
def exponential_tables():
    integers=tuple(exp_interval(Interval.point(-j)) for j in range(65))
    fractions=tuple(exp_interval(Interval.point(F(-j,EXP_GRID))) for j in range(EXP_GRID))
    return integers,fractions


def exponential_point(t):
    assert t>=0
    integers,fractions=exponential_tables()
    whole,part=divmod(t,SCALE)
    if whole>=64:
        return Interval(0,integers[64].hi)
    grid,residue=divmod(part*EXP_GRID,SCALE)
    remainder=Interval(residue//EXP_GRID,-(-residue//EXP_GRID))
    quadratic=remainder.square()/2
    upper=ONE-remainder+quadratic
    lower=upper-remainder*quadratic/3
    return integers[whole]*fractions[grid]*Interval(lower.lo,upper.hi)


def weights(delta,x,y):
    scale=PI*delta/2
    output={}
    for key,quad in lower.metric_box(x,y).items():
        t=scale*quad
        output[key]=Interval(exponential_point(t.hi).lo,exponential_point(t.lo).hi)
    return output


def spectral_moments(start,end):
    action=PI*Interval.hull(start,end)/(2*base.HEXY)
    z=F(exp_interval(-action).hi,SCALE)
    assert F(action.hi,SCALE)<F(5,2) and z<F(1,4)
    assert 160*27**3*z**27/(1-2*z)<TAIL
    hf=hm=hd=df=dm=F(0)
    for j,count in SHELLS.items():
        w,p,p1,p2=map(pilot.max_abs,pilot.polynomial_coefficients(action*j))
        hopp=F(2*j*count,3)
        mass=F(1,3)*SQ_PI*j*j*count
        hf+=hopp*w
        hm+=hopp*p
        hd+=hopp*(p+p1)
        df+=mass*w
        dm+=mass*(p1+p2)
    tail=4096*16**5*z**16/(1-2*z)
    return (hf+tail,hf+tail,df+tail),(hm+tail,hd+tail,dm+tail)


def witness_moments(start,height):
    assert F(5,4)/LEAST_HEIGHT+LEAST_HEIGHT<F(5,2)
    assert F(5,4)/height+height<F(5,2)
    c=F((PI*start/4).lo*100//SCALE,100)
    assert c>=F(9,10)
    series=[]
    for power in (0,2,4):
        tail=F(exponential_point(Interval.point(c*49).lo).hi,SCALE)
        ratio=F(exponential_point(Interval.point(c*15).lo).hi,SCALE)*F(8,7)**power
        assert ratio<F(1,2)
        total=(1 if power==0 else 0)+2*sum(
            n**power*F(exponential_point(Interval.point(c*n*n).lo).hi,SCALE)
            for n in range(1,7)
        )
        series.append(total+4*7**power*tail)
    s0,s2,s4=series
    return s0*s2,2*s0*s4+2*s2*s2


def tail_remainder(dlo,dhi,radius):
    s=PI*Interval.hull(dlo,dhi)/(2*base.HEXY)
    t=exp_interval(Interval.point(radius))
    hi=F(s.hi,SCALE)
    rate=F(t.hi,SCALE)
    assert hi<F(5,2) and rate<F(6,5)
    assert ((hi*rate)**2+hi*rate)/2+(hi**2+2*hi)/4<10
    assert exp_interval(Interval.point(F(1,2))).hi<2*SCALE
    order=13
    tail_each=radius**(order-1)*2**(order+1)/(1-2*radius)
    total=F(0)
    for j,count in SHELLS.items():
        if not count:
            continue
        x=s*j
        w=exp_interval(-x)
        choices=[]
        for c1,c2 in ((1,F(-1,2)),(-1,F(1,2))):
            u,v=slice_proof.tape(order,x,c1),slice_proof.tape(order,x,c2)
            choices.append(sum(
                pilot.max_abs(w*(u[k]+2*v[k])/3)*radius**(k-2)
                for k in range(3,order+1)
            ))
        total+=count*(max(choices)+tail_each)
    z=F(exp_interval(-s/t).hi,SCALE)
    assert z<F(1,4)
    return total+160*16**3*z**16/(1-2*z)


def edges(delta,section):
    action=PI*delta/(2*base.HEXY)
    coeffs={k:pilot.polynomial_coefficients(action*(k[0]**2+k[0]*k[1]+k[1]**2))[:2]
            for k in PAIR_KEYS}
    return tuple(
        bands.certified_reference(delta,section.reference,section.grid,{k:v[i] for k,v in coeffs.items()})
        for i in (0,1)
    )


def outer_edges(bounds_lo,bounds_hi,moments,step,section):
    output=[]
    l,g=section.reference,section.grid
    for lo,hi,(hop,hop_density,mass) in zip(bounds_lo,bounds_hi,moments):
        error=SQ_PI*hop*(F(1,8*l*l)+F(1,2*g*g))+TAIL
        error+=(4*SQ_PI*l*l*hop_density+mass)*step**2/8
        output.extend((min(lo[0],hi[0])-error,max(lo[1],hi[1])+error))
    return output


def trial_vectors(density,x,y,section):
    shape=base.GaussianSections(float(density),float(x),float(y),radius=5)
    phases=[F(i,section.phase_grid) for i in range(section.phase_grid//2+1)]
    guesses=[]
    for phase in phases:
        mat=shape.matrix(float(phase),section.witness)[0]
        band=np.zeros((6,len(mat)),dtype=complex)
        for m in range(6):
            band[m,:len(mat)-m]=np.diag(mat,-m)
        e=eig_banded(band,lower=True,eigvals_only=True,check_finite=False)
        guesses.append((e[0],e[-1],phase,band))
    results=[]
    for picked,edge in ((min(guesses,key=lambda v:v[0]),0),(max(guesses,key=lambda v:v[1]),2*section.witness)):
        _,_,phase,band=picked
        _,v=eig_banded(band,lower=True,select='i',select_range=(edge,edge),check_finite=False)
        results.append((phase,v[:,0]))
    return results


def witness_coefficients(dlo,dhi,x,y,section):
    u,v=trial_vectors((dlo+dhi)/2,x,y,section)
    return [[lower.contraction(d,*w) for w in (u,v)] for d in (dlo,dhi)]


def errors_for_witness(step,moments,section):
    hop,fourth=moments
    return SQ_PI*(4*section.witness**2*hop+fourth)*step**2/8+TAIL


def inner_reference(dlo,dhi,err,section):
    values=[]
    trial=witness_coefficients(dlo,dhi,F(1,2),F(base.HEXY.lo+base.HEXY.hi,2*SCALE),section)
    for d,(u,v) in zip((dlo,dhi),trial):
        w=weights(d,HEX_X,base.HEXY)
        values.append((ONE+sum(w[k]*u[k] for k in PAIR_KEYS),
                       ONE+sum(w[k]*v[k] for k in PAIR_KEYS)))
    return (F(max(a.hi for a,b in values),SCALE)+err,
            F(min(b.lo for a,b in values),SCALE)-err)


def local_comparison(dlo,dhi,alo,ahi,blo,bhi,mlo,mhi,radius_cap):
    assert 0<alo<ahi<blo<bhi
    for k in range(math.floor(200*radius_cap),3,-1):
        radius=F(k,200)
        e=tail_remainder(dlo,dhi,radius)
        low,high=mlo-ahi-e,blo-mhi-e
        margin=low/(ahi if low>=0 else alo)+high/(bhi if high>=0 else blo)
        if margin>0:
            return radius,margin,e
    raise ArithmeticError(f"Modified-operator local comparison unresolved on {(dlo,dhi)}")


def cusp_ratio(delta,height):
    exponent=(PI*delta/(2*height)).hi
    z=F(exponential_point(exponent).lo,SCALE)
    product=F(1)
    for j in (1,3,5):
        power=z**j
        product*=((1+power)/(1-power))**2
    return product


def local_contains(x,y,cosh):
    u=(F(1,2)-x).square()
    for endpoint in (y.lo,y.hi):
        h=Interval(endpoint,endpoint)
        if ((h+(F(3,4)+u)/h)/(2*base.HEXY)).hi>cosh.lo:
            return False
    return True


def joint_coefficients(dlo,dhi,x,y,alo,bhi,section):
    raw=witness_coefficients(dlo,dhi,x,y,section)
    return tuple({k:alo*v[k]-bhi*u[k] for k in PAIR_KEYS} for u,v in raw)


def joint_margin(wh,trial,alo,bhi,err):
    signs=[(alo-bhi)+sum(w[k]*c[k] for k in PAIR_KEYS) for w,c in zip(wh,trial)]
    return F(min(s.lo for s in signs),SCALE)-(alo+bhi)*err


def shape_tree(dlo,dhi,alo,bhi,err,radius,section):
    ratio=bhi/alo
    t=exp_interval(Interval.point(radius))
    cosh=(t+ONE/t)/2
    assert cusp_ratio(dhi,section.height)>ratio
    stack=[(F(0),F(1,2),LEAST_HEIGHT,section.height,0,None)]
    counts=dict(local=0,reduced_excluded=0,cusp_excluded=0,rayleigh=0,split=0)
    lowest=math.inf
    trials=0
    while stack:
        x0,x1,y0,y1,depth,previous=stack.pop()
        if x1*x1+y1*y1<1:
            counts["reduced_excluded"]+=1
            continue
        x,y=Interval.hull(x0,x1),Interval.hull(y0,y1)
        if local_contains(x,y,cosh):
            counts["local"]+=1
            continue
        if cusp_ratio(dhi,y0)>ratio:
            counts["cusp_excluded"]+=1
            continue
        w=[weights(d,x,y) for d in (dlo,dhi)]
        margin=joint_margin(w,previous,alo,bhi,err) if previous else -math.inf
        if margin<=0:
            mid_x,mid_y=(x0+x1)/2,(y0+y1)/2
            trial=joint_coefficients(dlo,dhi,mid_x,mid_y,alo,bhi,section)
            trials+=1
            new_margin=joint_margin(w,trial,alo,bhi,err)
            if new_margin>margin:
                margin,previous=new_margin,trial
        if margin>0:
            counts["rayleigh"]+=1
            lowest=min(lowest,margin)
            continue
        if depth>=24 or counts["split"]>=5000:
            raise ArithmeticError(f"Unresolved shape cell {(dlo,dhi,x0,x1,y0,y1)}: margin {float(margin)}")
        counts["split"]+=1
        if x1-x0>y1-y0:
            mid=(x0+x1)/2
            stack.extend(((x0,mid,y0,y1,depth+1,previous),(mid,x1,y0,y1,depth+1,previous)))
        else:
            mid=(y0+y1)/2
            stack.extend(((x0,x1,y0,mid,depth+1,previous),(x0,x1,mid,y1,depth+1,previous)))
    assert counts["rayleigh"]>0 and sum(counts.values())==2*counts["split"]+1
    return counts,lowest,trials


def arguments():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("start","step"):
        p.add_argument(name,type=F)
    p.add_argument("first",type=int)
    p.add_argument("last",type=int)
    p.add_argument("--reference",type=int,default=64)
    p.add_argument("--witness",type=int,default=32)
    p.add_argument("--grid",type=int,default=120)
    p.add_argument("--height",type=F,default=F(13,10))
    p.add_argument("--witness-phases",type=int,default=8)
    p.add_argument("--radius-cap",type=F,default=F(3,25))
    return p.parse_args()


def decimal_floor(x,scale=10**12):
    return str(F(math.floor(x*scale),scale))


def main():
    o=arguments()
    assert o.start>1 and o.step>0 and 0<=o.first<o.last
    assert 5<=o.reference<=512 and 5<=o.witness<=220 and 2<=o.grid<=360
    assert 1<o.height<F(5,2) and 2<=o.witness_phases<=64
    assert F(1,50)<=o.radius_cap<=F(7,50)
    section=Section(o.reference,o.witness,o.grid,o.height,o.witness_phases)
    lower.phase_kernel=bands.phase_kernel
    base.INNER_L=section.witness
    start,end=o.start+o.step*o.first,o.start+o.step*o.last
    moments=spectral_moments(start,end)
    err=errors_for_witness(o.step,witness_moments(start,section.height),section)
    elapsed=time.monotonic()
    edge=edges(start,section)
    for i in range(o.first,o.last):
        dlo,dhi=o.start+o.step*i,o.start+o.step*(i+1)
        following=edges(dhi,section)
        alo,bhi,mlo,mhi=outer_edges(edge,following,moments,o.step,section)
        ahi,blo=inner_reference(dlo,dhi,err,section)
        radius,gain,remainder=local_comparison(dlo,dhi,alo,ahi,blo,bhi,mlo,mhi,o.radius_cap)
        tree,margin,trials=shape_tree(dlo,dhi,alo,bhi,err,radius,section)
        rational_local=decimal_floor(gain)
        rational_tree=decimal_floor(margin)
        assert F(rational_local)>0 and F(rational_tree)>0
        print(json.dumps(dict(status="VERIFIED_CELL",i=i,density_lo=str(dlo),density_hi=str(dhi),
           a_reference_floor=str(alo),b_reference_ceiling=str(bhi),local_radius=str(radius),
           local_margin_floor=rational_local,shape_margin_floor=rational_tree,
           remainder_ceiling=str(F(math.ceil(remainder*10**12),10**12)),
           shape_tree=tree,new_rayleigh_trials=trials,elapsed_seconds=time.monotonic()-elapsed)),
           flush=True)
        edge=following


if __name__=="__main__":
    main()
