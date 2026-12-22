"""Near-critical cells using a symbolic lower gain and coherent shape witnesses."""

from fractions import Fraction as F
import argparse
import json
import math
import time

import BRIDGE_BANDED_INTERVAL as bands
import CRITICAL_COHERENT_OUTER as coherent
import CRITICAL_TRANSPORT_LOCAL as local
import HESSIAN_BRIDGE_CERTIFICATE as bridge
import TRANSPORT_BRIDGE_CERTIFICATE as transport
from MID_FIBER_INTERVAL import PI, exp_interval


def reference_edges(delta,section):
    a=PI*delta/(2*bridge.base.HEXY)
    coeffs={k:exp_interval(-a*(k[0]**2+k[0]*k[1]+k[1]**2)) for k in bridge.PAIR_KEYS}
    return bands.certified_reference(delta,section.reference,section.grid,coeffs)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("epsilon_start",type=F)
    p.add_argument("step",type=F)
    p.add_argument("first",type=int)
    p.add_argument("last",type=int)
    p.add_argument("--radius",type=F,default=F(4,25))
    p.add_argument("--lower-envelope",type=F,default=F(3,10))
    p.add_argument("--reference",type=int,default=76)
    p.add_argument("--grid",type=int,default=108)
    p.add_argument("--height",type=F,default=F(3,2))
    p.add_argument("--outside-only",action="store_true")
    o=p.parse_args()
    assert 0<o.epsilon_start and o.step>0 and 0<=o.first<o.last
    start=o.epsilon_start+o.step*o.first
    end=o.epsilon_start+o.step*o.last
    assert end<=F(1,30)
    assert 0<o.radius<=F(1,5) and 5<=o.reference<=240 and 4<=o.grid<=320
    assert F(1)<o.height<=F(8,5)
    section=bridge.Section(o.reference, max(32,o.reference//2),o.grid,o.height,8)
    began=time.monotonic()
    if not o.outside_only:
        gain,trees=local.lower_comparison(end,o.radius,o.lower_envelope)
        upper_remainder=local.longer_transport_remainder(1+start,1+end,o.radius)
        print(json.dumps(dict(status="LOWER_COMPARISON_VERIFIED",relative_floor=bridge.decimal_floor(gain),
             uniform_upper_remainder=str(F(math.ceil(upper_remainder*10**12),10**12)),
             phase_trees=trees)),flush=True)
    a0,b0,_,second_moment=local.reference()
    constants=bridge.spectral_moments(1+start,1+end)[0]
    last_edges=reference_edges(1+start,section)
    for i in range(o.first,o.last):
        lo=o.epsilon_start+o.step*i
        hi=lo+o.step
        next_edges=reference_edges(1+hi,section)
        alo,bhi=bridge.outer_edges([last_edges],[next_edges],[constants],o.step,section)
        a_scaled=max(alo/hi,coherent.critical_reference(hi)[0])
        result=dict(status="VERIFIED_OUTSIDE_LOCAL_RADIUS",i=i,density_lo=str(1+lo),density_hi=str(1+hi),
            local_radius=str(o.radius),a_over_epsilon_floor=bridge.decimal_floor(a_scaled),
            b_reference_ceiling=str(F(math.ceil(bhi*10**12),10**12)))
        if not o.outside_only:
            upper=max(transport.top_enclosures(1+lo,1+hi,o.radius)[1:])
            e=upper_remainder
            bmin=a0*(1-hi)-2*hi*hi*second_moment
            u=transport.PENALTY*bmin-upper-e
            margin=gain+u/(bhi if u>=0 else bmin)
            assert margin>0,(lo,hi,float(margin),float(upper),float(e))
            result.update(status="VERIFIED_CELL",local_margin_floor=bridge.decimal_floor(margin),
                upper_remainder_ceiling=str(F(math.ceil(e*10**12),10**12)))
        tree,exact_margin=coherent.cover(lo,hi,o.radius,o.height,a_scaled,bhi)
        result.update(shape_tree=tree,shape_margin_floor=bridge.decimal_floor(exact_margin),
                      elapsed_seconds=time.monotonic()-began)
        print(json.dumps(result),flush=True)
        last_edges=next_edges


if __name__=="__main__":
    main()
