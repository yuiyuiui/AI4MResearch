"""Proof candidate for a four-dimensional set of affine classes.
The numerical eigenvectors nominate trial families. All inequalities use Arb.
"""
from affine5ext_width import edge, make
from affine5ext_response import Fan, Integrator, quantize
from affine5ext_quadratic import proposals
from pathlib import Path
import sys
from affine5ext_response import (R, Jet, PI, TARGET, L0, norm, dev, avg,
                                 forms, center, lincomb, time)
import flint, numpy, scipy


def stored():
    filename=Path(__file__).with_name('affine5ext_coeffs.txt')
    lines=filename.read_text(encoding='ascii').splitlines()
    assert len(lines)==60
    integers=[[int(x) for x in line.split()] for line in lines]
    return Integrator(Fan(9,9),[integers[j:j+15] for j in range(0,60,15)],snapped=True)


def enclose(itr):
    r=R('.10')
    Jet.init(9,r)
    H,M,cost,area=forms(itr)
    z,w=center(H,M)
    K=lincomb(H,z,w)
    Q=cost[0]+cost[1]*z+cost[2]*w
    d=1-z*z-w*w
    e,m=K[0][0],M[0][0]
    F=R('2.25')*e*Q-R('1.25')*m*m*d
    G=TARGET*e*m*d
    B=[[F*a-G*b for a,b in zip(x,y)] for x,y in zip(K,M)]
    assert d>0 and m>0 and e>0 and area>0
    # Unconditional bound from the two nodal domains of the second mode.
    fk=2*m.lower()*PI*R('2.4048')**2*d.lower().sqrt()*5/9-e.upper()*area.upper()
    assert fk>0
    print('determinant',d.lower().str(8),'Krahn-Szego slack',fk.str(8))
    md=max(sum((x-int(i==j)).absolute() for j,x in enumerate(row)).upper()
           for i,row in enumerate(M))
    emax=(H[0][0][0].upper()+norm([h[0][0].absolute() for h in H[1:]]))/m.lower()
    assert md<R('.02') and F.lower()>R('.99') and F.upper()<R('1.01')
    assert emax<R('8.6')
    print('mass deviation',md.str(7),'factor',F.lower().str(7),F.upper().str(7),
          'first eigenvalue upper',emax.str(7))
    g0=norm([v.c for v in (z,w)])
    g1=norm([v.bound().tail[1] for v in (z,w)])
    assert g0<R('1e-18') and g1<R('.3')
    print('center norm',g0.str(6),'+',g1.str(7),'* base length')

    trace=avg(B).bound()
    op=(F*L0-G).absolute()
    slopes=[v.bound() for v in dev(M)]
    a0=trace.c+trace.bounds[1]*r+op*norm([v.bounds[0]+v.bounds[1]*r for v in slopes])
    a2=trace.curvature()+op*norm([v.tail[2] for v in slopes])
    p0=norm([v.c for v in B[0][1:]])
    p1=norm([v.bound().tail[1] for v in B[0][1:]])
    delta=R('1.5e-8')
    gain=R('.35')
    pivot=(-B[0][0]).lower()-gain*r**2
    assert pivot>0
    h0=a0+(p0**2+2*p0*p1*r)/pivot
    h2=a2+p1**2/pivot
    print('trace curvature',trace.curvature().str(8),'diagonal',a0.str(7),a2.str(8))
    print('coupling',p0.str(7),p1.str(7),'pivot',pivot.str(8),
          'Schur',h0.str(8),h2.str(8))
    assert h0<delta and h2<-gain
    assert delta/(R('.98')*R('.99')) < R('1.6e-8')
    assert gain/(R('1.02')*R('1.01')) > R('.33')
    print('CENTER PASS')
    shift=R('.10')
    result=edge(H,M,None,r,False,N=30,D='2.045',q=5,shift=shift)
    assert result<0
    print('ENDPOINT PASS')
    print('PASS')


if __name__=='__main__':
    if sys.argv[1:]==['--coefficients']:
        # Emit a fresh proposal to stdout for comparison with the retained data.
        import contextlib
        with contextlib.redirect_stdout(sys.stderr):
            data=proposals(Fan(9,9))
        for group in data:
            for row in group:
                print(*quantize(row))
        sys.exit(0)
    assert sys.argv[1:] in ([],['--fresh'])
    t0=time.monotonic()
    print('NumPy',numpy.__version__,'SciPy',scipy.__version__,
          'python-flint',flint.__version__,'prec',flint.ctx.prec,'threads',flint.ctx.threads)
    enclose(make(9) if sys.argv[1:] else stored())
    print('elapsed',round(time.monotonic()-t0,2))
