"""Bounds from the independent certificate scripts. Decimal strings are directed outward."""
from flint import arb as R
def values(n):
    k=min(n,12)
    fields='A J L d2 d5 C eps D ep v beta fr gr H rf rg U V du dv W0 W1 fu gv ang flx car x1 x2 x3 y0 y1 y2 y3'.split()
    assert k==7
    data='6.676 .464 .232 .023 .136 .642 .623 1.508 .051 1.895 .874 .669 1.745 1.825 6.117 16.325 .816 .888 .824 .897 .693 .751 .0028 .0037 0 .079 15.52 .624 13.61 578 .302 .185 3.89 164'.split()
    assert len(fields)==len(data)
    return dict(zip(fields,map(R,data)))

