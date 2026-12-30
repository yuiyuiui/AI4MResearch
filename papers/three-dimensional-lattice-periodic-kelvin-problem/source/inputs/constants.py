"""Exact scalar bounds for the two-frame comparison."""
from fractions import Fraction as Q
def constants():
    a,b,p=Q('.969'),Q('1.031'),Q('.171373')
    for t,L in [(Q('.054'),Q('4.58')),(Q('.13'),Q('4.75'))]:
        assert L**2>=2*L*(2+t)+(1+t)**2+1
    assert 1/b-Q('4.58')*p>Q('.184')
    assert 1/Q('1.01')-Q('4.75')*p>Q('.175')
    assert Q('.0027')/a**2<Q('.054')**2
    assert Q('.13')**2/125<Q(11,80000)
    assert 8*(1+Q('.13')**2)<125
    assert b*b*(1+2/(1-Q('.054')))<Q('3.34')
    assert 2*b*(b+1)<Q('4.2') and 3/a-3<Q('.123')
    assert Q('.184')/8>Q('3.34')/150 and Q('.175')/125>Q(1,750)
    assert Q('.184')*Q(11,80000)>Q('.0027')/150
    assert Q('0.005')*(1-Q('.1')/3)>Q('.0035')
    t=Q('.8725')
    lo=t*t*(1-(1-t)/10)
    hi=t*t/(1-(1-t)/10)
    penalty=(1-t)**2/(1-t/10)
    assert hi*Q('.0035')<Q('.0027')
    assert lo/150-Q('1.671373')*penalty/6>Q(1,22000)
    assert 1+Q('.0035')/3< (Q(30,22))**2
    print('Pair constants, trace conversion and scalar transfer pass',flush=True)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    constants()
