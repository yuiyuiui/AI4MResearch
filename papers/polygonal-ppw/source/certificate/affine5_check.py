"""Auxiliary bounds, single benchmark, and a few six-parameter test boxes."""
import affine5_boxes as box
from affine5_points import *
from affine5_fan import scipy
from flint import fmpq
import flint
import platform
import time


def auxiliary():
    # Normalized J_3(6), alternating with decreasing terms after j=1.
    term = fmpq(1)
    partial = term
    for j in range(1, 12):
        term *= fmpq(-9, j*(j+3))
        partial += term
    assert partial > 0
    print('normalized J_3(6) lower summing j=0,...,11', partial)

    phi = (1+R(5).sqrt())/2
    assert (1+1/phi**2).sqrt() < R('1.18')
    assert (2+1/phi**2).sqrt() < R('1.55')
    assert 5*(2*PI/5).sin()*(1+1/phi**2) < R('6.58')
    thin = R('3.29')*R('.06')/R('1.94')
    ear = R('2.5')/(1-R('.000026').sqrt())**2
    assert R(16)/9+64*thin**2 < TARGET
    assert ear < TARGET
    print('thin upper', (R(16)/9+64*thin**2).str(10), 'ear upper', ear.str(10))

    r = R('.024')
    m = R('2.36')*r+R('2.4')*r*r
    k = (R('3.1')*r+R('8.5')*r*r)/(1-m)
    assert R('7.15')*k+R('6.15')*m < R('.959')
    assert R('.0497')-R(1)/30 > R('.0081')*2
    assert R('.1256')-R('.0498') > R('.0207')*2
    assert R('.1258')/R('.0207') < R('6.15')
    assert R('.0498')/R('.0081') < R('6.15')
    assert (R('.0081')+R('.4')*R('.0207'))/(R('.1256')-R('.0207')) < R('.16')
    print('pencil perturbation', (R('7.15')*k+R('6.15')*m).str(10))
    lower = (1-R('.010')/R('.8'))**2
    upper = (1+R('.010')/R('.8'))**2
    for a, b, c, d in (('.120','.1256','.1258','.131'),('.048','.0497','.0498','.052')):
        assert R(a) < R(b)*lower < R(c)*upper < R(d)
    assert upper/30 < R('.035')
    assert (R('.131')-R('.048'))/(R('.12')-R('.052'))**2 < 102
    assert (R('.052')-R('.035'))/(R('.048')-R('.035'))**2 < 102


def check():
    print('Python', platform.python_version(), 'NumPy', np.__version__,
          'SciPy', scipy.__version__, 'flint', flint.__version__, 'bits', ctx.prec)
    auxiliary()
    for p in (8,11,13):
        fan = Fan(p,p)
        fan.check()
        low, eta0, eta1 = regular(fan)
        print('p', p, 'dims', fan.primal.dim, fan.dual.dim, 'lower', low.str(18),
              'ground eta', eta0.str(7), 'odd eta', eta1.str(7))
    assert low > R('2.52683872972')
    assert eta0 < R('1.24e-16') and eta1 < R('1.92e-14')
    point = [R(0)]*6
    high = R('2.52683872974')
    box.TARGET = high
    u = box.proof(point, R(0), box.make(fan, point))
    assert u < 0
    print('regular trial upper', high.str(15), 'Schur', u.str(7))
    box.TARGET = TARGET
    assert TARGET < low
    f = Fan(8,8)
    for value in ('.001','.01','.1','.25'):
        x = R(value)
        point = [x]+[R(0)]*5
        t0 = time.monotonic()
        trial = box.make(f, point)
        y = box.proof(point, x/200, trial)
        assert y < 0
        elapsed = time.monotonic()-t0
        print('axis', value, 'halfwidth', (x/200).str(6),
              'Schur', y.str(8), 's', round(elapsed,4))
        try:
            z = box.proof(point, x/100, trial)
            print(' twice the halfwidth', z.str(8))
        except (AssertionError, ArithmeticError):
            print(' twice the halfwidth undecided')
    print('PASS')


if __name__ == '__main__':
    check()
