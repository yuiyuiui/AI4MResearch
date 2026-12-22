"""Elimination in affine two-dimensional fibers of pentagons near regular.
Use a disk centered at the zero of the anisotropic part of the Ritz dipoles.
"""
from affine5_boxes import make, TARGET, Model
from affine5_points import *


def transformed(point, s, t):
    def unit(k):
        v = 2*PI*k/5
        return v.cos(), v.sin()
    def cmul(u, v):
        return u[0]*v[0]-u[1]*v[1], u[1]*v[0]+u[0]*v[1]
    def prod(u, v):
        return ((1-s)*u[0]*v[0]+(1+s)*u[1]*v[1]-t*(u[0]*v[1]+u[1]*v[0]))
    vertices = []
    for j in range(5):
        v = [unit(j)]
        v += [cmul(point[2*i:2*i+2], unit(l*j)) for i,l in enumerate((2,-2,-1))]
        vertices.append([sum(x) for x in zip(*v)])
    geom = []
    for i, e, sign in CELLS:
        u = [-x for x in vertices[i]]
        v = [(x+y)/2 for x,y in zip(vertices[e], vertices[(e+1)%5])]
        d = sign*(u[0]*v[1]-u[1]*v[0])
        assert d > 0
        geom.append((d, prod(v,v)/d, -prod(u,v)/d, prod(u,u)/d))
    return geom


def dot(x, y):
    return sum(a*b for a,b in zip(x,y))


def norm(x):
    def top(a):
        return (abs(a.c)+a.span).upper() if isinstance(a, Model) else abs(a).upper()
    return sum(top(a)**2 for a in x).sqrt().upper()


def gram(A, v, w):
    return dot([dot(r,w) for r in A], v)


def orthonormal(M):
    Q = []
    for i in range(3):
        w = [R(int(i==j)) for j in range(3)]
        for v in Q:
            a = gram(M,v,w)
            w = [x-a*y for x,y in zip(w,v)]
        n = gram(M,w,w)
        assert n > 0
        Q.append([u/n.sqrt() for u in w])
    return Q


def summary(A, Q, T):
    def a(i,j):
        return gram(A,Q[i],Q[j])
    return (a(0,0),T*Q[0][0]*Q[0][0], a(0,1),a(0,2),(a(1,1)+a(2,2))/2,
            (a(1,1)-a(2,2))/2, a(1,2))


def certificate(point, tr, h, inner=R(0)):
    data = geometry(point)
    K, M, T = tr.values(data)
    area = sum(u[0] for u in data)/2
    Q = orthonormal(M)
    v = summary(K,Q,T)
    grad = []
    for s,t in ((1,0),(0,1)):
        A, _, U = tr.values(transformed(point, s, t))
        grad.append([y-x for x,y in zip(v,summary(A,Q,U))])
    g = list(zip(*grad))
    (a,b),(c,d) = g[-2:]
    det = a*d-b*c
    bot = abs(det.c)-det.span if isinstance(det, Model) else abs(det)
    assert bot > 0
    gap = 2*bot/(norm([a+d,b-c])+norm([a-d,b+c]))
    x,y = v[-2:]
    z = ((b*y-d*x)/det,(c*x-a*y)/det)
    e,w,p,q,l = [a+dot(f,z) for a,f in zip(v,g)][:5]
    ge,gw,gp,gq,gl = g[:5]
    hi, lo = e.upper()+h*norm(ge), (-e).upper()*(-1)-h*norm(ge)
    D = 1-(norm(z)+h)**2
    assert D > 0 and lo > 0
    assert TARGET*PI*R('2.4048')**2*D.sqrt() > 2*hi*area.upper()
    eta0 = (e*w-1+dot(z,z)).upper()
    eta1 = norm([e*v+w*u+2*r for u,v,r in zip(ge,gw,z)])
    eta2 = 1+norm(ge)*norm(gw)
    assert eta0 > 0
    eta_upper = (eta0+eta1*h+eta2*h*h)/D
    assert TARGET > 2*(1+2*eta_upper)
    b0 = norm([p,q])
    b1 = norm([*gp,*gq])
    k = 2*TARGET*hi/D
    r0 = (l-TARGET*e).upper()+b0**2/lo+k*eta0
    r1 = norm([v-TARGET*u for u,v in zip(ge,gl)])+2*b0*b1/lo+k*eta1-gap
    r2 = b1**2/lo+k*eta2
    return z, gap, r0+inner*r1+inner*inner*r2, r0+h*r1+h*h*r2


def outer(tr, radius):
    point = [R(0)]*6
    A,M,T = tr.values(geometry(point))
    Q = orthonormal(M)
    v = summary(A,Q,T)
    grad = []
    for s,t in ((1,0),(0,1)):
        K, _, U = tr.values(transformed(point,s,t))
        grad.append([y-x for x,y in zip(v,summary(K,Q,U))])
    g = list(zip(*grad))
    (a,b),(c,d) = g[-2:]
    gap = 2*abs(a*d-b*c)/(norm([a+d,b-c])+norm([a-d,b+c]))
    coupling = norm(v[2:4])+norm([*g[2],*g[3]])
    e = v[0]+norm(g[0])+coupling
    l = v[4]+norm(g[4])+norm(v[-2:])+coupling
    print('regular trial bounds', e.str(8), l.str(9), 'split lower', gap.str(8))
    assert e < 8 and l < R('20.108') and gap > R('9.58')
    diameter = 2*(2*PI/5).sin()
    for r in (R('.1'),R(1)):
        lower = (1-r)/R('.1258')+2*r*(PI/diameter)**2
        assert R('20.108')-R('9.58')*r < R('2.5')*lower
    delta = 2*R(2).sqrt()*radius/R('.8')
    q = R('2.5')*((1+delta)/(1-delta))**2
    assert q < TARGET
    print('outer on perturbed shapes', q.str(10))


def models(point,r):
    Model.radius = r
    return [Model(y,[R(int(i == j and i < 4)) for j in range(6)])
            for i,y in enumerate(point)]


def probe():
    fan = Fan(8,8)
    c = [R(0)]*6
    tr = make(fan,c)
    r = R('.0004')
    outer(tr,r)
    h, inner = R('.11'), R('.0009')
    z,g,a,b = certificate(models(c,r),tr,h,inner)
    print('central four-box', r.str(6), 'shift', norm(z).str(8),
          'split', g.str(8), 'ends', a.str(8), b.str(8))
    assert a < 0 and b < 0 and h > R('.1')+norm(z)
    u = norm(z)+inner
    v = u/(1+(1-u*u).sqrt())
    local = (4*r*r*(1+v)**2+v*v).sqrt()
    print('inner distance upper', local.str(8))
    assert local < R('.001')
    for x in ('.001','.01','.1','.25'):
        c = [R(x)]+[R(0)]*5
        tr = make(fan,c)
        r = c[0]/250
        z,g,a,b = certificate(models(c,r),tr,R('.1'))
        print('four-box',x,'halfwidth',r.str(5),'shift',norm(z).str(8),
              'split',g.str(8),'ends',a.str(8),b.str(8))
        assert a < 0 and b < 0 and norm(z) < R('.034')
    print('PASS')


if __name__ == '__main__':
    probe()
