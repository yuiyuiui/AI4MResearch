"""Conditional eight-side phase row. See the corresponding derivation in the paper. Arb, one thread."""
from functools import lru_cache

import ab_weights as ab
from frob_phase import R, ctx, T, L, PI, ROOT2, moment, harmonic, cell

if not __debug__:
    raise RuntimeError("assertions required")
assert T == 128 and L == 96
assert ctx.prec >= 164
ctx.threads = 1
S, G, V, MESH = 1024, 2048, 512, 512
N = 8
B_STAR = R("3.3")
A_STAR = R("6.98819")
FLOOR = R(250)/MESH


def cut(g):
    return (PI*g/N).sin()**2


def reserve(g):
    return R(".94")-R("1.11")*g if g <= R(".75") else R(0)


def neighboring_pairs(integral):
    """Lower bound for the complementary unordered pair costs."""
    lower = []
    for j in range(4*MESH):
        if j < 250 or j % MESH in (0, MESH-1):
            lower.append(R(0))
            continue
        t, u = R(j)/MESH, R(j+1)/MESH
        sine = min((PI*t).sin().abs_lower(), (PI*u).sin().abs_lower())
        value = integral(cut(u))
        assert value > 0
        lower.append((2*(sine/N)**2*value/cut(u)).lower())
    far = 2*integral(R(1))/N**2
    assert far > 0
    slack = R(100)
    for j in range(250, 384):
        s, u = R(j)/MESH, R(j+1)/MESH
        alpha = R(".34")-R(".40")*u
        cosine = max((PI*s).cos().abs_upper(), (PI*u).cos().abs_upper())
        cost = (reserve(s)+alpha*(1-s)+5*alpha**2/14-4*far*(1-cosine))/2
        assert 0 < cost < 2*alpha
        for i in range(250, 3*MESH):
            total = lower[i]+min(lower[i+j], lower[i+j+1])
            slack = min(slack, (total+alpha*(R(i)/MESH-1)-cost).lower())
    print("triangle slack", slack.str(10), "far", far.str(9))
    assert slack > 0


@lru_cache(None)
def kernels():
    n = N
    h = R(1)/n
    A = sum(2*n**6*l*(moment(n*l-1)-moment(n*l+1)) for l in range(1, 9))
    assert A > A_STAR
    cells = []
    P, K, derivative = R(0), R(0), R(0)
    d0, cap = cut(R(".5")), (R("2.5")/n).sinh()**2
    for i in range(12*S):
        t, u = R(i)/S, R(i+1)/S
        x = (h*t).sinh()**2
        y = (-2*h*t).exp()
        lower = ((1-y)*ab.vals(0, y)[0]/ab.u*n)**2/2*(-2*h*u).exp()
        if i:
            assert lower > 0
            f = K*n*(2*h*t).sinh()/(4*u.sinh()**2*S)
            cells.append((f, x))
            derivative += f*x*(x-cap)/(x+d0)**2
        else:
            lower = R(0)
        K += 16*(P+lower/(2*S))/S
        P += lower/S
    assert derivative > 0
    tangents = []
    for i in list(range(17, 41))+list(range(42, 161, 4))+[160]:
        d = cut(R(i)/40)
        a, b = R(0), R(0)
        for f, x in cells:
            z = f*x/(x+d)
            a += z
            b += z/(x+d)
        tangents.append((a, b, d))

    def integral(d):
        return max((a-b*(d-p)).lower() for a, b, p in tangents)

    gaps = []
    q = R(100)
    for i in range(G-1, 250*G//MESH-1, -1):
        g = R(i)/G
        d = cut(g)
        value = integral(d)
        assert value > 0
        F = 2*((PI*g).sin()/n)**2*value/d
        sinc = (PI*(1-g)).sin()*g/(n*(1-g)*(PI*g/n).sin())
        q = min(q, (2*sinc**2*integral(cut(R(i+1)/G))).lower())
        gaps.append((F, d, value, q, g))
    assert gaps[-1][4] == FLOOR and gaps[-1][3] > R("3.5")
    print("diagonal", A.str(11), "derivative", derivative.str(9), "C", q.str(9))
    neighboring_pairs(integral)
    return A, gaps


def moment_caps(w, root_Q):
    n = N
    h = root_Q/R(n-1).sqrt()
    z = [R(1), R(0)]
    for j in range(2, 5):
        t = PI*j/n
        z.append(min(R(1), (2*t/t.sin()*h/(1+h)*(n-1)/n).upper()))
    alpha = w*B_STAR/n
    z[1] = (alpha*(1+z[2])/(2*(1+alpha))).sqrt()
    return tuple(z)


@lru_cache(None)
def costs():
    n = N
    A, gaps = kernels()
    assert B_STAR/A < R(n*(n-2))/(2*(n-1)**2)
    out = []
    minimum = R(1)
    for k in range(V):
        o = R(k+1)/V
        w = 1-R(k)/V
        price = 1/(1-(B_STAR*w*(n-2)/(2*n*A)).sqrt())**2
        H, Y = o*price, B_STAR*o*price
        assert gaps[-1][0] > Y
        _, d, val, cr, gap = next(z for z in gaps if z[0]+reserve(z[4]) > Y)
        _, d1, val1, _, gap1 = next(z for z in gaps if z[0] > Y/2 and z[4] <= R(".75"))
        minimum = min(minimum, gap)
        Q = Y/cr
        f = R(0)
        if gap < gap1:
            f = min(R(1), (reserve(gap1)/Y).lower())
            cap = (R("2.5")/n).sinh()**2
            assert val1*(d1+cap) > val*(d+cap)
        U = moment_caps(w/A, Q.sqrt())
        out.append((w/A, (1-f)*H/(2*n*n*val), d, Q.sqrt(), Q, f*H/(2*n*n*val1), d1, U))
    assert minimum > R(".5") and cut(minimum) > R(1)/(n*n-1)
    print("spacing", minimum.str(11), "Q", max(u[4].upper() for u in out).str(9))
    return out


@lru_cache(None)
def distortion(i):
    n = N
    t, u = R(i)/T, R(i+1)/T
    c0 = [R(0)]*(n//2+1)
    c1 = c0[:]
    for k in range(1, L+1):
        j = min(k % n, n-k % n)
        if j:
            z = (PI*k)**2
            w = z/(t*t+z)**2*R(k % n)/k
            c0[j] += w
            c1[j] += w/(2*R(k).sqrt())
    c1[1] -= (u/u.sinh())**2/(2*(4*u*u+PI**2))
    c0[-1] *= ROOT2
    c1[-1] *= ROOT2
    assert all(z > 0 for z in c1[1:])
    scale = 2*(1+R(3)/n-2*(R(2)/n).sqrt())
    return (scale*sum(x*x for x in c0), scale*sum(2*x*y for x, y in zip(c0, c1)),
            scale*sum(y*y for y in c1))


def check(*args):
    n = N
    a, b, J, L_star, d2, d5, h2, h5 = map(R, args)
    data = costs()
    masses = [R(0), R(0)]+[harmonic(n, k) for k in range(2, n-1)]
    factors = [R(1), R(1), h2, h5, h5, h5, R(1)]
    peaks = []
    for i in range(8*T+1):
        t, u, tail, p, base, cap, off = cell(n, i)
        if tail:
            r = min((a*t).lower(), b.lower(), (J*(t/2).tanh()/4).lower(),
                    (L_star*t.tanh()/4).lower())/t
        else:
            r = min(a.lower(), (b/u).lower(), (J*(u/2).tanh()/(4*u)).lower(),
                    (L_star*u.tanh()/(4*u)).lower())
        assert r > 0 and all(r*masses[k]*factors[k] > p[k] for k in range(2, n-1))
        charges = [p[k]**2/(r*masses[k]*factors[k]-p[k]) for k in range(2, n-1)]
        low = [p[k]/(r*masses[k]) for k in range(2, 6)]
        if not tail:
            z0, z1, z2 = distortion(i)
        best = R(0)
        for w, g, d, s, q, h1, d1, U in data:
            cc = max(sum(z*U[abs(k-l)] for l, z in enumerate(charges)).upper()
                     for k in range(len(charges)))
            extra = R(0)
            if not tail:
                rest = (n-1)*(R(1)/2+s/(5*R(L).sqrt()))/(PI**2*L**2)
                extra = s*((z0+z1*s+z2*q).sqrt()+ROOT2*rest)
            bound = (w*(base+extra+cc)+(g/(d+cap)+h1/(d1+cap))*off)/r
            best = max(best, bound.upper())
        peaks.append((best, low[0].upper(), max(x.upper() for x in low[1:])))
    columns = [max(col) for col in zip(*peaks)]
    print("row", n, "3.3", *args, "maxima", *[v.str(10) for v in columns], flush=True)
    assert columns[0] < 1 and columns[1] < d2 and columns[2] < d5
    return columns


if __name__ == "__main__":
    print("bits", ctx.prec, "threads", ctx.threads, "meshes", S, G, V, T, MESH, "cut", L)
    check(".0625", ".049", ".500", ".250", ".0125", ".093", ".20", ".50")
    print("Eight-side row passed.")
