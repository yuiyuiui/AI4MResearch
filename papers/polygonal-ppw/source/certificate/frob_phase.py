"""Arb verification of the manuscript. Optional argument is precision in bits."""
from functools import lru_cache
import sys
import ab_weights as ab
from short_radial import R, ctx, mu

if not __debug__:
    raise RuntimeError("assertions required")
ctx.prec = int(sys.argv[1]) if len(sys.argv) > 1 else 164
assert ctx.prec >= 164
ctx.threads = 1
PI = R.pi()
ROOT2 = R(2).sqrt()
S, G, V, T, L = 512, 1024, 256, 128, 96

# n, B, a, b, J, L*, d2, d5
ROWS = [
    (10, "2.34", ".049", ".047", ".392", ".196", ".0056", ".064"),
    (9, "2.65", ".054", ".047", ".432", ".216", ".0083", ".078"),
    (9, "2.552", ".053", ".047", ".424", ".212", ".0083", ".079"),
    (10, "2.34", ".050", ".048", ".400", ".200", ".0055", ".063"),
    (9, "2.65", ".054", ".048", ".432", ".216", ".0081", ".078"),
]
A_STAR = {9: "7.25577", 10: "7.48665"}


@lru_cache(None)
def moment(k):
    return mu(0, k)/(k*k)


def harmonic(n, k):
    z = moment(k) - (n-k)*(moment(n-1)-moment(n+1)) - moment(2*n-k)
    assert z > 0
    return 4*n**5*z


@lru_cache(None)
def kernels(n):
    h = R(1)/n
    A = sum(2*n**6*l*(moment(n*l-1)-moment(n*l+1)) for l in range(1, 9))
    assert A > R(A_STAR[n])

    def cut(g):
        return (PI*g/n).sin()**2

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
    for i in range(20, 41):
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
    for i in range(G-1, G//2-1, -1):
        g = R(i)/G
        d = cut(g)
        value = integral(d)
        assert value > 0
        F = 2*((PI*g).sin()/n)**2*value/d
        sinc = (PI*(1-g)).sin()*g/(n*(1-g)*(PI*g/n).sin())
        q = min(q, (2*sinc**2*integral(cut(R(i+1)/G))).lower())
        assert q > 0
        gaps.append((F, d, value, q, g))
    print("kernels", n, "diagonal", A.str(11), "derivative", derivative.str(9))
    return A, gaps


@lru_cache(None)
def costs(n, B_text):
    A, gaps = kernels(n)
    B = R(B_text)
    assert B/A < R(n*(n-2))/(2*(n-1)**2)
    out = []
    minimum = R(1)
    for k in range(V):
        o = R(k+1)/V
        w = 1-R(k)/V
        price = 1/(1-(B*w*(n-2)/(2*n*A)).sqrt())**2
        H = o*price
        _, d, val, cr, gap = next(z for z in gaps if z[0] > B*H)
        minimum = min(minimum, gap)
        Q = B*H/cr
        out.append((w/A, H/(2*n*n*val), d, Q.sqrt(), Q))
    assert minimum > R(".5") and (PI*minimum/n).sin()**2 > R(1)/(n*n-1)
    print("spacing", n, B_text, "gap", minimum.str(9),
          "Q", max(u[-1].upper() for u in out).str(9))
    return out


@lru_cache(None)
def distortion(n, i):
    t, u = R(i)/T, R(i+1)/T
    c0 = [R(0)]*(n//2+1)
    c1 = c0[:]
    for k in range(1, L+1):
        j = min(k % n, n-k % n)
        if j:
            z = (PI*k)**2
            w = z/(t*t+z)**2
            c0[j] += w
            c1[j] += w/(2*R(k).sqrt())
    c1[1] -= (u/u.sinh())**2/(2*(4*u*u+PI**2))
    if n % 2 == 0:
        c0[-1] *= ROOT2
        c1[-1] *= ROOT2
    assert all(z > 0 for z in c1[1:])
    scale = 2*(1+R(3)/n-2*(R(2)/n).sqrt())
    return (scale*sum(x*x for x in c0), scale*sum(2*x*y for x, y in zip(c0, c1)),
            scale*sum(y*y for y in c1))


@lru_cache(None)
def cell(n, i):
    t, u = R(i)/T, R(i+1)/T
    tail = i == 8*T

    def pk(k):
        m = n-k
        if tail:
            return (-2*k*t/n).exp()/t
        if not i:
            return R(2)*(m**3-m)/(3*n**3)
        return ((2*m*t/n).sinh()-m*(2*t/n).sinh())/(2*t*t.sinh()**2)

    p = [pk(k) for k in range(n-1)]
    if tail:
        base = sum(p[1:])
        assert (2/(t/n).tanh()+2/(2*t/n).tanh())/n < 2
    else:
        c = ((t/n).sinh()/t.sinh())**2 if i else R(1)/n**2
        sub = (u/n).tanh()/(2*u)*(1-c)
        base = (p[0]/2-sub+p[1]/2)/2
    cap = min(t, R("2.5"))
    dcap = (cap/n).sinh()**2
    z = u/n
    ratio = (t/t.sinh())**2 if i else R(1)
    off = ratio*((2*z).sinh()/(2*z))*(z.sinh()/z)**2
    return t, u, tail, p, base, dcap, off


def check(n, B, *args):
    a, b, J, L_star, d2, d5 = map(R, args)
    data = costs(n, B)
    masses = [R(0), R(0)] + [harmonic(n, k) for k in range(2, n-1)]
    peaks = []
    for i in range(8*T+1):
        t, u, tail, p, base, cap, off = cell(n, i)
        if tail:
            r = min((a*t).lower(), b.lower(), (J*(t/2).tanh()/4).lower(),
                    (L_star*t.tanh()/4).lower())/t
        else:
            r = min(a.lower(), (b/u).lower(), (J*(u/2).tanh()/(4*u)).lower(),
                    (L_star*u.tanh()/(4*u)).lower())
        assert r > 0 and all(r*masses[k] > p[k] for k in range(2, n-1))
        # The full square completion also handles the case j = 1.
        base += sum(p[k]**2/(r*masses[k]-p[k]) for k in range(2, n-1))
        low = [p[k]/(r*masses[k]) for k in range(2, 6)]
        if not tail:
            z0, z1, z2 = distortion(n, i)
        best = R(0)
        for w, g, d, s, q in data:
            extra = R(0)
            if not tail:
                rest = (1+s/(3*R(L).sqrt()))/(PI**2*L)
                extra = s*((z0+z1*s+z2*q).sqrt()+ROOT2*rest)
            bound = (w*(base+extra)+g*off/(d+cap))/r
            best = max(best, bound.upper())
        peaks.append((best, low[0].upper(), max(x.upper() for x in low[1:])))
    columns = [max(col) for col in zip(*peaks)]
    print("row", n, B, *args, "maxima", *[v.str(9) for v in columns], flush=True)
    assert columns[0] < 1 and columns[1] < d2 and columns[2] < d5
    return columns


if __name__ == "__main__":
    print("bits", ctx.prec, "threads", ctx.threads, "meshes", S, G, V, T, "cut", L)
    for row in ROWS:
        check(*row)
    print("All phase rows passed.")
