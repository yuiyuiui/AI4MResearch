"""Six-side phase row with uniform budget. See the corresponding derivation in the paper. Arb, one thread."""
from functools import lru_cache

import ab_weights as ab
from frob_phase import R, ctx, T, PI, moment, harmonic, cell

if not __debug__:
    raise RuntimeError("assertions required")
assert T == 128
assert ctx.prec >= 164
ctx.threads = 1
S, G, V, MESH = 1024, 2048, 512, 1024
N = 6
START = 352
BANDS = [352, 416, 464, 512, 560, 600, 656]
GRID = 10**8
GAMMA = R(1)/5
RAD = R(3)/4


A_STAR = R("6.31063")
FLOOR = R(START)/MESH


def cut(g):
    return (PI*g/N).sin()**2


RESERVE = list(map(R, (".36", ".43", ".47", ".47", ".39", ".30")))
DISCOUNT = list(map(R, (".29", ".35", ".38", ".35", ".28", ".20")))


def down(x):
    return int((GRID*x).lower().floor().unique_fmpz())


def up(x):
    return -down(-x)


def least(f):
    """Integer sparse table. Return the minimum on [i,j)."""
    tab = [f]
    b = 1
    while 2*b <= len(f):
        row = tab[-1]
        tab.append([min(x, y) for x, y in zip(row, row[b:])])
        b *= 2

    def get(i, j):
        assert 0 <= i < j <= len(f)
        k = (j-i).bit_length()-1
        return min(tab[k][i], tab[k][j-2**k])

    return get


def triangle(lo, hi, gamma, fee, far, table):
    """Boxes in shortest, preceding and following gap."""
    m = MESH
    cost = least(table)
    start = lo
    top = 6*m-3*start
    alpha = down((gamma if gamma > 0 else R(1))*R("1.85")/3)
    assert alpha*(m+2*start)**2//m**2 > up(fee)
    deductions = [1+up(fee) for i in range(lo, hi+1)]
    cosine = [(PI*i/m).cos().abs_upper() for i in range(lo, hi+1)]
    other = [down(2*far*(1-z)) for z in cosine]
    slack = GRID
    count = 0
    stack = [(lo, hi, start, 4*m, start, 4*m)]
    while stack:
        i, j, a, b, c, d = stack.pop()
        x = i+a+c
        if x > top:
            continue
        count += 1
        y = min(j+b+d, top+1)
        available = (cost(a, b)+cost(a+i, b+j)+cost(c, d)+cost(c+i, d+j)+cost(x, y)
                     +alpha*max(0, x-3*m)**2//m**2+min(other[i-lo], other[j-lo]))
        margin = available-deductions[i-lo]
        if margin > 0:
            slack = min(slack, margin)
            continue
        if j-i == b-a == d-c == 1:
            raise AssertionError((lo, hi, gamma, i, a, c, margin, count))
        if j-i >= max(b-a, d-c):
            z = (i+j)//2
            stack.extend([(i, z, a, b, c, d), (z, j, a, b, c, d)])
        elif b-a >= d-c:
            z = (a+b)//2
            stack.extend([(i, j, a, z, c, d), (i, j, z, b, c, d)])
        else:
            z = (c+d)//2
            stack.extend([(i, j, a, b, c, z), (i, j, a, b, z, d)])
    print("triangle", lo, hi, "boxes", count, "slack units", slack, "far", far.str(8))


def reserves(integral, cells):
    m = MESH
    x = (RAD/N).sinh()**2
    base = []
    for i in range(6*m//2):
        if i < START:
            base.append(None)
            continue
        a, b = R(i)/m, R(i+1)/m
        sine = min((PI*a).sin().abs_lower(), (PI*b).sin().abs_lower())
        if i % m in (0, m-1):
            sine = R(0)
        d = cut(b)
        iv = integral(d)
        assert iv > 0
        base.append((sine*sine, 2*iv/(N*N*d), (cut(a)+x)*iv))
    for j in range(-1, len(BANDS)-1):
        if j < 0:
            gamma = R(0)
        else:
            lo, hi = BANDS[j], BANDS[j+1]
            gamma, fee = GAMMA, DISCOUNT[j]
            d = cut(R(hi)/m)
            num = (d+x)*sum(f*y/(y+d) for f, y in cells)
        far = R(100)
        table = []
        for row in base:
            if row is None:
                table.append(0)
                continue
            sine, value, denom = row
            if j >= 0:
                value *= gamma+max(R(0), (1-num/denom).lower())
            far = min(far, value.lower())
            table.append(down(sine*value))
        table += table[::-1]
        if j < 0:
            assert far > R(".067")
            for k, fee in enumerate(RESERVE):
                triangle(BANDS[k], BANDS[k+1], gamma, fee, far, table)
        else:
            triangle(lo, hi, gamma, fee, far, table)


@lru_cache(None)
def kernels():
    n = N
    h = R(1)/n
    A = sum(2*n**6*l*(moment(n*l-1)-moment(n*l+1)) for l in range(1, 33))
    assert A > A_STAR
    cells = []
    P, K, derivative = R(0), R(0), R(0)
    d0, cap = cut(FLOOR), (R("2.25")/n).sinh()**2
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
    for i in list(range(13, 41))+list(range(42, 121, 4))+[120]:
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
    for i in range(G-1, START*G//MESH-1, -1):
        g = R(i)/G
        d = cut(g)
        value = integral(d)
        assert value > 0
        F = 2*((PI*g).sin()/n)**2*value/d
        sinc = (PI*(1-g)).sin()*g/(n*(1-g)*(PI*g/n).sin())
        q = min(q, (2*sinc**2*integral(cut(R(i+1)/G))).lower())
        gaps.append((F, d, value, q, g))
    assert gaps[-1][4] == FLOOR and gaps[-1][3] > R("1.85")
    print("diagonal", A.str(11), "derivative", derivative.str(9), "C", q.str(9))
    reserves(integral, cells)
    return A, gaps[::-1], integral


TRIG = 128
ANGLES = 128


@lru_cache(None)
def sample_angle():
    return [((PI*i/(2*ANGLES)).sin(), (PI*i/(2*ANGLES)).cos())
            for i in range(ANGLES+1)]


def price(beta, H, far, P):
    """Reciprocal of the lower weighted average product."""
    cap = min(R(".5"), (H/P).lower())
    fee = min(cap/4, (far/P).lower())
    margin = (1-cap)**2+(cap-3*fee)**2+3*fee**2-R(1)/5
    assert margin > 0
    a, b = (beta*5/6).sqrt(), (beta*margin).sqrt()
    assert 4*a/5+2*a**2/5+b+2*a*b < 5
    q = min(((1-a*c)*(1+a*c/5-b*s)).lower() for s, c in sample_angle())
    q -= 5*(PI/(2*ANGLES))**2/8
    assert q > 0
    return (1/q).upper()


def bands():
    out = []
    for j in range(len(BANDS)-1):
        a, b = R(BANDS[j])/MESH, R(BANDS[j+1])/MESH
        far = R(".067")*(1-max((PI*a).cos().abs_upper(), (PI*b).cos().abs_upper()))
        assert far > 0
        out.append((BANDS[j]*G//MESH, BANDS[j+1]*G//MESH, RESERVE[j], far))
    out.append((BANDS[-1]*G//MESH, G, R(0), R(0)))
    return out


@lru_cache(None)
def costs(budget):
    n = N
    A, gaps, _ = kernels()
    SHIFT = START*G//MESH
    assert G % MESH == 0 and BANDS[0] == START
    high = R(BANDS[-1])/MESH
    assert (PI*high).sin()**2*cut(R(1)) > cut(high)
    assert gaps[BANDS[-1]*G//MESH-SHIFT][0] > R(".201")
    x = (RAD/n).sinh()**2
    cutoffs = []
    for i in range(SHIFT, BANDS[-1]*G//MESH):
        _, d, val, _, _ = gaps[i-SHIFT]
        F, _, _, _, y = gaps[i+1-SHIFT]
        cutoffs.append(((d+x)*val, GAMMA*F))
    parts = bands()
    results = []
    smallest = G
    for k in range(V):
        o = R(k+1)/V
        w = 1-R(k)/V
        B = R(budget)
        beta = B*w/A
        assert beta < R(6)/5
        if beta < R(12)/25:
            first = (1-(beta/3).sqrt())**(-2)
        else:
            first = 2/(R(6)/5-beta)
        P0 = first*o*B
        assert gaps[0][0] > P0
        for j, (lo, hi, H, far) in enumerate(parts):
            final = hi == G
            lam = first if final else min(first.upper(), price(beta, H, far, P0))
            P = lam*o*B
            if not final and gaps[hi-SHIFT][0]+H > P:
                continue
            # Increase the lower endpoint only when strictly justified.
            left, right = lo, hi
            while right > left+1:
                mid = (left+right)//2
                F, _, _, _, y = gaps[mid-SHIFT]
                if F+H > P:
                    left = mid
                else:
                    right = mid
            smallest = min(smallest, left)
            _, d, value, cr, _ = gaps[left-SHIFT]
            Q = P/cr
            discount = R(1)
            if not final:
                discount = R(0)
                top = (d+x)*value
                for i in range(left, hi):
                    denom, fee = cutoffs[i-SHIFT]
                    discount = max(discount, (top/denom*(1+GAMMA-(DISCOUNT[j]+fee)/P)).upper())
                discount = min(discount, R(1))
            results.append((w/A, lam*o/(2*n*n*value), d, Q, discount, j))
    if budget == "4.0":
        assert smallest >= 939 and all(x[3] < R("1.543") for x in results)
    elif budget == "5.0":
        assert smallest >= 762 and all(x[3] < R("3.012") for x in results)
    print(budget, "spacing", (R(smallest)/G).str(11), "rows", len(results),
          "Q", max(z[3].upper() for z in results).str(10))
    return results


@lru_cache(None)
def coordinates():
    rows = [tuple((2*PI*i*k/(N*TRIG)).cos()/N for k in range(1, N-1))
            for i in range(N*TRIG//2+1)]
    c = [tuple((2*PI*l*k/N).cos() for k in (1, 2, 3)) for l in (1, 2, 3)]
    return rows, c


def matrix(coeff):
    f, cs = coordinates()
    step = TRIG
    n = N
    error = (2*PI/n)**2*sum((k+1)**2*z for k, z in enumerate(coeff))/(8*n*step**2)
    vals = [sum(x*y for x, y in zip(row, coeff)) for row in f]
    diagonal = vals[0]
    assert START*step % MESH == 0
    first = START*step//MESH
    low = min(x.lower() for x in vals[first:])-error
    mx, factor = [], []
    for k in (1, 2, 3):
        j = k*step
        base = max(x.upper() for x in vals[j:])
        mx.append(base+error)
        factor.append(max(R(0), max(((vals[i]-base)*(i+1)/(j-i)).upper()
                                    for i in range(k*first, j))))
    mx[-1] /= 2
    q0 = diagonal+2*sum(mx)-n*low
    qr = diagonal+2*max(sum(x*y for x, y in zip(mx, c)).upper() for c in cs)
    q = ((q0+qr)/2).upper()
    c1, c2, c3 = factor
    # The two orientations of antipodal pairs use the same k=3 bound.
    sq = c1**2+R(5)/4*c2**2+c3**2
    gain = []
    for b in BANDS[1:]:
        j = (b*step+MESH-1)//MESH
        cmax = max(R(0), max(((vals[i]+error-mx[0])*(i+1)/(step-i)).upper()
                             for i in range(first, j+1)))
        gain.append(max(R(0), ((c1**2-cmax**2)*(R(MESH)/b-1)**2).lower()))
    gain.append(R(0))
    return q, sq, gain


def check(budget, *args):
    n = N
    a, b, *eta = map(R, args)
    assert len(eta) == n-3
    data = costs(budget)
    masses = [harmonic(n, k) for k in range(2, n-1)]
    scale = 2*(1+R(3)/n-2*(R(2)/n).sqrt())
    peaks = []
    for i in range(8*T+1):
        t, u, tail, p, _, cap, off = cell(n, i)
        if t > R("2.25"):
            cap = (R("2.25")/n).sinh()**2
        if tail:
            r = min((a*t.tanh()/t).lower(), (b/t).lower())
        else:
            r = min((a*u.tanh()/u).lower(), (b/u).lower())
        ratios = [z/(r*m) for z, m in zip(p[2:], masses)]
        assert all(z < h for z, h in zip(ratios, eta))
        coeff = [p[1]]+[pk/(1-z/h) for pk, z, h in zip(p[2:], ratios, eta)]
        base, sq, rebate = matrix(coeff)
        best = R(0)
        for j, (w, g, d, Q, discount, band) in enumerate(data):
            direct = off*g/(d+cap)
            if u <= RAD:
                direct *= discount
            extra = (scale*max(R(0), (Q*sq-rebate[band]).upper())).sqrt()
            ratio = ((w*(base+extra)+direct)/r).upper()
            if ratio > best:
                best = ratio
                it = j
        peaks.append((best, it, *[z.upper() for z in ratios]))
    for i, j in [(0, 96), (96, 8*T+1)]:
        k = max(range(i, j), key=lambda l: peaks[l][0])
        print("peak", k, peaks[k][1], peaks[k][0].str(10))
    columns = [max(v) for v in zip(*peaks)]
    print("row", n, *args, "low", *[z.str(10) for z in columns[2:]], flush=True)
    assert len(columns) == 5 and columns[0] < 1
    return columns[2:]


if __name__ == "__main__":
    print("bits", ctx.prec, "threads", ctx.threads, "meshes", S, G, V, T, MESH, TRIG, ANGLES)
    for budget, a, b, d2, d3, d4 in [
        ("4.0", ".074", ".047", ".0371", ".0841", ".1314"),
        ("5.0", ".111", ".058", ".0301", ".0681", ".1065"),
    ]:
        row = check(budget, a, b, ".12", ".24", ".34")
        assert all(x < R(y) for x, y in zip(row, [d2, d3, d4]))
    print("Both six-side rows passed.")
