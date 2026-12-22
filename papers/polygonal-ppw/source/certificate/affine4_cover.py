"""Exact box traversal for AFFINE4. Only the posterior tests decide leaves."""

import os

# Enforce one thread before importing the numerical libraries.
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
             "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[name] = "1"

import argparse
from collections import Counter
import itertools
import math
from pathlib import Path
import sys
import time

import flint
from flint import arb as R, arb_mat as Mat, ctx
import numpy as np
import scipy

from affine4_check import OuterTrial, bernstein, check_square, delta, metric
from affine4_control import (DEGREES, coefficients, corrected_grams, projected_cost,
                             restrict)
from affine4_fast import conversion
from affine4_probe import (Tables, Witness, control_rows, shape_scale, SIEVE)


if not __debug__:
    raise RuntimeError("Use assertions")
BASE = 1 << 44
DEN = 1000 * BASE
V_END = 933 * BASE
RAD = 995 * BASE
LOCAL = 200 * BASE
ROOT = ((0, 0, -RAD, -RAD), (V_END, V_END, RAD, RAD))
UNIT = 1 << 32
PROOF = Path(__file__).resolve().with_name("affine4_tree.txt")


def classify(box):
    a, b = box
    if a[0] > b[1]:
        return "X"
    if sum(max(0, a[j], -b[j])**2 for j in (2, 3)) >= RAD**2:
        return "R"
    # On admissible points 0 <= u <= v.
    if b[1] <= LOCAL and max(abs(a[2]), abs(a[3]), abs(b[2]), abs(b[3])) <= LOCAL:
        return "S"
    return ""


def split(box, axis):
    left, right = box
    assert 0 <= axis < 4
    x, r = divmod(left[axis] + right[axis], 2)
    if r or not left[axis] < x < right[axis]:
        raise RuntimeError("Exact midpoint budget exceeded")
    hi = right[:axis] + (x,) + right[axis+1:]
    lo = left[:axis] + (x,) + left[axis+1:]
    return (left, hi), (lo, right)


def lower_bound(box):
    # Uniform bounds for the actual first eigenvalue on the physical part of
    # the box. Geometry outside the metric disk is irrelevant for this bound.
    lo, hi = box
    d0 = DEN*DEN - sum(max(abs(lo[j]), abs(hi[j]))**2 for j in (2, 3))
    pi = R.pi()
    best = R(0)
    if d0 > 0:
        best = pi*R("2.4048")**2 * R(d0).sqrt()/(2*DEN)
    # Each direction is an integer multiple of a center edge normal.
    u2, v2 = lo[0] + hi[0], lo[1] + hi[1]
    for ep, side in itertools.product((-1, 1), repeat=2):
        x = u2 + 2*DEN*ep
        y = 2*DEN*side - v2
        # Support widths in units of 1/DEN. All extrema use integer arithmetic.
        dots = [-x*DEN, x*DEN]
        for u, v in itertools.product((lo[0], hi[0]), (lo[1], hi[1])):
            dots.extend([x*v + y*(u+DEN), x*v + y*(u-DEN)])
        width = max(dots) - min(dots)
        prod = (x*x + y*y)*DEN
        prod += min((x*x-y*y)*lo[2], (x*x-y*y)*hi[2])
        prod += min(2*x*y*lo[3], 2*x*y*hi[3])
        assert width > 0
        if prod > 0:
            alt = pi*pi*R(prod)*DEN/(width*width)
            if alt.lower() > best.lower():
                best = alt
    return best.lower()


def floats(box):
    lo, hi = box
    c = np.array([(a+b)/(2*DEN) for a, b in zip(lo, hi)])
    h = np.array([(b-a)/(2*DEN) for a, b in zip(lo, hi)])
    trial_point = c.copy()
    trial_point[2:] *= min(1., .99/max(1e-12, np.linalg.norm(c[2:])))
    return c, h, trial_point


def direction(entries):
    # Floating nomination of one common weight on the dipole complement.
    a, b, h = entries[:, 0, :].T
    if np.max(a) >= -1e-10:
        return None
    x = entries[:, 1, 1] - b*b/a
    y = entries[:, 2, 2] - h*h/a
    off = entries[:, 1, 2] - b*h/a
    tr = x+y
    if np.max(tr) < -1e-9:
        return 0, 0
    z = np.column_stack([x-y, 2*off])
    normal = -np.mean(z, axis=0)
    supports = SIEVE
    if np.linalg.norm(normal) > 0:
        supports = np.vstack((SIEVE, normal/np.linalg.norm(normal)))
    score = np.max(tr[:, None] + z @ supports.T, axis=0)
    i = np.argmin(score)
    if score[i] >= -1e-8:
        return None
    return tuple(math.trunc(float((UNIT-2)*q)) for q in supports[i])


def nominate(witness, c0, half, lower):
    g, lin, mg, m2g, dm, mm = control_rows(c0, half, witness.qm)
    low = float(lower)

    def product(x, co):
        return np.einsum("ik,kpq->ipq", x, co)

    weight = direction(product(g, witness.k) - 2.5*low*product(dm, witness.mass))
    if weight is not None:
        return "D", weight, None
    e, eu = g @ witness.qk, lin @ witness.qk
    if min(e) <= 0 or min(mm) <= 0:
        return None
    b = np.column_stack([mg, e+eu, e-eu])
    eta = witness.error(g, b, m2g @ witness.qk)
    if not (0 <= eta < .225):
        return None
    # Generous nomination guard near badly conditioned metrics. This guard
    # is only for efficiency. Posterior verification of every row is required.
    e_int = math.ceil(UNIT*eta) + 65536
    eta = e_int/UNIT
    if eta >= .225:
        return None
    discr = np.sqrt(2.25 - 10*eta)
    z_int = math.ceil(UNIT*(3.5-discr)/(5*(1+eta))) + 4096
    c_int = math.floor(UNIT*(3.5+discr)/(5*(1+eta))) - 4096
    z, c = z_int/UNIT, c_int/UNIT
    if low <= z*max(e/mm) or z >= c:
        return None
    d = product(mg, witness.k) - 2.5*c*product(np.column_stack([e, eu]), witness.mass)
    weight = direction(d)
    if weight is not None:
        return "A", weight, (e_int, z_int, c_int)
    return None


def scaled_box(box):
    return [(R(a)/DEN, R(b-a)/DEN) for a, b in zip(*box)]


class Undecided(Exception):
    """A numerical proposal did not pass. Only subdivision is allowed."""


def require_sign(condition):
    if not condition:
        raise Undecided


def check_schur(d, weight):
    x, y = weight
    assert x*x + y*y <= UNIT*UNIT
    a = d[0, 0]
    require_sign(a < 0)
    u = d[1, 1] - d[0, 1]**2/a
    v = d[2, 2] - d[0, 2]**2/a
    h = d[1, 2] - d[0, 1]*d[0, 2]/a
    q = u + v + ((u-v)*x + 2*h*y)/UNIT
    require_sign(q < 0)
    return a, q


def check_direct(box, lower, weight, kin, mas):
    # No positive coefficient-metric hypothesis in this branch.
    rows = [metric(ep) for ep in (1, -1)]
    powers = [x for item in rows for x in item[:3]] + [delta*item[3] for item in rows]
    entries = zip(*(bernstein(h, box, degrees=DEGREES)[1] for h in powers))
    info = []
    for row in entries:
        d = Mat(3, 3)
        for a, k in zip(row[:6], kin):
            d += k*a
        for a, m in zip(row[6:], mas):
            d -= m*(R("2.5")*lower*a)
        info.append(check_schur(d, weight))
    assert len(info) == 72
    return info


def check_residual(box, lower, weight, proposal, kin, mas, grams):
    eta, z, c = proposal
    assert 0 < z < c < UNIT and eta >= 0
    for j in (z, c):
        # Strict scalar quadratic negativity in exact integers.
        assert 2*UNIT**3 - 7*UNIT**2*j + 5*(UNIT+eta)*j*j < 0
    info = []
    for row in coefficients(box, kin, mas):
        raw, scaled = row[:6], row[6:14]
        m2e, e, dm = row[14:]
        require_sign(m2e > 0 and e > 0 and dm > 0)
        low_gap = lower*dm - (e*z)/UNIT
        require_sign(low_gap > 0)
        for j in (0, 3):
            aa, ab, bb = raw[j:j+3]
            require_sign(aa > 0 and aa*bb - ab*ab > 0)
        cost = projected_cost(scaled, raw, grams)
        error_gap = m2e*eta/UNIT - cost
        require_sign(error_gap > 0)
        d = Mat(3, 3)
        for a, k in zip(scaled[:6], kin):
            d += k*a
        for a, m in zip(scaled[6:], mas):
            d -= m*(R("2.5")*a*c/UNIT)
        info.append(check_schur(d, weight) + (-low_gap, -error_gap))
    assert len(info) == 72
    return info


class Verifier:
    def __init__(self):
        self.outer = OuterTrial()
        self.tables = Tables(8)
        self.trial_map = conversion(6, False)
        self.stream_map = conversion(10, True)
        self.count = Counter()
        self.worst = {}

    def record(self, kind, info):
        names = ("pivot", "Schur", "anchor", "residual")
        # Diagnostic values never control acceptance.
        for name, col in zip(names, zip(*info)):
            key = kind + "_" + name
            hi = max(float(x.upper()) for x in col)
            self.worst[key] = max(self.worst.get(key, -math.inf), hi)

    def try_box(self, box, name=""):
        c0, half, point = floats(box)
        lower = lower_bound(box)
        w = Witness(self.tables, point)
        proposal = nominate(w, c0, half, lower)
        if proposal is None:
            return ""
        kind, weight, param = proposal
        if name and kind != name:
            return ""
        # Trial *choices* are converted to finite real coefficients. Nothing
        # from the floating calculation certifies a sign.
        data = (self.trial_map @ w.trial_columns).T
        assert np.all(np.isfinite(data))
        z = Mat(data.tolist())
        kin, mas = restrict(self.outer, z)
        coords = scaled_box(box)
        assert lower > 0
        if kind == "D":
            info = check_direct(coords, lower, weight, kin, mas)
        else:
            assert kind == "A"
            data = (self.stream_map @ w.stream_columns).T
            assert np.all(np.isfinite(data))
            psi = Mat(data.tolist())
            grams = corrected_grams(self.outer, z, None, supplied=psi)
            info = check_residual(coords, lower, weight, param, kin, mas, grams)
        self.record(kind, info)
        self.count[kind] += 1
        return kind


def pilot(verifier):
    tests = [
        ((0, 210, 9, 0), 35, "A"), ((930, 930, -800, 200), 10, "A"),
        ((925, 930, -995, 0), 10, "D"), ((925, 930, -704, 704), 10, "D"),
        ((920, 930, 703, -703), 10, "D"), ((5, 5, -995, 0), 10, "D"),
        ((925, 930, 0, 995), 10, "D"), ((900, 930, 0, -995), 10, "D"),
    ]
    for p, h, branch in tests:
        box = tuple(tuple((x + sign*h)*BASE for x in p) for sign in (-1, 1))
        result = verifier.try_box(box, branch)
        assert result == branch
        print("thousandths", p, h, result)
    # The earlier 16-unit guard gave a false positive proposal here. Its
    # interval test failed closed. Retry the exact same rectangle.
    old = ((15387665230725120, 14874743056367616, -15863204009738240, -2188028139274240),
           (16413509579440128, 15387665230725120, -15316196974919680, -1094014069637120))
    assert verifier.try_box(old, "A") == "A"
    print("guard regression A")
    print("diagnostics", verifier.worst)
    print("PASS pilot only")


class Cover:
    def __init__(self, mode, cap, seconds):
        self.mode = mode
        self.replay = mode == "replay"
        self.verifier = Verifier()
        self.tree = []
        self.source = ""
        if self.replay:
            self.source = PROOF.read_text(encoding="ascii").strip()
            assert set(self.source) <= set("0123XRSDA")
        self.leaves = Counter()
        self.depth = 0
        self.cap = cap
        self.deadline = time.monotonic()+seconds
        self.ticks = 0
        self.rejected = 0

    def check(self, box, depth):
        self.ticks += 1
        if time.monotonic() >= self.deadline or self.ticks > self.cap:
            raise RuntimeError(("incomplete under budget", self.ticks, self.leaves,
                                "last box", box, "depth", depth))
        if self.ticks % 4096 == 0:
            print("progress", self.ticks, dict(sorted(self.leaves.items())),
                  "depth so far", self.depth, flush=True)
        self.depth = max(self.depth, depth)
        token = self.source[len(self.tree)] if self.replay else ""
        cut = classify(box)
        if cut:
            outcome = cut
        elif self.replay:
            if token in "0123":
                outcome = token
            else:
                assert token in "AD"
                outcome = self.verifier.try_box(box, token)
                if not outcome:
                    raise RuntimeError(("no replay witness", self.ticks, box, token))
        else:
            _, half, point = floats(box)
            outcome = ""
            if max(half) <= .26:
                try:
                    outcome = self.verifier.try_box(box)
                except Undecided:
                    self.rejected += 1
                    outcome = ""
            if not outcome:
                weights = np.ones(4) if max(half) > .26 else np.sqrt(shape_scale(point))
                outcome = str(int(np.argmax(half/weights)))
        assert len(outcome) == 1 and (not self.replay or token == outcome)
        self.tree.append(outcome)
        if outcome in "0123":
            for sub in split(box, int(outcome)):
                self.check(sub, depth+1)
        else:
            assert outcome in "RSXAD"
            self.leaves[outcome] += 1

    def run(self):
        self.check(ROOT, 0)
        assert self.ticks == len(self.tree) == 2*sum(self.leaves.values()) - 1
        assert self.verifier.count["A"] == self.leaves["A"]
        assert self.verifier.count["D"] == self.leaves["D"]
        text = "".join(self.tree)
        if self.replay:
            assert text == self.source
        elif self.mode == "build":
            with PROOF.open("x", encoding="ascii") as f:
                f.write(text + "\n")
        print("nodes", len(text), "leaves", dict(sorted(self.leaves.items())))
        print("depth", self.depth, "split counts", [text.count(str(i)) for i in range(4)])
        print("posterior retries", self.rejected)
        print("diagnostic upper endpoints", self.verifier.worst)
        print("PASS full tree including square region")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("pilot", "build", "replay"))
    parser.add_argument("--refined", action="store_true")
    parser.add_argument("--nodes", type=int, default=120000)
    parser.add_argument("--seconds", type=float, default=600)
    opts = parser.parse_args()
    ctx.threads = 1
    ctx.prec, order = (224, 50) if opts.refined else (192, 46)
    print("Python", sys.version.split()[0], "numpy", np.__version__,
          "scipy", scipy.__version__, "python-flint", flint.__version__,
          "bits", ctx.prec, "threads", ctx.threads, "mode", opts.mode, flush=True)
    assert R("2.4048")**2*R(".92").sqrt() > R("1.75")*R.pi()
    if opts.mode == "pilot":
        pilot(Verifier())
        return
    if opts.mode == "build" and PROOF.exists():
        raise FileExistsError("This build would overwrite the existing tree. Use replay.")
    check_square(order)
    Cover(opts.mode, opts.nodes, opts.seconds).run()


if __name__ == "__main__":
    main()
