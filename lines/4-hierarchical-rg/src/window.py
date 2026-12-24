"""CERTIFIED enclosure of sigma_MK(beta) for ALL beta in cells [b0-h,b0+h] (SU(2), lambda=4), Taylor-model flow.
usage: window.py part nparts bmax [tag]     -> results/window_<tag><part>.json"""
import sys, json, time, os
from fractions import Fraction as F
from flint import arb, arb_poly, ctx
from mkball import *
from sigma import basin, evals, precision, SC

def cells(bmax):
    out = []; lo = F(1, 2500)
    while lo < 1:
        hi = min(lo * (2 if lo < F(1, 5) else F(5, 4)), F(1)); out.append(((lo + hi) / 2, (hi - lo) / 2)); lo = hi
    while lo < bmax: out.append((lo + F(1, 8), F(1, 8))); lo += F(1, 4)
    return out

def q2a(q): return arb(q.numerator) / arb(q.denominator)

def rng(P):
    """enclosure of the range of P on |t|<=1"""
    c = P.coeffs()
    return (c[0] if c else arb(0)) + arb(0, 1) * sum((abs(x) for x in c[1:]), arb(0)).abs_upper()

def harvest(s, todo, n, M, B0, H, ln4, Lst, pw, slope, lnsig, Rs, ns):
    sc = arb(2) ** (-s.p); P0 = arb_poly([arb(x) * sc for x in s.a[0]]); P1 = arb_poly([arb(x) * sc / 2 for x in s.a[1]])
    D0, D1 = P0.derivative(), P1.derivative(); left = []
    for i in todo:
        U = arb(2 * i + 1 - M) / M; I = U + arb(0, 1) / M
        # re-expand about U: beta = U + t/M, |t|<=1 (removes the dependency problem of interval Horner)
        loc = arb_poly([U, arb(1) / M]); ball = arb(0, 1)
        vals = [rng(arb_poly([arb(x) for x in r])(loc)) * sc for r in s.a]
        if basin(s, None, vals) is None: left.append(i); continue
        def x(t): return -(P1(t) / P0(t)).log() - Lst
        p0I, p1I = rng(P0(loc)), rng(P1(loc)); xI = -(p1I / p0I).log() - Lst
        # true x = xI + eta: norm error in a0, a1 (|d log| <= 2 E/lower bound) plus the lemma error
        c = p1I / p0I; E = arb(s.eps) * sc; p0 = p0I.abs_lower()
        eta = (2 * E / (c.abs_lower() * p0) + 2 * E / p0 + arb(80) / 3 * c.abs_upper()).abs_upper()
        rel = (eta / (xI.abs_lower() - eta)).abs_upper()
        g1 = -(rng(D1(loc)) / p1I - rng(D0(loc)) / p0I) / xI
        b_mid, b_I, rad = B0 + H * U, B0 + H * I, arb(0, 1) / M
        base = x(U).log() - n * ln4 + arb(0, 1) * rel
        lnsig.append(base + g1 * rad); ns.append(n)
        Rs.append(base + slope * b_mid - pw * b_mid.log() + (g1 + slope * H - pw * H / b_I) * rad)
    return left

def cell(b0, h, K, p, M=64):
    ctx.prec = p + 80
    B0, H = q2a(b0), q2a(h)
    J = precision(float(b0 + h), extra=max(0, p - 560 - int(32 * float(b0 + h))))[1]
    s = init_wilson(B0, H, p, J, K, "su2"); n = 0
    ln4 = arb(4).log(); Lst = 4 * ln4 / 3; pw = 4 * ln4 / 15; slope = 4 * ln4
    lnsig, Rs, ns = [], [], []; todo = list(range(M))
    while todo:                      # each subinterval is evaluated at the first step where the lemma applies to it
        ctx.prec = max(160, s.p + 32)
        v, _ = evals(s, arb(1))      # largest beta = largest c1; smallest beta enters the basin first
        v0, _ = evals(s, arb(-1))
        if v0[1] / v0[0] / 2 < arb("1.1e-4"): todo = harvest(s, todo, n, M, B0, H, ln4, Lst, pw, slope, lnsig, Rs, ns)
        if not todo: break
        s = step(s, 4); n += 1
        if n > 2000 or s.eps.bit_length() - s.p > -20: raise ArithmeticError("lost precision, %d subintervals left" % len(todo))
    f = lambda L: (min(float(z.lower()) for z in L), max(float(z.upper()) for z in L))
    a, b = f(lnsig); c_, d_ = f(Rs)
    down, up = lambda x: x - abs(x) * 1e-14 - 1e-15, lambda x: x + abs(x) * 1e-14 + 1e-15
    w = max(float(z.rad()) for z in Rs)
    return dict(lo=str(b0 - h), hi=str(b0 + h), n=[min(ns), max(ns)], K=K, p=p, lnsigma=[down(a), up(b)], R=[down(c_), up(d_)], subinterval_halfwidth=w)

if __name__ == "__main__":
    part, np_, bmax = int(sys.argv[1]), int(sys.argv[2]), F(sys.argv[3]); out = []
    tag = sys.argv[4] if len(sys.argv) > 4 else ""
    here = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")
    for i, (b0, h) in enumerate(cells(bmax)):
        if i % np_ != part: continue
        t = time.time(); b = float(b0); K = 50 if b < 1 else 80 if b < 5 else 100 if b < 12 else 130; p = 1000 + int(50 * b)
        for attempt in range(3):
            try: r = cell(b0, h, K, p, 64 if b < 1 else 400); break
            except ArithmeticError as ex: K, p = int(1.4 * K), int(1.4 * p); r = dict(lo=str(b0 - h), hi=str(b0 + h), failed=str(ex))
        r["seconds"] = round(time.time() - t, 1); out.append(r); print(r, flush=True)
        json.dump(out, open(os.path.join(here, f"window_{tag}{part}.json"), "w"), indent=1)
