"""Certified string tension from the flow, using the strong-coupling lemma (NOTES.md, Lemma 2)."""
import math
from flint import arb, arb_poly, ctx
from mkball import *

SC = {"su2": (10, 40), "u1": (1, 40)}   # invariant S <= s c1^2,  |log c1' - lam log(lam c1)| <= C c1   (lam = 4)

def evals(s, u):
    """enclosures at u (arb) of a_j, j<len(a), and the norm error"""
    sc = arb(2) ** (-s.p)
    out = []
    for r in s.a:
        v = arb(0)
        for x in reversed(r): v = v * u + x
        out.append(v * sc)
    return out, arb(s.eps) * sc

def basin(s, u, vals=None):
    """returns enclosure of log sigma_n := log(4^n sigma) at u if the hypotheses of the lemma hold, else None  (lam=4)"""
    if vals is None: v, e = evals(s, u)
    else: v, e = vals, arb(s.eps) * arb(2) ** (-s.p)     # range enclosures of the a_j
    g = s.g; E = arb(0, 1) * e
    a0 = v[0] + E
    if not a0 > 0: return None
    c1 = (v[1] + E / w(g, 1)) / d(g, 1) / a0
    if not (c1 > 0 and c1 < arb("1e-4")): return None
    S = (sum((w(g, j) * abs(v[j]) for j in range(2, len(v))), arb(0)) + e) / a0
    ss, C = SC[g]
    if not S < ss * c1 * c1: return None
    Lst = arb(4) * arb(4).log() / 3
    L = -c1.log()
    err = arb(C) * c1.abs_upper() / 3      # sum_k 4^-(k+1) C c1(n+k), c1(n+k) decreasing
    x = L - Lst + arb(0, 1) * err
    return x.log() if x > 0 else None

def flow_sigma(s, stop=1e-12, nmax=10**6, hook=None):
    """flow (lam=4) until c1 at u=0,+-1 is below stop; returns (n, state)"""
    n = 0
    while True:
        ctx.prec = max(128, s.p + 32)
        us = [arb(0)] if s.K == 0 else [arb(-1), arb(0), arb(1)]
        ok = True
        for u in us:
            v, e = evals(s, u); c = (v[1] / d(s.g, 1) / v[0])
            if hook and s.K == 0: hook(n, s, v, e)
            if not c < arb(stop): ok = False
        if ok or n >= nmax: return n, s
        s = step(s, 4); n += 1

def precision(beta, g="su2", extra=0):
    """heuristic choice of precision and number of characters (a bad choice only makes the certified error larger)"""
    p = int(32 * beta) + 560 + extra
    J = max(20, int(beta))
    while J * math.log(beta / 2 + 1e-9) - math.lgamma(J + 1) - beta * 0 > -p * 0.6932 - 10: J += 1 + J // 50
    return p, J

def lnsigma_point(beta, g="su2", extra=0, stop=1e-12, dJ=0, p=None):
    """beta: string / int / Fraction, converted at full precision"""
    from fractions import Fraction
    q = Fraction(beta); pp, J = precision(float(q), g, extra); ctx.prec = (p or pp) + 80
    beta = arb(q.numerator) / q.denominator
    s = init_wilson(beta, 0, p or pp, J + dJ, 0, g)
    n, s = flow_sigma(s, stop)
    r = basin(s, arb(0))
    if r is None: raise ArithmeticError("basin test failed")
    return n, r - n * arb(4).log(), s
