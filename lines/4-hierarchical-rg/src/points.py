"""CERTIFIED single-beta values: SU(2) up to large beta, oscillation scan, heat-kernel start, U(1) control.
usage: points.py su2|osc|hk|u1"""
import sys, os, json, time
from fractions import Fraction as F
from flint import arb, ctx
from sigma import *
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")
ln4 = lambda: arb(4).log()

def rec(beta, n, r, t):
    q = F(beta); ctx.prec = 200; B = arb(q.numerator) / q.denominator
    R = r + 4 * ln4() * B - 4 * ln4() / 15 * B.log()
    e = lambda x: [x.lower().str(18, radius=False), x.upper().str(18, radius=False)]
    # str() rounds to nearest in the last printed digit: the printed 18 digits are widened by the reader by 1 ulp
    return dict(beta=str(beta), n=n, lnsigma=r.str(16), R=R.str(12), R_bounds=e(R), log10_sigma=(r / arb(10).log()).str(10),
                phase=float((4 * B - 4 * B.log() / 15).mid()) % 1, seconds=round(time.time() - t, 1))

def hk_point(beta):
    """heat-kernel start: c_j = exp(-(j(j+2))/(2 beta))"""
    q = F(beta); p = int(32 * q) + 600; ctx.prec = p + 80; B = arb(q.numerator) / q.denominator
    J = int((2 * float(q) * p * 0.72) ** 0.5) + 30
    c = [(-arb(j * (j + 2)) / (2 * B)).exp() for j in range(J + 1)]
    # tail: sum_{j>J} (j+1)^2 e^{-j(j+2)/2B}; ratio of successive terms <= rho = 4 e^{-(2J+5)/2B}... checked < 1/2
    rho = arb(4) * (-arb(2 * J + 5) / (2 * B)).exp(); assert rho < arb("0.5")
    first = arb((J + 2) ** 2) * (-arb((J + 1) * (J + 3)) / (2 * B)).exp()
    s = init_coeffs(c, p, "su2", 2 * first)
    n, s = flow_sigma(s, 1e-12); r = basin(s, arb(0))
    if r is None: raise ArithmeticError
    return n, r - n * ln4(), s

def u1(beta, nmax=1500):
    q = F(beta); p = 9000; ctx.prec = p + 80; J = precision(float(q), "u1", p)[1]
    s = init_wilson(arb(q.numerator) / q.denominator, 0, p, J, 0, "u1"); n = 0; hist = {}
    while True:
        ctx.prec = max(200, s.p + 32); v, e = evals(s, arb(0)); c = (v[1] + arb(0, 1) * e / 2) / (v[0] + arb(0, 1) * e)
        if n in (0, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 1500): hist[n] = c.str(12)
        r = basin(s, arb(0))
        if r is not None and c < arb("1e-8"): return dict(beta=beta, n=n, status="reached basin", lnsigma=(r - n * ln4()).str(12), c1=hist)
        if n == nmax:   # sigma <= 4^-n (-log c1(n)) (Lemma 3)
            return dict(beta=beta, n=n, status="still on plateau", lnsigma_upper=((-c.log()).log() - n * ln4()).upper().str(10), c1=hist)
        s = step(s, 4); n += 1

if __name__ == "__main__":
    m = sys.argv[1]; out = []
    def save(x): out.append(x); print(x, flush=True); json.dump(out, open(os.path.join(OUT, m + ".json"), "w"), indent=1)
    if m == "su2":
        for b in ["1/2", "1", "2", "11/5", "23/10", "12/5", "5/2", "13/5", "3", "4", "6", "8", "10", "15", "20", "30", "40", "60", "80", "120", "160"]:
            t = time.time(); n, r, s = lnsigma_point(b); save(rec(b, n, r, t))
    if m in ("osc", "hk"):
        for b0 in (20, 40, 80):
            for k in range(9):
                b = F(b0) + F(k, 32); t = time.time(); n, r, s = (lnsigma_point if m == "osc" else hk_point)(b); save(rec(b, n, r, t))
    if m == "u1":
        for b in ["1/2", "3/5", "7/10", "3/4", "4/5", "17/20", "9/10", "1", "6/5", "3/2", "2"]: save(u1(b))
