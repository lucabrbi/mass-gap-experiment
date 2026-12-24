"""CERTIFIED MK flow (lambda=4) for SU(3), single beta, integer arithmetic with one norm error ball.
f = sum a_{pq} chi_{pq},  norm = sum d_{pq}|a_{pq}|.  Wilson weight exp((beta/3) Re tr U).
usage: mksu3.py beta1 beta2 ...  -> results/su3_points.json"""
import sys, os, json, time, math
from fractions import Fraction as F
import numpy as np
from flint import arb, ctx, fmpz_poly
from mkball import cdiv

def dim(p, q): return (p + 1) * (q + 1) * (p + q + 2) // 2
WEYL = [(1, lambda a, b: (a, b)), (-1, lambda a, b: (-a, a + b)), (-1, lambda a, b: (a + b, -b)),
        (1, lambda a, b: (b, -a - b)), (1, lambda a, b: (-a - b, a)), (-1, lambda a, b: (-b, -a))]

class S3:
    def __init__(s, a, eps, p): s.a, s.eps, s.p = a, eps, p     # a: dict (p,q)->int
    @property
    def J(s): return max(p + q for p, q in s.a)
def norm(s): return sum(dim(*k) * abs(v) for k, v in s.a.items())

def numerator(s, R):
    """antisymmetric numerator f*Delta as a (2R+1)^2 object array, index weight+R"""
    A = np.zeros((2 * R + 1, 2 * R + 1), dtype=object)
    for (p, q), v in s.a.items():
        for sg, wf in WEYL:
            x, y = wf(p + 1, q + 1); A[x + R, y + R] += sg * v
    return A

def divide(A):
    """A / (e^rho (1-e^-a1)(1-e^-a2)(1-e^-a3)); exact"""
    n = A.shape[0]; g = A.copy()
    for i in range(n - 2, -1, -1): g[i, :-1] += g[i + 1, 1:]          # a3=(1,1):  g(w)=B(w)+g(w+a)
    for i in range(n - 3, -1, -1): g[i, 1:] += g[i + 2, :-1]          # a1=(2,-1)
    for j in range(n - 3, -1, -1): g[1:, j] += g[:-1, j + 2]          # a2=(-1,2)
    return g      # shifted by rho: g[w+rho] is the coefficient of e^w

def mul(s, t):
    p = s.p; J1, J2 = s.J, t.J; R1, R2 = J1 + 2, J2 + 2
    A = numerator(s, R1); f = divide(numerator(t, R2))
    side = 2 * (R1 + R2) + 1
    def pack(M):
        n = M.shape[0]; v = [0] * (n * side)
        for i in range(n): v[i * side:i * side + n] = [int(x) for x in M[i]]
        return fmpz_poly(v)
    c = [int(x) for x in (pack(A) * pack(f)).coeffs()]; c += [0] * (side * side - len(c))
    # A index: w+R1 ; f index: w+rho+R2 ; numerator of the product at (p+1,q+1) sits at p+1+R1+1+R2
    o = R1 + R2 + 2; N = J1 + J2; r = {}
    for P in range(N + 1):
        for Q in range(N + 1 - P): 
            v = c[(P + o) * side + Q + o] if P + o < side and Q + o < side else 0
            if v: r[P, Q] = v
    ns, nt = norm(s), norm(t); base = ns * t.eps + nt * s.eps + s.eps * t.eps
    lim = base + (1 << p); acc = 0; shell = {}
    for k, v in r.items(): shell[sum(k)] = shell.get(sum(k), 0) + dim(*k) * abs(v)
    top = N
    while top > 6 and acc + shell.get(top, 0) <= lim: acc += shell.get(top, 0); top -= 1
    out = {k: v >> p for k, v in r.items() if sum(k) <= top}
    return S3(out, cdiv(base + acc, 1 << p) + sum(dim(*k) for k in out), p)

def tidy(s, guard=24, pmin=420):
    sh = {}; acc = 0
    for k, v in s.a.items(): sh[sum(k)] = sh.get(sum(k), 0) + dim(*k) * abs(v)
    top = s.J
    while top > 6 and acc + sh.get(top, 0) <= max(1, s.eps): acc += sh.get(top, 0); top -= 1
    s.a = {k: v for k, v in s.a.items() if sum(k) <= top}; s.eps += acc
    q = min(s.eps.bit_length() - guard, s.p - pmin)
    if q > 0:
        s.a = {k: v >> q for k, v in s.a.items()}; s.eps = cdiv(s.eps, 1 << q) + sum(dim(*k) for k in s.a); s.p -= q
    return s

def step(s):
    x = mul(s, s); x = mul(x, x); p = x.p; one = 1 << p
    G = (1 << (2 * p)) // x.a[0, 0]
    a = {k: (v * G) >> p for k, v in x.a.items()}; e = cdiv(x.eps * G, one) + sum(dim(*k) for k in a)
    c = {k: v // dim(*k) for k, v in a.items()}; M = max(abs(v) for v in c.values()) + e + 1
    en = cdiv(4 * M ** 3 * e, one ** 3) + sum(dim(*k) ** 2 for k in c) * (cdiv(4 * M ** 3, one ** 3) + 1)
    out = {k: ((v ** 4) >> (3 * p)) * dim(*k) for k, v in c.items()}
    if en >= one: raise ArithmeticError("error too large")
    return tidy(S3({k: v for k, v in out.items() if v}, en, p))

def init(beta, p):
    """exp((beta/6)(chi_3+chi_3bar)) = (exp(x/2^m))^(2^m), Taylor series plus squaring"""
    m = max(0, math.ceil(math.log2(float(beta) + 1))) + 6; q = F(beta) / 6 / 2 ** m; one = 1 << p
    X = {(1, 0): int(q * one), (0, 1): int(q * one)}; x = S3(X, 6, p)
    term = S3({(0, 0): one}, 0, p); tot = {(0, 0): one}; eps = 0; k = 0; nx = float(q) * 6
    while True:
        k += 1; t = mul(term, x); term = S3({i: v // k for i, v in t.a.items() if v // k}, cdiv(t.eps, k) + sum(dim(*i) for i in t.a), p)
        for i, v in term.a.items(): tot[i] = tot.get(i, 0) + v
        eps += term.eps
        if norm(term) + term.eps < 2 ** 12 or len(term.a) <= 1: break
    eps += 2 * (norm(term) + term.eps) + 2      # remaining tail: ratio of successive terms <= 1/2 since ||x|| <= 1/64
    s = S3(tot, eps, p); nrm = 0
    for _ in range(m):
        s = mul(s, s); G = (1 << (2 * p)) // s.a[0, 0]
        s = S3({k: (v * G) >> p for k, v in s.a.items()}, cdiv(s.eps * G, one) + sum(dim(*k) for k in s.a), p)
    return tidy(s)

def lnsigma(beta, extra=0, stop=1e-9):
    p = int(60 * float(F(beta))) + 700 + extra; s = init(beta, p); n = 0
    while True:
        ctx.prec = max(128, s.p + 32); sc = arb(2) ** (-s.p); E = arb(s.eps) * sc; ball = arb(0, 1) * E
        a0 = arb(s.a[0, 0]) * sc + ball; c = (arb(s.a.get((1, 0), 0)) * sc + ball / 3) / 3 / a0
        if c < arb(stop): break
        s = step(s); n += 1
    S = (sum((dim(*k) * abs(v) for k, v in s.a.items() if k not in ((0, 0), (1, 0), (0, 1))), 0) * sc + E) / a0
    # Lemma 2 (SU(3)): c<=1e-6 and S<=c^1.5  =>  |log c' - 4 log(4c)| <= sqrt(c), and the hypotheses persist
    if not (c > 0 and c < arb("1e-6") and S < c * c.sqrt()): raise ArithmeticError("basin hypotheses fail")
    x = -c.log() - 4 * arb(4).log() / 3 + arb(0, 1) * c.sqrt().abs_upper() / 2
    return n, x.log() - n * arb(4).log(), s

if __name__ == "__main__":
    out = []
    for b in sys.argv[1:]:
        t = time.time(); n, r, s = lnsigma(b); q = F(b)
        A = F(9, 16); pw = arb(4) * arb(4).log() / 15; B = arb(q.numerator) / q.denominator
        R = r + B * arb(4).log() / (arb(9) / 16) - pw * B.log()
        out.append(dict(beta=b, n=n, lnsigma=[r.lower().str(20, radius=False), r.upper().str(20, radius=False)], mid=r.str(18), R=R.str(12), seconds=round(time.time() - t, 1)))
        print(out[-1], flush=True)
        json.dump(out, open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "su3_points.json"), "w"), indent=1)
