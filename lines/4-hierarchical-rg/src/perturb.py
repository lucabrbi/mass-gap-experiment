"""FORMAL weak-coupling expansion of the SU(2) MK map in exact rational arithmetic (independent check of the closed forms
   A = (L-1)/(3L),  B = (L-1)/(9L(L+1)),  p = L ln L/(L^2-1);  L = lambda = b^2).
State: log c(n) = -y^2/2 + t^2 v y^4 + O(t^3), y = n sqrt t.  Brute-force: apply Hermite transforms term by term."""
from fractions import Fraction as F
def padd(a, b, s=1):
    r = dict(a)
    for k, v in b.items(): r[k] = r.get(k, 0) + s * v
    return {k: v for k, v in r.items() if v}
def pmul(a, b, T=2):   # keys (order in t, power)
    r = {}
    for (i, m), v in a.items():
        for (j, n), w in b.items():
            if i + j <= T: r[i + j, m + n] = r.get((i + j, m + n), 0) + v * w
    return {k: v for k, v in r.items() if v}
def plog(a):           # a = const + O(t); returns log(a/const at order t^0)
    c = a[0, 0]; x = {k: v / c for k, v in a.items() if k != (0, 0)}
    assert all(k[0] > 0 for k in x); return padd(x, pmul(x, x), F(-1, 2))
def pexp(x): return padd(padd({(0, 0): F(1)}, x), pmul(x, x), F(1, 2))
def he(n):             # Hermite He_n coefficients
    a, b = {0: F(1)}, {1: F(1)}
    if n == 0: return a
    for k in range(1, n):
        c = {i + 1: v for i, v in b.items()}
        for i, v in a.items(): c[i] = c.get(i, 0) - k * v
        a, b = b, c
    return b
def sine_transform_over_arg(q, var):
    """int y q(y) e^{-y^2/(2 var)} sin(xy) dy / x, up to a constant and the factor e^{-var x^2/2}; q even polynomial"""
    r = {}
    for (i, m), v in q.items():
        n = m + 1; sg = (-1) ** (m // 2)
        for k, h in he(n).items():      # y = sqrt(var) z, x' = sqrt(var) x
            e = F(m + k - 1, 2); assert e.denominator == 1
            r[i, k - 1] = r.get((i, k - 1), 0) + sg * v * h * var ** int(e)
    return {k: v for k, v in r.items() if v}
def one_step(v, L):
    f = plog(sine_transform_over_arg(pexp({(2, 4): v}), F(1)))          # log f + x^2/2 - log(theta/sin theta)
    f = padd(f, {(1, 2): F(1, 6), (2, 4): F(1, 180)})                    # log(theta/sin theta)
    g = {k: L * w for k, w in f.items()}                                # power L
    g = padd(g, {(1, 2): F(-1, 6), (2, 4): F(-1, 180)})                  # times sin(theta)/theta
    c = plog(sine_transform_over_arg(pexp(g), F(1, L)))                 # log c + y^2/(2L)
    c = {k: L * w for k, w in c.items()}                                # power L
    return {k: w for k, w in c.items() if k[1] > 0}
if __name__ == "__main__":
    import math
    for L in (2, 3, 4, 9, 16):
        v = F(L - 1, 180 * L * (L * L - 1)); out = one_step(v, L)
        al = -2 * out[1, 2]; ga = -2 * out.get((2, 2), F(0)); A, B = al, ga - al * al
        assert (1, 4) not in out and out[2, 4] == v, out                 # v is the fixed point
        assert A == F(L - 1, 3 * L) and B == F(L - 1, 9 * L * (L + 1))
        p = float(B / A ** 2) * math.log(L); assert abs(p - L * math.log(L) / (L * L - 1)) < 1e-14
        print("lambda", L, "A", A, "B", B, "v", v, "p", round(p, 6), "one-loop ratio MK/true", round(2 * math.pi ** 2 * (1 - 1 / L) / (11 * math.log(L)), 6))
