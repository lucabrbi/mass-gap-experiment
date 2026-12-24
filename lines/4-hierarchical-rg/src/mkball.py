"""Rigorous Migdal-Kadanoff flow for class functions on SU(2) or U(1).

f(theta; u) = sum_{j=0}^{J} a_j(u) chi_j(theta) + E,   ||E|| <= eps,   beta = beta0 + h u,  |u| <= 1
SU(2): chi_j has dimension d_j = j+1.   U(1): chi_0 = 1, chi_m = 2 cos(m theta), "dimension" d_m = 1.
Norm:  ||f|| = sum_j w_j sum_k |a_{j,k}|   (w_j = d_j for SU(2); w_0 = 1, w_m = 2 for U(1)).
This is a Banach algebra norm under pointwise multiplication and dominates the sup norm.
Coefficients and eps are INTEGERS in units of 2^-p.  After the arb initialisation all arithmetic is exact
integer arithmetic, with every truncation and rounding added (rounded up) to eps.
"""
from flint import fmpz_poly, arb, arb_poly, ctx, fmpz

def cdiv(a, b):  # ceil(a/b), b>0
    return -((-a) // b)

class State:
    __slots__ = ("a", "eps", "p", "K", "g")   # a: list over j of list over k
    def __init__(s, a, eps, p, K, g): s.a, s.eps, s.p, s.K, s.g = a, eps, p, K, g

def w(g, j): return j + 1 if g == "su2" else (1 if j == 0 else 2)
def d(g, j): return j + 1 if g == "su2" else 1
def norm(s): return sum(w(s.g, j) * sum(abs(x) for x in r) for j, r in enumerate(s.a))

def _pack(rows, S):
    v = [0] * (len(rows) * S)
    for i, r in enumerate(rows): v[i * S:i * S + len(r)] = r
    return fmpz_poly(v)

def _laurent(s):
    """rows of the symmetric Laurent polynomial, index i <-> z^(i-n)"""
    a = [list(r) for r in s.a]; n = len(a) - 1
    if s.g == "su2":
        for j in range(n - 2, -1, -1):
            b = a[j + 2]; r = a[j]
            for k in range(len(r)): r[k] += b[k]
    return a[:0:-1] + a, n

def mul(s, t):
    K, p, g = s.K, s.p, s.g; S = 2 * K + 1
    x, n = _laurent(s)
    if s is t: r = _pack(x, S); r = r * r; m = n
    else:
        y, m = _laurent(t); r = _pack(x, S) * _pack(y, S)
    c = [int(v) for v in r.coeffs()]; N = n + m
    c += [0] * ((2 * N + 1) * S - len(c)); c = c[N * S:]
    if g == "su2":
        L = len(c); q = 2 * S
        c = [c[i] - (c[i + q] if i + q < L else 0) for i in range(L)]
    ns, nt = norm(s), norm(t)
    # keep characters until the discarded tail is below the error that is there anyway
    lim = ns * t.eps + nt * s.eps + (1 << p); acc = 0; Jmax = N
    while Jmax > 8:
        q = w(g, Jmax) * sum(abs(v) for v in c[Jmax * S:(Jmax + 1) * S])
        if acc + q > lim: break
        acc += q; Jmax -= 1
    tail = 0; rows = []; rnd = 0
    for j in range(N + 1):
        r = c[j * S:(j + 1) * S]; wj = w(g, j)
        if j <= Jmax:
            rows.append([v >> p for v in r[:K + 1]]); rnd += wj * (K + 1)
            if K: tail += wj * sum(abs(v) for v in r[K + 1:])
        else: tail += wj * sum(abs(v) for v in r)
    e = cdiv(ns * t.eps + nt * s.eps + s.eps * t.eps + tail, 1 << p) + rnd
    return State(rows, e, p, K, g)

def _pmul(x, ex, nx, y, ey, ny, p, K):
    """product in l^1 power series algebra; returns coeffs, error, norm"""
    if K == 0:
        z = [(x[0] * y[0]) >> p]; t = 0
    else:
        c = [int(v) for v in (fmpz_poly(x) * fmpz_poly(y)).coeffs()]
        z = [v >> p for v in c[:K + 1]]; z += [0] * (K + 1 - len(z)); t = sum(abs(v) for v in c[K + 1:])
    return z, cdiv(nx * ey + ny * ex + ex * ey + t, 1 << p) + K + 1, sum(abs(v) for v in z)

def rescale(s):
    """multiply by a polynomial G(u) ~ 1/a_0(u).  Harmless: the flow is homogeneous, sigma depends on ratios only."""
    p, K = s.p, s.K
    if K == 0:
        G = [(1 << (2 * p)) // s.a[0][0]]
    else:
        P = arb_poly([arb(v) for v in s.a[0]]); old = ctx.prec; ctx.prec = p + 60
        inv = arb_poly([1]) ; P = P * (arb(1) / arb(2) ** p)
        q = 1; inv = arb_poly([1 / P[0]])
        while q < K + 1:
            q = min(2 * q, K + 1)
            inv = inv * (2 - P * inv); inv = arb_poly([inv[i] for i in range(q)])
        G = [int((inv[i] * arb(2) ** p).mid().floor().unique_fmpz()) for i in range(K + 1)]
        ctx.prec = old
    nG = sum(abs(v) for v in G); rows = []; e = 0
    for j, r in enumerate(s.a):
        z, ez, _ = _pmul(r, 0, sum(map(abs, r)), G, 0, nG, p, K)
        rows.append(z); e += w(s.g, j) * ez
    return State(rows, e + cdiv(s.eps * nG, 1 << p), p, K, s.g)

def decimate(s, lam):
    p, K, g = s.p, s.K, s.g; one = 1 << p
    c = [[v // d(g, j) for v in r] for j, r in enumerate(s.a)]
    nr = [sum(map(abs, r)) for r in c]
    M = max(nr) + s.eps + K + 1
    # input error: sum_j w_j d_j lam M^(lam-1) (eps_j/d_j), sum_j w_j eps_j <= eps  (rounding of c_j treated in the same way)
    e = cdiv(lam * M ** (lam - 1) * s.eps, one ** (lam - 1))
    rows = []
    for j, r in enumerate(c):
        res = None; b = (r, K + 1 if d(g, j) > 1 else 0, nr[j]); q = lam
        while q:
            if q & 1: res = b if res is None else _pmul(*res, *b, p, K)
            q >>= 1
            if q: b = _pmul(*b, *b, p, K)
        rows.append([v * d(g, j) for v in res[0]]); e += w(g, j) * d(g, j) * res[1]
    return State(rows, e, p, K, g)

def tidy(s, guard=24, pmin=420):
    """drop negligible characters, and lower the precision to match eps"""
    a = s.a; acc = 0; lim = max(s.eps, 1)
    while len(a) > 9:
        t = w(s.g, len(a) - 1) * sum(map(abs, a[-1]))
        if acc + t > lim: break
        acc += t; a.pop()
    s.eps += acc
    q = min(s.eps.bit_length() - guard, s.p - pmin)
    if q > 0:
        s.a = [[v >> q for v in r] for r in a]
        s.eps = cdiv(s.eps, 1 << q) + sum(w(s.g, j) for j in range(len(a))) * (s.K + 1); s.p -= q
    return s

def step(s, lam):
    r = None; b = s; q = lam
    while q:
        if q & 1: r = b if r is None else mul(r, b)
        q >>= 1
        if q: b = mul(b, b)
    r = rescale(r)
    r = decimate(r, lam)
    if r.eps >= 1 << r.p: raise ArithmeticError("error ball too large; increase precision")
    return tidy(r)

def init_wilson(beta0, h, p, J, K, g):
    """f = exp(beta cos theta)/exp(beta0+h).  All coefficients are positive, so the tail is exactly 1 - (computed norm)."""
    ctx.prec = p + 80
    b0, hh = arb(beta0), arb(h); sc = (-(b0 + hh)).exp(); two = arb(2) ** p
    n = J + 2 + K + 2
    row = [b0.bessel_i(arb(m)) * sc for m in range(n + 1)]
    cols = [row]
    for k in range(1, K + 1):
        r = cols[-1]; f = hh / (2 * k)
        cols.append([(r[abs(m - 1)] + r[m + 1]) * f for m in range(len(r) - 1)])
    a = []; tot = arb(0)
    for j in range(J + 1):
        z = [(c[j] - c[j + 2]) if g == "su2" else c[j] for c in cols]
        ints = [int((x * two).mid().floor().unique_fmpz()) for x in z]
        a.append(ints); tot += w(g, j) * sum(z, arb(0))
    # exact coeffs are positive; sup norm at theta=0,u=1 equals the full l1 norm = 1
    tail = (1 - tot).abs_upper() * two
    e = int(tail.ceil().unique_fmpz()) + sum(w(g, j) for j in range(J + 1)) * (K + 1) * 2
    return tidy(State(a, e, p, K, g))

def init_coeffs(cs, p, g, tail):
    """K=0 state from arb character coefficients c_j (already divided by d_j) and an arb bound for the norm tail"""
    two = arb(2) ** p; a = []; e = arb(0)
    for j, c in enumerate(cs):
        x = c * d(g, j) * two; v = int(x.mid().floor().unique_fmpz()); a.append([v]); e += w(g, j) * (x - v).abs_upper()
    e += tail * two
    return tidy(State(a, int(e.abs_upper().ceil().unique_fmpz()), p, 0, g))
