"""SU(2) Kogut-Susskind tools.  h = sum_e C_e - x sum_p chi_p,  C=j(j+1), chi=tr in spin 1/2.
H = (g^2/2) h + const,  x = 4/g^4.  Rigorous numbers use python-flint balls (arb)."""
import numpy as np
from flint import arb, arb_mat, ctx
ctx.prec = 100

def _dir(b, s):
    """float that is rigorously >= (s=1) or <= (s=-1) every point of the ball b"""
    f = float(b.mid())
    step = max(abs(f), 1e-300) * 2**-52
    while not (arb(f) >= b if s > 0 else arb(f) <= b):
        f += s * step; step *= 2
    return f
def lo(b): return _dir(b, -1)
def up(b): return _dir(b, +1)

# ---------- verified eigenvalues of a symmetric ball matrix ----------
def eig_enclose(A, k):
    """lowest k eigenvalues of every symmetric matrix inside A (nested list of arb), as (lower, upper) floats.
    A = V D V^T + R.  Ostrowski: eig(VDV^T)_i = theta_i d_i, |theta-1| <= ||V^T V - 1||;  Weyl for R."""
    n = len(A)
    F = np.array([[float(a.mid()) for a in r] for r in A])
    d, V = np.linalg.eigh(F)
    Am = arb_mat(A); Vm = arb_mat(V.tolist()); Vt = Vm.transpose()
    VD = arb_mat([[Vm[i, j] * arb(float(d[j])) for j in range(n)] for i in range(n)])
    R = Am - VD * Vt
    G = Vt * Vm
    r = sum((R[i, j]**2 for i in range(n) for j in range(n)), arb(0)).sqrt()
    t = sum(((G[i, j] - (1 if i == j else 0))**2 for i in range(n) for j in range(n)), arb(0)).sqrt()
    assert t < arb(0.5)
    out = []
    for i in range(k):
        e = abs(arb(float(d[i]))) * t + r
        out.append((lo(arb(float(d[i])) - e), up(arb(float(d[i])) + e)))
    return out

# ---------- one plaquette (class functions chi_n, n=2j) ----------
def one_plaq(x, q=arb(1), s=arb(0), cut=None, k=2, lower=True):
    """lowest eigenvalues of (1/q) n(n+2) - x chi + s chi_(spin 1).  q=1,s=0 is the one-plaquette h.
    lower=True: boundary penalty + tail bound -> rigorous lower bounds. lower=False: Rayleigh-Ritz upper."""
    x, q, s = arb(x), arb(q), arb(s)
    nv = 2 * x + 3 * abs(s)                       # norm of x chi - s chi_1
    if cut is None: cut = int(6 + 4 * float(up(q * nv + 1))**0.5)
    A = [[arb(0)] * cut for _ in range(cut)]
    for n in range(cut):
        A[n][n] = arb(n * (n + 2)) / q + (s if n >= 1 else 0)
        if n + 1 < cut: A[n][n + 1] = A[n + 1][n] = -x
        if n + 2 < cut: A[n][n + 2] = A[n + 2][n] = s
    if lower:
        for n in range(max(cut - 2, 0), cut): A[n][n] -= nv
    ev = eig_enclose(A, k)
    if lower:
        tail = lo(arb(cut * (cut + 2)) / q - 2 * nv)
        assert all(tail > e[1] for e in ev), "raise cutoff"
        return [e[0] for e in ev]
    return [e[1] for e in ev]

# ---------- two plaquettes sharing a link (7 links): |n1,n2,n>, n_i on 3 links each ----------
def theta_basis(cut4):   # cut4: keep 4*c <= cut4
    f = lambda n: n * (n + 2)
    B = []
    m = int((cut4 / 3)**.5) + 2
    for a in range(m):
        for b in range(m):
            for n in range(abs(a - b), a + b + 1, 2):
                if 3 * f(a) + 3 * f(b) + f(n) <= cut4: B.append((a, b, n))
    return B
def sixj2(a, n, b, a2, n2):
    """{a/2 n/2 b/2 ; n2/2 a2/2 1/2}^2 exactly, for |a2-a|=|n2-n|=1 (returns numerator, denominator)"""
    # both raised / both lowered / opposite, from the standard spin-1/2 table; s = a+n+b in half units
    if a2 < a and n2 > n: return sixj2(n, a, b, n2, a2)
    if a2 < a: a, a2, n, n2 = a2, a, n2, n        # both lowered -> both raised by symmetry
    if n2 > n:   # both raised:  (s1+2)(s1-b+1)/( (2a+1)(2a+2)(2n+1)(2n+2) ), spins
        S = (a + n + b) // 2; return (S + 2) * (S - b + 1), (a + 1) * (a + 2) * (n + 1) * (n + 2)
    S = (a + n + b) // 2                          # a raised, n lowered
    return (S - a) * (S - n + 1), (a + 1) * (a + 2) * n * (n + 1)
def chi_elem(a, n, b, a2, n2):
    """<a2,n2|chi_p|a,n> at fixed neighbour b, orthonormal spin networks"""
    p, r = sixj2(a, n, b, a2, n2)
    return arb((a + 1) * (a2 + 1) * (n + 1) * (n2 + 1)).sqrt() * arb(p) / arb(r)
def theta_chi(B):
    ix = {s: i for i, s in enumerate(B)}; N = len(B)
    out = [[], []]
    for (a, b, n), i in ix.items():
        for da in (1, -1):
            for dn in (1, -1):
                t = (a + da, b, n + dn)
                if t in ix: out[0].append((ix[t], i, chi_elem(a, n, b, a + da, n + dn)))
                t = (a, b + da, n + dn)
                if t in ix: out[1].append((ix[t], i, chi_elem(b, n, a, b + da, n + dn)))
    return out
def theta_sector(B, x, cut4, sym):
    """swap-(anti)symmetric block; lower: boundary penalty 4x on states coupled outside. Returns (Ritz matrix, lower matrix)"""
    x = arb(x); S = set(B)
    f = lambda n: n * (n + 2)
    if sym > 0: R = [s for s in B if s[0] >= s[1]]
    else:       R = [s for s in B if s[0] > s[1]]
    ix = {s: i for i, s in enumerate(R)}; N = len(R)
    A = [[arb(0)] * N for _ in range(N)]; pen = []
    r2 = arb(2).sqrt()
    for s, i in ix.items():
        a, b, n = s
        A[i][i] = arb(3 * f(a) + 3 * f(b) + f(n)) / 4
        cs = r2 / 2 if a != b else arb(1)         # state = cs*(|abn>+-|ban>) (or |aan>)
        bd = False
        src = [(s, arb(1))] + ([((b, a, n), arb(sym))] if a != b else [])
        for (c, d, m), w in src:
            for da in (1, -1):
                for dn in (1, -1):
                    for which in (0, 1):
                        t = (c + da, d, m + dn) if which == 0 else (c, d + da, m + dn)
                        if min(t) < 0 or not (abs(t[0] - t[1]) <= t[2] <= t[0] + t[1]): continue
                        if t not in S: bd = True; continue
                        el = chi_elem(c, m, d, t[0], t[2]) if which == 0 else chi_elem(d, m, c, t[1], t[2])
                        if t in ix:               # component on |t>, t0>=t1
                            j = ix[t]; ct = r2 / 2 if t[0] != t[1] else arb(1)
                            # <T|chi|s>: |T>=ct(|t>+-|t'>); by symmetry both parts equal
                            A[j][i] -= x * el * w * cs * ct * (2 if t[0] != t[1] else 1)
        if bd: pen.append(i)
    L = [r[:] for r in A]
    for i in pen: L[i][i] -= 4 * x
    return A, L
def two_plaq(x, extra=60):
    """rigorous [lower,upper] for the two lowest eigenvalues of the 7-link system (both swap sectors)"""
    cut4 = int(4 * (4 * x + 14 * x**0.5 + 12)) + extra
    B = theta_basis(cut4)
    los, ups = [], []
    for sym in (1, -1):
        A, L = theta_sector(B, x, cut4, sym)
        ups += [e[1] for e in eig_enclose(A, 2)]; los += [e[0] for e in eig_enclose(L, 2)]
    los.sort(); ups.sort()
    tail = lo((arb(cut4) + 1) / 4 - 8 * arb(x))
    assert tail > ups[1], ("raise cutoff", tail, ups[1])
    return [(los[i], ups[i]) for i in range(2)], len(B)
