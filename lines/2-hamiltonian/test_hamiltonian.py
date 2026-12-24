import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, 'src'))
from core import *
from bounds import *

def test_mathieu():
    # -y'' - 2x cos(s) y: with s=2v, Mathieu a = 4(E+1), q = -4x (odd, pi-periodic -> b_{2k})
    from scipy.special import mathieu_b
    for x in (0.1, 1.0, 7.0):
        l = one_plaq(x); u = one_plaq(x, lower=False)
        for k in (0, 1):
            E = mathieu_b(2 * k + 2, 4 * x) / 4 - 1
            assert l[k] - 1e-9 < E < u[k] + 1e-9 and u[k] - l[k] < 1e-8

def test_enclosure_stable_under_bigger_cutoff():
    a, _ = two_plaq(3.0); b, _ = two_plaq(3.0, extra=200)
    for k in (0, 1): assert max(a[k][0], b[k][0]) <= min(a[k][1], b[k][1])

def test_two_plaquette_by_group_integration():
    # independent check of matrix elements: Haar moments of tr A, tr B, tr AB^-1 give <chi^2>, <chi1 chi2 chi_shared..>
    rng = np.random.default_rng(1)
    v = rng.normal(size=(2, 400000, 4)); v /= np.linalg.norm(v, axis=2, keepdims=True)
    a, b = 2 * v[0, :, 0], 2 * v[1, :, 0]; w = 2 * (v[0] * v[1]).sum(1)      # tr A, tr B, tr(A B^-1)
    # chi1*chi2 = 1/2 w + rest;  the |1,1,0> state is w, so <110|chi1|010> * <010|chi2|000>
    val = float((chi_elem(0, 1, 1, 1, 0) * chi_elem(0, 0, 0, 1, 1)).mid())
    assert abs(val - np.mean(w * a * b)) < 0.01 and abs(val - 0.5) < 1e-12

def test_channel_probability_lemma():
    # norm of spin network = prod sqrt(d); chi_p has norm 4. Lemma: channel n2 on the
    # shared link carries at most the fraction d_n2/(2 d_n); equality for two different plaquettes (norms 4 and 12 used in A2)
    nm = lambda a, b, n: ((a + 1)**3 * (b + 1)**3 * (n + 1))**0.5
    for a in range(6):
        for b in range(6):
            for n in range(abs(a - b), a + b + 1, 2):
                for n2 in (n - 1, n + 1):
                    if n2 < 0: continue
                    s = sum(float(chi_elem(a, n, b, a2, n2).mid()) * nm(a2, b, n2)
                            for a2 in (a - 1, a + 1) if a2 >= 0 and abs(a2 - b) <= n2 <= a2 + b)
                    cap = 4 * nm(a, b, n) * (n2 + 1) / (2 * (n + 1))
                    assert s <= cap * (1 + 1e-9)
                    if (a, b, n) == (0, 1, 1): assert abs(s - cap) < 1e-9 and abs(cap - (4 if n2 == 0 else 12)) < 1e-9

def test_u_is_the_supremum():
    for K in range(1, 30):
        k = K / 2
        def ratio(J):
            j = J / 2; Ls = np.arange(abs(J - K), J + K + 1, 2) / 2
            p = (2 * Ls + 1) / ((2 * j + 1) * (2 * k + 1)); assert abs(p.sum() - 1) < 1e-12
            return (abs(j * (j + 1) + k * (k + 1) - Ls * (Ls + 1)) / 2 * p).sum() / (j * (j + 1))
        u = 4 / 3 * k * (k + 1) / (2 * k + 1)
        assert abs(max(ratio(J) for J in range(1, 80)) - u) < 1e-12

def test_fixed_point_q1():
    # one plaquette: solve C phi = x chi + Gamma(phi,phi) on class functions, compare its norm with the proof's bound
    M = 24; c = np.array([n * (n + 2.0) for n in range(M)])
    w = np.array([0 if n == 0 else 4 / 3 * (n / 2) * (n / 2 + 1) / (n + 1) * (n + 1)**2 for n in range(M)])
    for x in (0.05, 0.12, 0.18):
        F = np.zeros(M); F[1] = x
        for _ in range(200):
            ph = np.divide(F, c, out=np.zeros(M), where=c > 0); G = np.zeros(M); G[1] = x
            for a in range(1, M):
                for b in range(1, M):
                    for l in range(abs(a - b), a + b + 1, 2):
                        if 0 < l < M: G[l] += .5 * (c[a] + c[b] - c[l]) * ph[a] * ph[b]
            F = G
        n = (w * abs(F)).sum(); bound = .75 * (1 - (1 - 16 * x / 3)**.5)
        assert n <= bound
        # energy: constant term gives -E0
        ph = np.divide(F, c, out=np.zeros(M), where=c > 0)
        assert abs(-(c * ph**2).sum() - one_plaq(x)[0]) < 1e-9

def test_uniform_bounds_against_certified_gaps():
    for x in (0.01, 0.05, 0.09):
        g1 = one_plaq(x)[1] - one_plaq(x, lower=False)[0]; g2 = two_plaq(x)[0]; g2 = g2[1][0] - g2[0][1]
        assert up(thmA(x, 1)) <= g1 and up(thmA2(x, 1)) <= g1 and up(thmA(x, 2)) <= g2 and up(thmA2(x, 2)) <= g2

def test_thmC():
    for x in np.geomspace(1e-3, 1e5, 60):
        t = thmC(float(x)); assert up(t) >= 4 * x**.5 - 7.6875
        if x < 1e3: assert lo(t) <= one_plaq(float(x), lower=False)[1] - one_plaq(float(x))[0]

def test_su3_one_plaquette():
    S = [(p, q) for p in range(14) for q in range(14) if p + q < 14]; ix = {s: i for i, s in enumerate(S)}
    T = np.zeros((len(S),) * 2)
    for (p, q), i in ix.items():
        for t in ((p + 1, q), (p - 1, q + 1), (p, q - 1)):
            if t in ix: T[ix[t], i] = 1
    C = np.diag([4 * (p * p + q * q + p * q + 3 * p + 3 * q) / 3 for p, q in S])
    for x in (0.02, 0.1, 0.2):
        e = np.linalg.eigvalsh(C - x * (T + T.T) / 2)
        assert lo(thmA_suN(x, 1, 3)[0]) <= e[1] - e[0]

def test_covers_have_no_holes():
    for f in ('one_plaquette', 'two_plaquettes'):
        c = json.load(open(os.path.join(HERE, 'results', f + '.json')))['cover']
        assert c[0][0] == 0 and all(a[1] == b[0] for a, b in zip(c, c[1:])) and all(0 < r[2] <= r[3] for r in c)
