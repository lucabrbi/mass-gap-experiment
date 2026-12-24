import sys, os, json, math, random
from fractions import Fraction as F
import numpy as np, pytest
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "src"))
from flint import arb, ctx
import mkball as mk, sigma as sg, mksu3 as s3, perturb
LST = 4 * math.log(4) / 3

def quad_su2(beta, J=60, N=400):
    """independent route: plain floating point, Gauss-type quadrature in theta instead of products of character series"""
    th = (np.arange(1, N)) * math.pi / N; w = 2 / N * np.sin(th) ** 2
    chi = np.array([np.sin((j + 1) * th) / np.sin(th) for j in range(J)]); d = np.arange(1, J + 1)
    f = np.exp(beta * (np.cos(th) - 1)); n = 0
    while True:
        F_ = chi @ (w * f) / d; c = F_ / F_[0]
        if n and c[1] < 1e-3: return n, c[1]
        g = f ** 4; F_ = chi @ (w * g) / d; c = (F_ / F_[0]) ** 4; f = (d * c) @ chi; n += 1
        if c[1] < 1e-3: return n, c[1]

@pytest.mark.parametrize("beta", ["1/2", "1", "2", "23/10"])
def test_su2_against_quadrature(beta):
    n, c = quad_su2(float(F(beta)))
    s = sg.init_wilson(arb(F(beta).numerator) / F(beta).denominator, 0, 700, 90, 0, "su2")
    for _ in range(n): s = mk.step(s, 4)
    v, e = sg.evals(s, arb(0)); assert abs(float((v[1] / 2 / v[0]).mid()) / c - 1) < 1e-3

def test_su3_against_quadrature():
    N = 48; a = 2 * math.pi * np.arange(N) / N; x, y = np.meshgrid(a, a, indexing="ij"); z = -x - y
    e = [np.exp(1j * t) for t in (x, y, z)]
    van = abs((e[0] - e[1]) * (e[1] - e[2]) * (e[0] - e[2])) ** 2 / 6 / N ** 2
    det = lambda l: sum(sg_ * e[p[0]] ** l[0] * e[p[1]] ** l[1] for sg_, p in
                        ((1, (0, 1)), (-1, (1, 0)), (-1, (0, 2)), (1, (1, 2)), (1, (2, 0)), (-1, (2, 1))))
    den = det((2, 1)); ok = abs(den) > 1e-9
    ks = [(p, q) for p in range(12) for q in range(12) if p + q < 12]
    chi = {k: np.where(ok, det((k[0] + k[1] + 2, k[1] + 1)) / np.where(ok, den, 1), 0) for k in ks}
    f = np.exp(1.0 / 3 * (e[0] + e[1] + e[2]).real)
    for _ in range(3):
        g = f ** 4; a_ = {k: (van * g * chi[k].conj()).sum().real / s3.dim(*k) for k in ks}
        c = {k: (v / a_[0, 0]) ** 4 for k, v in a_.items()}; f = sum(s3.dim(*k) * c[k] * chi[k] for k in ks).real
    s = s3.init("1", 700)
    for _ in range(3): s = s3.step(s)
    for k in ((1, 0), (1, 1), (2, 0)): assert abs(s.a[k] / s.a[0, 0] / s3.dim(*k) / c[k] - 1) < 1e-4 or c[k] < 1e-12

def test_precision_and_truncation_independence():
    ref = sg.lnsigma_point("5")[1]
    for kw in (dict(p=1100), dict(extra=700, dJ=60), dict(stop=1e-20)):
        assert ref.overlaps(sg.lnsigma_point("5", **kw)[1])

def test_error_ball_contains_truth():
    """deliberately bad truncation/precision must still contain the accurate value"""
    good = sg.init_wilson(arb(3), 0, 900, 120, 0, "su2"); bad = sg.init_wilson(arb(3), 0, 150, 34, 0, "su2")
    for _ in range(4): good, bad = mk.step(good, 4), mk.step(bad, 4)
    diff = 0
    for j in range(max(len(good.a), len(bad.a))):
        g = F(good.a[j][0], 2 ** good.p) if j < len(good.a) else 0; b = F(bad.a[j][0], 2 ** bad.p) if j < len(bad.a) else 0
        diff += (j + 1) * abs(g - b)
    assert 0 < diff <= F(bad.eps, 2 ** bad.p) + F(good.eps, 2 ** good.p)

def test_points_inside_window():
    W = json.load(open(HERE + "/results/window.json"))["cells"]
    for b in ("1/3", "7/5", "23/10", "61/10", "10"):
        r = float(sg.lnsigma_point(b)[1].mid())
        for c in W:
            if F(c["lo"]) <= F(b) <= F(c["hi"]): assert c["lnsigma"][0] <= r <= c["lnsigma"][1]

def test_window_covers():
    W = json.load(open(HERE + "/results/window.json"))["cells"]; pos = F(1, 2500)
    for c in W: assert F(c["lo"]) <= pos; pos = F(c["hi"])
    assert pos == 20

def test_basin_lemma_arithmetic():
    """worst-case inequalities used in Lemma 2, exact rationals at the largest allowed c"""
    c = F(1, 10 ** 4)
    S = 10 * c * c; X = 4 * c + S; T = 4 * S + 6 * X ** 2 + 4 * X ** 3 + X ** 4
    assert T ** 4 / 729 <= 10 * ((4 * c / (1 + T)) ** 4) ** 2 and 4 * max(T, T / (16 * c)) <= 40 * c
    S = c * c; X = 2 * c + S; T = 4 * S + 6 * X ** 2 + 4 * X ** 3 + X ** 4
    T2 = 4 * S + 6 * (2 * c * c + 4 * c * S + S * S) + 4 * X ** 3 + X ** 4
    assert (T2 / 2) ** 3 * T2 <= ((4 * c / (1 + T)) ** 4) ** 2 and 4 * max(T, T / (8 * c)) <= 40 * c
    r = F(1, 1000); c = r * r; S = r ** 3; X = 18 * c + S; T = 4 * S + 6 * X ** 2 + 4 * X ** 3 + X ** 4
    assert (T ** 4 / 6 ** 6) ** 2 <= ((4 * c / (1 + T)) ** 4) ** 3 and 4 * max(T, T / (36 * c)) <= r

def test_formal_weak_coupling():
    for L in (2, 4, 9): 
        v = F(1, 180 * L * (L + 1)); o = perturb.one_step(v, L); assert o[2, 4] == v and -2 * o[1, 2] == F(L - 1, 3 * L)
