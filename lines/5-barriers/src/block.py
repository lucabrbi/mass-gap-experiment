"""Checks for Theorem B/C: constants, slice inequalities on random nonabelian fields, exact d=2 comparison."""
import json, os
import numpy as np
from scipy.special import ive
from math import pi, sin, cos, log, comb
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
KAPPA = cos(0.5)
THETA = pi / 2


def excess(M):
    """Per-slice excess action forced by a wrong central holonomy: (boundary 1, boundary flux)."""
    phi = THETA / M ** 2
    g = lambda t: 2 * sin(t / 2) ** 2
    return M * M / 4 * g(phi / 2), M * M * (g(phi / 2) / 4 + 0.75 * g(7 * phi / 6) - g(phi))


def E0(M, d=4):
    return (M // 2 + 1) ** (d - 2) / 2 * min(excess(M))


def log_fail(M, beta, d=4):
    """Rigorous upper bound for log P(wrong central observable), beta >= 1."""
    P = comb(d, 2) * (M + 1) ** (d - 2) * M ** 2
    n = d * M * (M + 1) ** (d - 1)            # over-counts the free links
    return -beta * E0(M, d) + 8 * P + n * (1.5 * log(beta) + 1.9)


def beta_needed(M, d=4, target=log(0.25)):
    return brentq(lambda b: log_fail(M, b, d) - target, 100 * M ** 4, 1e9 * M ** 4)


# --- quaternions -----------------------------------------------------------
def mul(p, q):
    a, b, c, d = np.moveaxis(p, -1, 0); e, f, g, h = np.moveaxis(q, -1, 0)
    return np.stack([a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g, a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e], -1)


def inv(p):
    return p * np.array([1., -1, -1, -1])


def dist(p):
    return np.arccos(np.clip(p[..., 0], -1, 1))


def slice_data(U1, U2, M):
    """Plaquette distances, outer and inner loop distance for one (M+1)x(M+1) slice."""
    pl = mul(mul(U1[:M, :M], U2[1:M+1, :M]), mul(inv(U1[:M, 1:M+1]), inv(U2[:M, :M])))
    def loop(a, b):
        h = np.array([1., 0, 0, 0])
        for i in range(a, b): h = mul(h, U1[i, a])
        for i in range(a, b): h = mul(h, U2[b, i])
        for i in reversed(range(a, b)): h = mul(h, inv(U1[i, b]))
        for i in reversed(range(a, b)): h = mul(h, inv(U2[a, i]))
        return dist(h)
    t = dist(pl); m = M // 4
    return t, t[m:M-m, m:M-m].sum(), loop(0, M), loop(m, M - m)


def random_slice(M, eps, rng):
    """Gauge-rotated flux background with noise of size eps."""
    phi = THETA / M ** 2
    x = np.arange(M + 1)
    U1 = np.zeros((M + 1, M + 1, 4)); U1[..., 0] = 1
    U2 = np.zeros_like(U1); U2[..., 0] = np.cos(phi * x)[:, None]; U2[..., 3] = np.sin(phi * x)[:, None]
    def noise():
        v = np.concatenate([np.ones((M + 1, M + 1, 1)), eps * rng.normal(size=(M + 1, M + 1, 3))], -1)
        return v / np.linalg.norm(v, axis=-1, keepdims=True)
    return mul(U1, noise()), mul(U2, noise())


# --- exact d = 2 -----------------------------------------------------------
def tv_2d(M, beta, nt=2000, nmax=400):
    """Exact (up to quadrature) TV of the class angle of the central loop, d=2, trivial vs flux boundary."""
    n = np.arange(1, nmax + 1)
    r = ive(n, beta) / ive(1, beta)
    t = (np.arange(nt) + 0.5) * pi / nt
    chi = np.sin(np.outer(n, t)) / np.sin(t)
    a, b = M * M // 4, 3 * M * M // 4
    dens = []
    for chih in (n * 1.0, np.sin(n * THETA) / sin(THETA)):
        p = 2 / pi * np.sin(t) ** 2 * ((n * r ** a) @ chi) * ((r ** b * chih) @ chi) * pi / nt
        Z = (n * r ** (a + b) * chih).sum()
        dens.append(p / Z)
    assert all(abs(p.sum() - 1) < 1e-6 and p.min() > -1e-6 for p in dens), "precision lost"
    return 0.5 * np.abs(dens[0] - dens[1]).sum()


if __name__ == "__main__":
    out = {}
    print("M  M^2*excess(A) M^2*excess(B)  beta needed (d=4) for J >= 1/2, and /(M^4 (1+log b))")
    for M in (4, 8, 16, 32, 64):
        a, b = excess(M); bn = beta_needed(M)
        out[f"M{M}"] = [a * M * M, b * M * M, bn, bn / (M ** 4 * (1 + log(bn)))]
        print(M, *out[f"M{M}"])
    print("exact d=2: beta with TV = 1/2, and beta/M^2")
    for M in (4, 8, 12, 16, 24):
        b = brentq(lambda x: tv_2d(M, x) - 0.5, 0.3 * M * M, 12 * M * M, xtol=1e-6)
        out[f"d2_M{M}"] = [b, b / M ** 2]; print(M, b, b / M ** 2)
    json.dump(out, open(os.path.join(HERE, "../results/block.json"), "w"), indent=1)
