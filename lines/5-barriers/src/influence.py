"""Single-link influence coefficient c_G(beta) (NUMERICAL, floating point quadrature).

U(1):  weight exp(beta Re z s);  SU(2) = unit quaternions: weight exp(beta <q, s>), beta = 4/g^2.
s = sigma + f: sigma = sum of the 5 staples that stay (any vector of length <= 5), f = the staple that moves.
c_G = sup TV(law(sigma+f), law(sigma+f')).  On S^3 the pair (s, s') spans a plane and the marginal of
Haar measure on two coordinates is uniform on the unit disc, so both cases are planar integrals.
"""
import json, os
import numpy as np
from scipy.special import iv, modstruve
from scipy.optimize import brentq, minimize

HERE = os.path.dirname(os.path.abspath(__file__))
BETA_C_U1 = 1.0111331          # Monte Carlo value, hep-lat/0210010 (NOT a rigorous input)

_t = (np.arange(720) + 0.5) * 2 * np.pi / 720
CIRC = (np.cos(_t), np.sin(_t), np.full(720, 1 / 720))
_x, _w = np.polynomial.legendre.leggauss(40)
_r = np.sqrt((_x + 1) / 2)     # area-uniform radius
_T = (np.arange(240) + 0.5) * 2 * np.pi / 240
DISC = (np.outer(_r, np.cos(_T)).ravel(), np.outer(_r, np.sin(_T)).ravel(),
        np.repeat(_w / 2, 240) / 240)
PTS = {"U1": CIRC, "SU2": DISC}


def tv(group, beta, a, b):
    x, y, w = PTS[group]
    p = np.exp(beta * (a[0] * x + a[1] * y)) * w
    q = np.exp(beta * (b[0] * x + b[1] * y)) * w
    return 0.5 * np.abs(p / p.sum() - q / q.sum()).sum()


def antipodal(group, beta):
    """TV between s = 1 and s' = -1, closed form."""
    return float(modstruve(0, beta) / iv(0, beta) if group == "U1" else modstruve(1, beta) / iv(1, beta))


def sup_tv(group, beta, n=13):
    """Grid search plus local refinement, sigma in the plane of f and f' (a restriction only for SU(2))."""
    def neg(v):
        r = 5 * np.sin(v[0]) ** 2
        f, g = (np.cos(v[1]), np.sin(v[1])), (np.cos(v[2]), np.sin(v[2]))
        return -tv(group, beta, (r + f[0], f[1]), (r + g[0], g[1]))
    grid = [(neg((p, a, b)), p, a, b) for p in np.linspace(0, np.pi / 2, n)
            for a in np.linspace(0, np.pi, n) for b in np.linspace(-np.pi, np.pi, 2 * n - 1)]
    best = 0
    for g in sorted(grid)[:3]:
        best = max(best, -minimize(neg, g[1:], method="Nelder-Mead", options={"xatol": 1e-5, "fatol": 1e-9}).fun)
    return best


def beta_star(level):
    """beta at which the SU(2) antipodal lower bound reaches `level`: every sound criterion rejects from here on."""
    return brentq(lambda b: antipodal("SU2", b) - level, 1e-3, 50)


if __name__ == "__main__":
    out = {"sup": {}}
    for b in (0.13103077, 0.5, 1.0, BETA_C_U1, 1.5, 2.3, 5.0):
        out["sup"][b] = {g: {"sup": sup_tv(g, b), "antipodal": antipodal(g, b)} for g in PTS}
        print(b, out["sup"][b])
    lev = out["sup"][BETA_C_U1]["U1"]["sup"]
    out["level_c_U1_at_beta_c"] = lev
    out["beta_star_SU2"] = beta_star(lev)
    # the rigorous statement needs a proved beta_0 for U(1); show how beta* depends on it
    out["beta_star_vs_beta0"] = {b0: beta_star(sup_tv("U1", b0)) for b0 in (1.0111331, 2, 5, 10)}
    print({k: v for k, v in out.items() if k != "sup"})
    json.dump(out, open(os.path.join(HERE, "../results/influence.json"), "w"), indent=1)
