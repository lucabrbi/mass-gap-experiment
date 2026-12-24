"""Validation of lgt.c against exact results, published values and two independent algorithms."""
import json, os
import numpy as np
from scipy.special import iv
from common import *

def exact2d_su2(b, A, Th):          # mean s_p on a disc of A plaquettes with boundary holonomy exp(i Th sigma3)
    def lnZ(b):
        j = np.arange(1, 60)        # dimension
        chi = np.where(abs(np.sin(Th)) < 1e-9, j * np.sign(np.cos(Th)) ** (j - 1), np.sin(j * Th) / (np.sin(Th) if abs(np.sin(Th)) > 1e-9 else 1))
        return A * np.log(2 * iv(1, b) / b) - A * b + np.log(np.sum(j * chi * (iv(j, b) / iv(1, b)) ** A))
    h = 1e-4
    return -(lnZ(b + h) - lnZ(b - h)) / (2 * h) / A

def exact2d_u1(b, A, Th):
    n = np.arange(-60, 61)
    lnZ = lambda b: -A * b + np.log(np.sum(np.cos(n * Th) * (iv(n, b)) ** A))
    h = 1e-4
    return -(lnZ(b + h) - lnZ(b - h)) / (2 * h) / A

def tiny_reweight(beta, theta, n=1500000, seed=3):
    """4D box with 2 cells per side: 1 interior site, 8 live links, 24 live plaquettes.
    Plain Haar Monte Carlo with reweighting, written independently of the C code (2x2 complex matrices)."""
    rng = np.random.default_rng(seed); num = []; den = []
    s3 = lambda t: np.diag([np.exp(1j * t), np.exp(-1j * t)])
    def fr(c, m):
        return s3(theta * (c[0] - 1)) if m == 1 else s3(theta * (c[2] - 1)) if m == 3 else np.eye(2, dtype=complex)
    for _ in range(10):
        k = n // 10
        q = rng.normal(size=(8, k, 4)); q /= np.linalg.norm(q, axis=-1, keepdims=True)
        M = np.empty((8, k, 2, 2), complex)
        M[..., 0, 0] = q[..., 0] + 1j * q[..., 3]; M[..., 1, 1] = q[..., 0] - 1j * q[..., 3]
        M[..., 0, 1] = q[..., 2] + 1j * q[..., 1]; M[..., 1, 0] = -q[..., 2] + 1j * q[..., 1]
        # links leaving the centre site o=(1,1,1,1): M[m] = U_m(o), M[4+m] = U_m(o - m)
        dag = lambda X: np.conj(np.swapaxes(X, -1, -2))
        tot = 0
        for m in range(4):
            for v in range(m + 1, 4):
                for a in (0, -1):
                    for b in (0, -1):
                        x = [1, 1, 1, 1]; x[m] += a; x[v] += b
                        def U(c, d):
                            if list(c) == [1, 1, 1, 1]: return M[d]
                            e = list(c); e[d] += 1
                            if e == [1, 1, 1, 1]: return M[4 + d]
                            return np.broadcast_to(fr(c, d), (k, 2, 2))
                        xm = list(x); xm[m] += 1; xv = list(x); xv[v] += 1
                        P = U(x, m) @ U(xm, v) @ dag(U(xv, m)) @ dag(U(x, v))
                        tot = tot + 1 - 0.5 * np.trace(P, axis1=-2, axis2=-1).real
        w = np.exp(-beta * (tot - 12)); num.append((w * tot / 24).mean()); den.append(w.mean())
    num, den = np.array(num), np.array(den); f = num.sum() / den.sum()
    jk = (num.sum() - num) / (den.sum() - den)
    return f, np.sqrt(9 / 10 * ((jk - jk.mean()) ** 2).sum())

def main():
    build(); T = []
    J = []
    def add(name, ref, referr, src, sel="all", **kw):
        J.append(kw); T.append(dict(name=name, ref=ref, ref_err=referr, source=src, sel=sel))
    for g in (0, 1):
        ex = exact2d_u1 if g else exact2d_su2
        for b, th in ((2.3, 0.), (2.3, 0.35), (1.1, 0.5)):
            add(f"2D 2x2 frozen, {'U1' if g else 'SU2'}, beta={b}, flux={th}", ex(b, 4, 4 * th), 0, "exact character expansion",
                N=(2, 2, 0, 0), beta=b, bc="flux1", theta=th, meas=200000, therm=500, u1=bool(g), seed=11)
    # published SU(2) plaquettes: Athenodorou-Teper arXiv:2106.00364, Tables 1 and 12 (s = 1 - P)
    for b, P, e, n in ((2.2986, .6018323, 7.8e-6, (8, 8, 8, 16)), (2.3714, .6227129, 4.1e-6, (10, 10, 10, 16)), (2.427, .6364295, 2.6e-6, (12, 12, 12, 16)), (2.509, .6537206, 1.2e-6, (16, 16, 16, 20))):
        v = np.prod(n); add(f"4D SU2 periodic {n}, beta={b}", 1 - P, e, "arXiv:2106.00364", N=n, beta=b, bc="periodic", meas=int(3.2e7 / v) // 50 * 50, therm=300, seed=12)
    b = .5; add("4D SU2 periodic 6^4, beta=0.5", 1 - (b / 4 - b**3 / 96 + 7 * b**5 / 1536), 2e-5, "strong coupling to beta^5", N=(6,) * 4, beta=b, bc="periodic", meas=10000, seed=13)
    b = .4; add("4D U1 periodic 6^4, beta=0.4", 1 - iv(1, b) / iv(0, b) - 4 * (b / 2) ** 5, 5e-5, "strong coupling I1/I0+4u^5", N=(6,) * 4, beta=b, bc="periodic", u1=True, meas=10000, seed=14)
    b = 6.; add("4D U1 periodic 8^4, beta=6", (1 / (4 * b) + 1 / (32 * b * b)) * (1 - 8**-4.), 0.0131 / b**3, "weak coupling to beta^-2 (derived in NOTES)", N=(8,) * 4, beta=b, bc="periodic", u1=True, meas=4000, seed=15)
    for g in (0, 1):
        r = run(L=4, beta=1.1 if g else 2.3, bc="flux2", theta=.8, metro=True, meas=200000, skip=2, therm=2000, u1=bool(g), seed=16)
        for sel in ("cube", "aniso"):
            x = np.array(r["cube"]); x = x.mean(1) if sel == "cube" else (x[:, 0] + x[:, 5]) / 2 - x[:, 1:5].mean(1)
            m, e = err(x); add(f"4D frozen L=4 flux2 theta=.8 {'U1' if g else 'SU2'} centre {sel}", m, e, "independent Metropolis updates", sel, L=4, beta=1.1 if g else 2.3, bc="flux2", theta=.8, meas=100000, u1=bool(g), seed=17)
    m, e = tiny_reweight(.8, .8); add("4D frozen L=2 flux2 theta=.8 SU2 beta=0.8", m, e, "independent numpy Haar reweighting", L=2, beta=.8, bc="flux2", theta=.8, meas=200000, seed=18)
    R = pmap(J)
    for t, r in zip(T, R):
        x = np.array(r["cube" if t["sel"] in ("cube", "aniso") else "all"]); act = x.mean(0) != 0
        x = (x[:, 0] + x[:, 5]) / 2 - x[:, 1:5].mean(1) if t["sel"] == "aniso" else x[:, act].mean(1)
        t["value"], t["err"] = err(x); t["pull"] = (t["value"] - t["ref"]) / np.hypot(t["err"], t["ref_err"]); t["tau"] = r["tau_center"]
        print(f"{t['name']:58s} {t['value']:.6f}({t['err']:.6f})  ref {t['ref']:.6f}({t['ref_err']:.6f})  pull {t['pull']:+.2f}   [{t['source']}]")
    # DLR: averaging the conditional measure over equilibrium boundaries must give back the bulk value
    p = pmap([dict(L=4, beta=2.3, bc="equil", eqtherm=300, therm=20, meas=400, bins=10, seed=1000 + i) for i in range(300)])
    q = pmap([dict(N=(6,) * 4, beta=2.3, bc="periodic", meas=20000, seed=40 + i) for i in range(2)])
    a, ea = err([np.mean(r["cube"]) for r in p]); b, eb = err(np.concatenate([np.array(r["all"]).mean(1) for r in q]))
    T.append(dict(name="DLR: SU2 L=4 centre over 300 equilibrium boundaries vs periodic 6^4", value=a, err=ea, ref=b, ref_err=eb, pull=(a - b) / np.hypot(ea, eb), source="own periodic run"))
    print(T[-1])
    json.dump(T, open(os.path.join(RES, "validation.json"), "w"), indent=1)
    p = np.array([t["pull"] for t in T]); print("chi2/n = %.1f/%d, max |pull| %.2f" % ((p**2).sum(), len(p), abs(p).max()))
if __name__ == "__main__": main()
