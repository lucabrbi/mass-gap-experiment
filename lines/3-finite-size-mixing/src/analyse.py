"""Turn results/raw.jsonl into results/summary.json and the plots."""
import json, os
from collections import defaultdict
import numpy as np
from scipy.optimize import curve_fit, brentq
from scipy.stats import chi2 as chi2d
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import *

# SU(2) mass gap a*m(0++) and a*sqrt(sigma): arXiv:hep-th/9812187 Table 11 (2.0-2.3), arXiv:2106.00364 Table 1 (rest)
M_LIT = {2.0: (1.76, .16), 2.1: (1.74, .13), 2.2: (1.44, .08), 2.2986: (1.224, .016), 2.3714: (1.025, .012), 2.427: (.8469, .0076), 2.509: (.6563, .0056), 2.60: (.5001, .0041), 2.70: (.3652, .0035)}
_b = np.array(sorted(M_LIT)); _m = np.array([M_LIT[b][0] for b in _b]); _e = np.array([M_LIT[b][1] / M_LIT[b][0] for b in _b])
def m_lit(b): return float(np.exp(np.interp(b, _b, np.log(_m)))), float(np.interp(b, _b, _e))       # value, relative error
def aLambda(b): x = 6 * np.pi**2 * b / 11; return x ** (51 / 121) * np.exp(-x / 2)                    # two-loop, SU(2) Wilson
Nb = lambda L: 24 * L * (L - 1) ** 2      # live boundary links
Ni = lambda L: 4 * L * (L - 1) ** 3       # interior links

def load():
    S = defaultdict(list); F = []; Q = defaultdict(list)
    for l in open(os.path.join(RES, "raw.jsonl")):
        d = json.loads(l); j, o = d["job"], d["out"]; g = "U1" if j["u1"] else "SU2"; c = np.array(o["cube"])
        if j["tag"] in ("scan", "weak"): S[g, j["beta"], j["L"], j["bc"], j["theta"]].append((j["hot"], c.mean(1), (c[:, 0] + c[:, 5]) / 2 - c[:, 1:5].mean(1), o["tau_center"], o["tau_aniso"]))
        elif j["tag"] == "flip": F.append(dict(group=g, beta=j["beta"], L=j["L"], bc=j["bc"], theta=j["theta"], **o["flip"]))
        else: Q[g, j["beta"], j["L"]].append(c.mean(1))
    return S, F, Q

def fit(f, L, y, e, p0):
    try: p, C = curve_fit(f, L, y, p0, e, absolute_sigma=True, maxfev=20000)
    except Exception: return None
    c = float((((y - f(L, *p)) / e) ** 2).sum()); n = len(L) - len(p)
    return dict(p=[float(x) for x in p], err=[float(x) for x in np.sqrt(np.diag(C))], chi2=c, dof=n, pval=float(chi2d.sf(c, n)) if n else None)
expo = lambda L, a, m: np.exp(a - m * L / 2)
powr = lambda L, a, p: np.exp(a) * L ** -p

def main():
    S, F, Q = load(); out = dict(points=[], influence=[], fits=[], flips=[], equil=[], Lstar=[]); pulls = []
    G = defaultdict(dict)
    for k in sorted(S):
        g, b, L, bc, th = k; v = S[k]; I = np.concatenate([x[1] for x in v]); A = np.concatenate([x[2] for x in v]); i, ei = err(I); a, ea = err(A)
        if len(v) == 2:
            (m0, e0), (m1, e1) = err(v[0][1]), err(v[1][1]); pulls.append((m0 - m1) / np.hypot(e0, e1))
            if abs(pulls[-1]) > 5:   # metastable: the two starts never met; carry half their difference as an error
                ei = float(np.hypot(ei, abs(m0 - m1) / 2)); ea = float(np.hypot(ea, abs(v[0][2].mean() - v[1][2].mean()) / 2))
        out["points"].append(dict(group=g, beta=b, L=L, bc=bc, theta=th, mean=i, mean_err=ei, aniso=a, aniso_err=ea, tau=max(x[3] for x in v), hotcold_pull=pulls[-1] if len(v) == 2 else None))
        G[g, b][L, bc, th] = (i, ei, a, ea)
    out["metastable"] = [p for p in out["points"] if p["hotcold_pull"] and abs(p["hotcold_pull"]) > 5]
    pulls = np.array([x for x in pulls if abs(x) <= 5]); out["hot_vs_ordered_start"] = dict(n=len(pulls), chi2=float((pulls**2).sum()), max=float(abs(pulls).max())); print("hot/ordered start:", out["hot_vs_ordered_start"])
    D = defaultdict(dict)
    for (g, b), P in G.items():
        for L in sorted({k[0] for k in P}):
            q = {k[1:]: v for k, v in P.items() if k[0] == L}; hi = max(q, key=lambda k: q[k][0]); lo = min(q, key=lambda k: q[k][0])
            d = q[hi][0] - q[lo][0], float(np.hypot(q[hi][1], q[lo][1])); fc = q["frus", 0.][0] - q["cold", 0.][0], float(np.hypot(q["frus", 0.][1], q["cold", 0.][1]))
            an = max((k for k in q if k[0] == "flux2"), key=lambda k: q[k][2], default=None)
            if an is None: q["none", 0.] = (0, 0, np.nan, np.nan); an = ("none", 0.)
            r = dict(group=g, beta=b, L=L, max=d, pair=[hi[0] + str(hi[1] or ""), lo[0]], frus_cold=fc, aniso=(q[an][2], q[an][3]), aniso_theta=an[1], gamma=(Nb(L) * d[0] / 2, Nb(L) * d[1] / 2), gamma_aniso=(Nb(L) * q[an][2] / 2, Nb(L) * q[an][3] / 2))
            D[g, b][L] = r; out["influence"].append(r)
            print(f"{g:3s} b={b:<4} L={L:2d} max {d[0]:.5f}({d[1]:.5f}) {r['pair']}  frus-cold {fc[0]:.5f}({fc[1]:.5f})  aniso {r['aniso'][0]:.5f}({r['aniso'][1]:.5f}) th={an[1]}  Gamma {r['gamma'][0]:.1f}({r['gamma'][1]:.1f})")
    for (g, b), d in D.items():
        for obs in ("frus_cold", "max", "aniso"):
            for lo in (4, 6, 8):
                L = np.array([x for x in sorted(d) if x >= lo and np.isfinite(d[x][obs][0])], float)
                if len(L) < 2: continue
                y, e = np.array([d[int(x)][obs] for x in L]).T
                if (y <= 0).any(): y0 = np.abs(y) + 1e-5
                else: y0 = y
                s = np.log(y0[0] / y0[-1]) / (L[-1] - L[0]); f1 = fit(expo, L, y, e, (np.log(y0[0]) + s * L[0], 2 * s)); f2 = fit(powr, L, y, e, (np.log(y0[0]) + 3 * np.log(L[0]), 3))
                r = dict(group=g, beta=b, obs=obs, Lmin=lo, n=len(L), exp=f1, power=f2); out["fits"].append(r)
                if f1 and f2: print(f"fit {g} b={b} {obs:9s} L>={lo} exp m={f1['p'][1]:.3f}({f1['err'][1]:.3f}) chi2/dof {f1['chi2']:.1f}/{f1['dof']} | power p={f2['p'][1]:.2f}({f2['err'][1]:.2f}) {f2['chi2']:.1f}/{f2['dof']}" + (f" | lit m0++ {m_lit(b)[0]:.3f}" if g == "SU2" and b < 3 else ""))
    # does the flux signal stay constant with L?  weighted constant fit per (group, beta, theta), metastable points left out
    out["plateau"] = []
    bad = {(p["group"], p["beta"], p["L"], p["bc"], p["theta"]) for p in out["metastable"]}
    for g, b, th in (("U1", 1.05, .1), ("U1", 1.2, .1), ("U1", 1.2, .2), ("SU2", 2.5, .1), ("SU2", 2.5, .2), ("SU2", 2.7, .2), ("SU2", 8., .1), ("SU2", 8., .2)):
        L = [x for x in (6, 8, 10, 12) if (x, "flux2", th) in G[g, b] and (g, b, x, "flux2", th) not in bad]; y, e = np.array([G[g, b][x, "flux2", th][2:] for x in L]).T
        w = 1 / e**2; c = (w * y).sum() / w.sum(); q = float((w * (y - c) ** 2).sum()); f2 = fit(lambda L, a, p: a * L ** -p, np.array(L, float), y, e, (y[0], .1)) if len(L) > 2 else None
        out["plateau"].append(dict(group=g, beta=b, theta=th, L=L, value=c, err=w.sum() ** -.5, chi2=q, dof=len(L) - 1, classical=1 - np.cos(th), power=f2)); print(f"flux plateau {g} b={b} theta={th} L={L}: {c:.5f}({w.sum()**-.5:.5f}) chi2/dof {q:.1f}/{len(L)-1}, no-screening value {1-np.cos(th):.5f}" + (f", power {f2['p'][1]:.2f}({f2['err'][1]:.2f})" if f2 else ""))
    for f in F:
        L = f["L"]; n = 12 * Ni(L); r = dict(f, GDS=[max(f["cv_action"][0], abs(f["signed_action"][0])) / n, max(f["cv_action"][1], f["signed_action"][1]) / n], centre=[f["signed_center"][0] / 2, f["signed_center"][1] / 2]); out["flips"].append(r)
        print(f"flip {f['group']} b={f['beta']} L={L} {f['bc']}{f['theta'] or ''}: DS lower bound {r['GDS'][0]:.4f}({r['GDS'][1]:.4f}), centre sum/2 {r['centre'][0]:.3f}({r['centre'][1]:.3f})")
    for k, v in sorted(Q.items()):
        x = np.array(v); a, c = x[:, 0], x[:, 1]; cov = float(np.cov(a, c)[0, 1]); rng = np.random.default_rng(1); n = len(a)
        bs = [np.cov(a[i], c[i])[0, 1] for i in rng.integers(0, n, (1000, n))]; e = float(np.std(bs)); out["equil"].append(dict(group=k[0], beta=k[1], L=k[2], n=n, var=cov, var_err=e, mean=err(x.mean(1))))
        print(f"equil {k}: spread of conditional centre mean: var {cov:.2e}({e:.1e}) sd {np.sqrt(max(cov, 0)):.5f}")
    # L*: Gamma(L) = N_b(L) D(L)/2 falls to 1, continued from the largest useful block with an exponential
    for (g, b), d in D.items():
        if b == 8: continue
        Ls = [L for L in sorted(d) if d[L]["max"][0] > 4 * d[L]["max"][1]]; L0 = Ls[-1]; y, e = d[L0]["max"]; res = {}
        def solve(y, m, target=1.): f = lambda L: np.log(Nb(L) * y / 2 / target) - m * (L - L0) / 2; hi = 5000.; Lp = max(L0, 6 / m + 1); return float(brentq(f, Lp, hi)) if f(Lp) > 0 else float(L0)
        ft = [r for r in out["fits"] if (r["group"], r["beta"], r["obs"]) == (g, b, "max") and r["exp"] and r["n"] >= 3]
        rng = np.random.default_rng(2)
        if g == "SU2":
            m, re = m_lit(b); s = [solve(max(y + e * rng.normal(), 1e-6), m * (1 + re * rng.normal())) for _ in range(500)]; res["L_known_mass"] = [solve(y, m), float(np.std(s))]; res["L_known_mass_G0.1"] = solve(y, m, .1); res["m"] = m; res["mL"] = m * res["L_known_mass"][0]
        for r in ft[-1:]:
            m, em = r["exp"]["p"][1], r["exp"]["err"][1]; res["m_fit"] = [m, em]
            if m < 3 * em: continue                                        # no decay seen: no finite L*
            s = [solve(max(y + e * rng.normal(), 1e-6), max(m + em * rng.normal(), .05)) for _ in range(500)]; res["L_naive_fit"] = [solve(y, m), float(np.std(s))]; res["m_fit"] = [m, em]
        out["Lstar"].append(dict(group=g, beta=b, L0=L0, **res)); print("L*", out["Lstar"][-1])
    # size of the block a proof would have to treat, at L* and continued with two-loop scaling
    out["cost"] = []; LS = {r["beta"]: r for r in out["Lstar"] if r["group"] == "SU2"}; ref = LS[2.5]["L_known_mass"][0]
    for b in (2.0, 2.2, 2.3, 2.4, 2.5, 2.7, 3.0, 3.5, 4.0):
        L = LS[b]["L_known_mass"][0] if b in LS else ref * aLambda(2.5) / aLambda(b); L = np.ceil(L)
        cell = np.pi / 2 / .5**3   # Haar volume 2 pi^2 of S^3 over volume 4 pi r^3/3 of a ball, r = 1/2: balls needed per link, at least
        out["cost"].append(dict(beta=b, L=L, source="measured prefactor + known mass" if b in LS else "two-loop", interior_dim=3 * Ni(L), boundary_dim=3 * Nb(L), log10_boundary_net=Nb(L) * np.log10(cell * 3))); c = out["cost"][-1]
        print(f"cost b={b}: L*={L:.0f} interior dim {c['interior_dim']:.2e} boundary dim {c['boundary_dim']:.2e} log10(net of radius 1/2) {c['log10_boundary_net']:.2e}")
    json.dump(out, open(os.path.join(RES, "summary.json"), "w"), indent=1, default=float); plots(out, D)

def plots(out, D):
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.alpha": .25})
    pal = plt.cm.viridis(np.linspace(0, .9, 7)); red = plt.cm.autumn(np.linspace(0, .65, 3))
    sty = lambda g, i: dict(color=pal[i] if g == "SU2" else red[i], ls="-" if g == "SU2" else "--", marker="o" if g == "SU2" else "s", ms=5, capsize=2)
    order = {g: [k for k in sorted(D) if k[0] == g] for g in ("SU2", "U1")}; name = {"SU2": "SU(2)", "U1": "U(1)"}
    for fn, key, yl, tt in (("influence_max.png", "max", "largest difference of centre plaquette", "Effect of the boundary on the block centre (largest over tested classes)"), ("influence_aniso.png", "aniso", "max over flux of centre anisotropy", "How much of an imposed flux survives at the block centre"), ("gamma.png", "gamma", r"$\Gamma(L)=N_\partial\,D(L)/2$", "Surface-weighted influence; a criterion of this kind needs values below 1")):
        fig, ax = plt.subplots(1, 2, figsize=(10, 4.2), sharey=True)
        for a, g in zip(ax, ("SU2", "U1")):
            for i, k in enumerate(order[g]):
                L = [x for x in sorted(D[k]) if D[k][x][key][0] > 1.5 * D[k][x][key][1]]; y, e = np.array([D[k][x][key] for x in L]).T; a.errorbar(L, y, e, label=rf"$\beta$={k[1]}", **sty(g, i))
            a.set_yscale("log"); a.set_title(name[g]); a.set_xlabel("block size L (cells)"); a.legend(fontsize=8)
            if key == "gamma": a.axhline(1, color="k", lw=1)
        ax[0].set_ylabel(yl); fig.suptitle(tt); fig.tight_layout(); fig.savefig(os.path.join(RES, fn), dpi=150); plt.close(fig)
    fig, ax = plt.subplots(figsize=(6.5, 4.5)); R = [r for r in out["Lstar"] if r["group"] == "SU2"]; b = np.array([r["beta"] for r in R]); y = np.array([r["L_known_mass"] for r in R])
    z = np.array([x["L_naive_fit"][0] for x in R]); ax.fill_between(b, np.minimum(y[:, 0], z), np.maximum(y[:, 0], z), color=pal[1], alpha=.15, lw=0)
    ax.plot(b, z, "s--", ms=4, color=pal[3], label=r"$L^*$, decay rate fitted to our own blocks"); ax.errorbar(b, y[:, 0], y[:, 1], fmt="o-", color=pal[1], label=r"$L^*$, decay rate = published mass gap"); bb = np.linspace(2, 3, 50); r = [x for x in R if x["beta"] == 2.5][0]["L_known_mass"][0]
    ax.plot(bb, r * aLambda(2.5) / aLambda(bb), "k--", lw=1, label=r"two-loop $1/a\Lambda$ through $\beta=2.5$"); ax.plot(bb, [2 / m_lit(x)[0] if x <= 2.7 else np.nan for x in bb], ":", color="gray", label=r"$2\xi=2/am_{0^{++}}$ (published)")
    ax.set_yscale("log"); ax.set_xlabel(r"$\beta$"); ax.set_ylabel("block size (cells)"); ax.set_title("Optimistic block size needed, SU(2)"); ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(os.path.join(RES, "lstar.png"), dpi=150); plt.close(fig)
    fig, ax = plt.subplots(1, 2, figsize=(10, 4.2), sharey=True); P = out["points"]
    for a, th in zip(ax, (.1, .2)):
        for i, (g, b) in enumerate((("SU2", 2.5), ("SU2", 2.7), ("SU2", 8.), ("U1", 1.05), ("U1", 1.2))):
            q = [p for p in P if (p["group"], p["beta"], p["bc"], p["theta"]) == (g, b, "flux2", th)]
            if q: a.errorbar([p["L"] + .06 * (i - 2) for p in q], [p["aniso"] / (1 - np.cos(th)) for p in q], [p["aniso_err"] / (1 - np.cos(th)) for p in q], label=rf"{name[g]} $\beta$={b:g}", color=("C0", "C2", "C4", "C1", "C3")[i], ls="-" if g == "SU2" else "--", marker="o" if g == "SU2" else "s", ms=5, capsize=2)
        a.axhline(0, color="k", lw=.8); a.set_title(rf"flux angle $\theta$={th} per plaquette"); a.set_xlabel("block size L (cells)"); a.legend(fontsize=8)
    ax[0].set_ylabel(r"centre anisotropy / $(1-\cos\theta)$"); fig.suptitle("Fixed boundary flux: large error bars mark points where two starts disagree"); fig.tight_layout(); fig.savefig(os.path.join(RES, "flux_fixed.png"), dpi=150); plt.close(fig)
if __name__ == "__main__": main()
