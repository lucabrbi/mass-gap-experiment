"""Production runs (5 processes at most, about 35 min). Resumable: finished points are kept in results/raw.jsonl."""
import json, os, threading
from common import *

SU2 = (2.0, 2.2, 2.3, 2.4, 2.5, 2.7); U1 = (0.9, 1.05, 1.2)

def jobs():
    J = []
    def add(tag, u1, beta, L, bc, theta=0., meas=20000, seeds=2, **kw):
        for s in range(seeds):   # half of the streams start ordered, half from Haar-random links
            J.append(dict(tag=tag, u1=u1, beta=beta, L=L, bc=bc, theta=theta, hot=bool(s % 2), therm=1000, meas=meas, bins=50, seed=7919 * (s + 1) + len(J), **{"or": 1}, **kw))
    for u1, bs in ((False, SU2), (True, U1)):
        for b in bs:
            for L in (4, 6, 8, 10, 12):
                if L == 12 and not (u1 and b > 1 or b in (2.2, 2.3, 2.4, 2.5)): continue
                for bc in ("cold", "frus"): add("scan", u1, b, L, bc, meas=30000)
                for th in (.2, .4, .8):
                    if L < 12 or th == .2: add("scan", u1, b, L, "flux2", th)
        for b in ((2.0, 2.3, 2.5) if not u1 else (0.9, 1.05, 1.2)):       # boundary-link flips
            for L, m in ((4, 40000), (6, 20000), (8, 10000)):
                for bc, th in (("cold", 0.), ("flux2", .4), ("frus", 0.)): add("flip", u1, b, L, bc, th, meas=m, seeds=1, flip=True)
            for L, m, n in ((4, 1000, 40), (6, 1000, 40), (8, 800, 30)):  # equilibrium boundaries, two interior replicas each
                for r in range(n):
                    J.append(dict(tag="equil", u1=u1, beta=b, L=L, bc="equil", eqtherm=300, therm=30, meas=m, bins=2, seed=10**6 + 1000 * L + r, **{"or": 1}))
    # Added after seeing the first results: a weaker flux for the U(1) control, because the
    # theta=0.2 and 0.4 points turned metastable at large L (see NOTES).
    for L in (4, 6, 8, 10, 12): add("scan", True, 1.2, L, "flux2", .1, meas=20000)
    # Second addition: (a) the same weaker flux closer to the U(1) transition; (b) SU(2) at beta=8, where a block
    # of 10 cells is so small in physical units that the gap is invisible: does the flux signal still die there?
    for L in (6, 8, 10, 12): add("scan", True, 1.05, L, "flux2", .1, meas=20000)
    for L in (6, 8): add("scan", False, 2.5, L, "flux2", .1, meas=20000)
    for L in (4, 6, 8, 10):
        for bc, th in (("cold", 0.), ("frus", 0.), ("flux2", .1), ("flux2", .2)): add("weak", False, 8.0, L, bc, th, meas=20000)
    # Trimmed while running, on time grounds only (seeds of the other jobs are unaffected):
    # largest blocks at the strongest flux, where the signal is already gone, and L=12 at beta=2.2.
    return [j for j in J if not (j["tag"] == "scan" and (
        (j["L"] == 10 and (j["theta"] == .8 or (j["theta"] == .4 and not j["u1"]))) or
        (j["L"] == 12 and not j["u1"] and (j["beta"] == 2.2 or (j["beta"] == 2.4 and j["bc"] == "flux2")))))]

def key(j): return json.dumps(j, sort_keys=True)

def main():
    build(); os.makedirs(RES, exist_ok=True); f = os.path.join(RES, "raw.jsonl")
    done = {key(json.loads(l)["job"]) for l in open(f)} if os.path.exists(f) else set()
    todo = [j for j in jobs() if key(j) not in done]
    todo.sort(key=lambda j: -(j["L"] - 1) ** 3 * j["L"] * j["meas"]); lock = threading.Lock(); print(len(todo), "jobs")
    def one(j):
        r = run(**{k: v for k, v in j.items() if k != "tag"})
        for k in ("all", "star"): r[k] = np.mean(r[k], 0).round(7).tolist()      # keep bins only for the observable we analyse
        with lock, open(f, "a") as h: h.write(json.dumps(dict(job=j, out=r)) + "\n")
    with ThreadPoolExecutor(5) as ex: list(ex.map(one, todo))
if __name__ == "__main__": main()
