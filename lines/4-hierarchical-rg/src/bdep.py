"""NUMERICAL (floating extraction, no error control): dependence on the scale factor.  Tests A and p for lambda=b^2=2,4,9.
Averages R(beta)=ln sigma + beta ln L/A - p ln beta over one period A, at beta and 2 beta; the fitted p uses the drift."""
import math, json, os
from explore import flow
out = []
for L in (2, 4, 9):
    A = (1 - 1 / L) / 3; p = L * math.log(L) / (L * L - 1); av = []
    for b in (10, 20, 40):
        r = [flow(b + A * k / 8, L)[2] + (b + A * k / 8) * math.log(L) / A for k in range(8)]
        av.append(sum(r) / 8)
    fits = [(av[i + 1] - av[i]) / math.log(2) for i in range(2)]
    out.append(dict(lam=L, A=A, p_formula=p, p_fit_10_20=fits[0], p_fit_20_40=fits[1], p_richardson=2 * fits[1] - fits[0]))
    print(out[-1], flush=True)
json.dump(out, open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "bdep.json"), "w"), indent=1)
