"""merge the cells, check that they cover [1/2500, 20] without gaps, and extract the summary bounds"""
import json, glob, os
from fractions import Fraction as F
R = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")
cells = [c for f in sorted(glob.glob(R + "/window_*[0-9].json")) for c in json.load(open(f)) if "failed" not in c]
cells.sort(key=lambda c: (F(c["lo"]), -F(c["hi"]))); pos = F(1, 2500); use = []
for c in cells:
    if F(c["lo"]) <= pos < F(c["hi"]): use.append(c); pos = F(c["hi"])
assert pos == 20, f"gap at {pos}"
rng = lambda a, b, k: (min(c[k][0] for c in use if a <= F(c["lo"]) and F(c["hi"]) <= b), max(c[k][1] for c in use if a <= F(c["lo"]) and F(c["hi"]) <= b))
S = {"covered": ["1/2500", "20"], "cells": len(use)}
for a, b in ((1, 20), (1, 2), (2, 5), (5, 10), (10, 20)): S[f"R on [{a},{b}]"] = rng(a, b, "R")
S["lnsigma on [1/2500,1]"] = rng(0, 1, "lnsigma")
json.dump({"summary": S, "cells": use}, open(R + "/window.json", "w"), indent=1); print(json.dumps(S, indent=1))
