import json, os, time
from flint import arb
from core import *
from bounds import *
OUT = os.path.join(os.path.dirname(__file__), '..', 'results')

def cover(xs, enc):
    """enc[i]=[(lo0,up0),(lo1,up1)] at xs[i].  E0 and S=E0+E1 are concave in x.  Returns rigorous
    gap enclosure valid on every whole interval [xs[i],xs[i+1]] (needs a neighbour on each side)."""
    lo0 = [arb(e[0][0]) for e in enc]; up0 = [arb(e[0][1]) for e in enc]
    los = [arb(e[0][0]) + arb(e[1][0]) for e in enc]; ups = [arb(e[0][1]) + arb(e[1][1]) for e in enc]
    X = [arb(x) for x in xs]; res = []
    def line(lo_, up_, i, j, x):  # concave F, x outside [Xi,Xj] beyond Xj: F(x) <= extrapolated chord
        s = (up_[j] - lo_[i]) / (X[j] - X[i]) if i < j else (lo_[i] - up_[j]) / (X[i] - X[j])
        return up_[j] + s * (x - X[j])
    M = 8
    for i in range(1, len(xs) - 2):
        gl, gu = [], []
        # on sub-cell [a,b]: F upper = min(two extrapolated lines) (affine: check both ends), F lower = chord (affine)
        for m in range(M):
            ends = [X[i] + (X[i + 1] - X[i]) * arb(m + k) / M for k in (0, 1)]
            U0 = []; US = []; L0 = []; LS = []
            for x in ends:
                w = (x - X[i]) / (X[i + 1] - X[i])
                L0.append((1 - w) * lo0[i] + w * lo0[i + 1]); LS.append((1 - w) * los[i] + w * los[i + 1])
                U0.append((line(lo0, up0, i - 1, i, x), line(lo0, up0, i + 2, i + 1, x)))
                US.append((line(los, ups, i - 1, i, x), line(los, ups, i + 2, i + 1, x)))
            # gap = S - 2E0 >= chord - 2*(either affine line): affine, so min at the ends
            gl.append(max(min(lo(LS[k] - 2 * U0[k][j]) for k in (0, 1)) for j in (0, 1)))
            gu.append(min(max(up(US[k][j] - 2 * L0[k]) for k in (0, 1)) for j in (0, 1)))
        res.append((xs[i], xs[i + 1], min(gl), max(gu)))
    return res

def main():
    t0 = time.time(); R = {}
    # Theorems A / A2 / B table
    T = {}
    for d in (2, 3):
        q = 2 * (d - 1); rows = []
        for f in (0.01, 0.02, 0.05, 0.1, 0.15, 0.1875, 0.2, 0.22, 0.24, 0.26):
            x = f / q
            a = thmA(x, q); a2 = thmA2(x, q); b = thmB(x, q)
            rows.append(dict(x=x, qx=f, g2=(4 / x)**.5, A=a and lo(a), A2=a2 and lo(a2), B=b and up(b)))
        # largest certified x for A2 by bisection (value itself is then certified)
        l, h = 0.1 / q, 0.4 / q
        for _ in range(40):
            m = (l + h) / 2
            if thmA2(m, q) is not None: l = m
            else: h = m
        T[d] = dict(rows=rows, A2_xmax=l, A2_gap_at_xmax=lo(thmA2(l, q)), A_xmax=3 / (16 * q))
    R['uniform_SU2'] = T
    s = {}
    for d in (2, 3):
        _, xs, c0 = thmA_suN(0, 2 * (d - 1), 3); s[d] = dict(xmax=lo(xs), c0=lo(c0), gap_at_xmax=lo(c0 / 2), g2min=(4 / lo(xs))**.5)
    R['uniform_SU3'] = s
    json.dump(R, open(OUT + '/uniform.json', 'w'), indent=1)
    # one plaquette cover
    xs = [0.0] + [0.02 * 1.12**i for i in range(94)]
    enc = []
    for x in xs:
        l = one_plaq(x); u = one_plaq(x, lower=False); enc.append(list(zip(l, u)))
    # E(-x)=E(x) (centre flip), so mirror one grid point to cover [0, x1] too
    c1 = cover([-xs[1]] + xs, [enc[1]] + enc)
    # closed form checked against enclosures
    ratio = [(x, lo(thmC(x)), e[1][0] - e[0][1], e[1][1] - e[0][0]) for x, e in zip(xs, enc)]
    json.dump(dict(points=[(x, e) for x, e in zip(xs, enc)], cover=c1, thmC=ratio), open(OUT + '/one_plaquette.json', 'w'), indent=1)
    print('one plaq done', time.time() - t0, 'x up to', c1[-1][1])
    # two plaquettes cover
    xs = [0.0] + [0.05 * 1.16**i for i in range(48)]
    enc = []
    for x in xs:
        e, N = two_plaq(x); enc.append(e)
    print('two plaq N', N, time.time() - t0)
    c2 = cover([-xs[1]] + xs, [enc[1]] + enc)
    json.dump(dict(points=[(x, e) for x, e in zip(xs, enc)], cover=c2), open(OUT + '/two_plaquettes.json', 'w'), indent=1)
    for nm, c in (('one', c1), ('two', c2)):
        print(nm, 'min lower', min(c, key=lambda r: r[2]), 'max rel width', max((r[3] - r[2]) / r[2] for r in c), 'covered from', c[0][0], 'to', c[-1][1])
    from math import cos, pi, sqrt
    mu = lambda a, b: 4 - 2 * cos(pi / (a + 1)) - 2 * cos(pi / (b + 1))
    json.dump({f'{a}x{b}': 2 * sqrt(mu(a, b)) for a, b in [(1, 1), (1, 2), (1, 4), (1, 100), (2, 2), (4, 4), (8, 8), (16, 16), (64, 64)]},
              open(OUT + '/weak_coupling_limits.json', 'w'), indent=1)
if __name__ == '__main__': main()
