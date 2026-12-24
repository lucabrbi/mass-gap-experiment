"""Certifies the row sum alpha(beta) of NOTES.md Theorem 1 and writes results/certificate.json.
usage: main.py [beta ...]   (default: full table)"""
import json, os, sys, time
from fractions import Fraction as Q
from flint import arb
import cover as C, series
from spectral import Lambda_lower
HERE = os.path.dirname(os.path.abspath(__file__))
# beta: (12*c2, 24*c3, hess, grad, rem_lo, rem_hi, v, V, G)   -- claimed bounds, proved by cover()
TARGET = {
    '0.9': (Q(968, 1000), Q(79, 100), .0745, .0165, -.0004, .0238, .2175, .315, .385),
}
try: TARGET.update({k: (Q(v[0]), Q(v[1]), *v[2:]) for k, v in json.load(open(os.path.join(HERE, 'targets.json'))).items()})
except FileNotFoundError: pass
A = lambda q: arb(q.numerator)/q.denominator
fl = lambda q: C.rat(q.numerator, q.denominator)
KAPPA = Q(966, 100)          # 5*0 + 4 sqrt(11/3) + 2 = 9.6594.. <= 9.66


def one(b):
    k2, k3, e2, e1, lo, hi, v, V, G = TARGET[b]
    c2, c3 = k2/12, k3/24; t = Q(b)/3; t0 = time.time()
    assert A(KAPPA) > 4*(arb(11)/3).sqrt()+2
    r = float(6*t); assert Q(r) >= 6*t or C.up(r) >= r
    r = float(C.up(r))
    h = 6*(10*c2*t**2+30*c3*t**3)                                             # ||h||_op bound
    S = 10*(2*c2*t**2+KAPPA*c3*t**3) + (10*c2*t**2+30*c3*t**3)
    hf = float(C.up(float(h)))
    c_var = C.cover(r, (0, 0), (0, 0), V, G, -.01, 2.0, None, 'var')
    L3 = arb(3).sqrt()*(1+arb(G))*arb(V) + A(c3)*6/arb(27).sqrt()
    L3f = float(C.up(float(L3.upper())))
    c_v = C.cover(hf, (0, 0), (0, 0), v, .2, -.01, .6, None, 'var')
    c_r = C.cover(r, fl(c2), fl(c3), e2, e1, lo, hi, L3f)
    lam, _ = Lambda_lower(A(h).upper()); lam = arb(lam)
    osc = arb(hi)-arb(lo)
    al = 6*(6*osc).exp()*(A(S)*(arb(v)/lam).sqrt() + (11*A(t)**2*arb(e2)+A(t)*arb(e1))/lam)
    ok = c_var['ok'] and c_v['ok'] and c_r['ok'] and bool(al < 1)
    up = float(C.up(float(al.upper())))
    m = float((-(arb(up).log())/2).lower())
    return dict(beta=b, certified=ok, alpha_upper=up, gap_lower=m, h_bound=hf, S=float(S), Lambda=float(lam), v=v,
                hess_rem=e2, grad_rem=e1, rem=[lo, hi], c2=str(c2), c3=str(c3), L3=L3f,
                covers=dict(crude=c_var, var=c_v, rem=c_r), seconds=round(time.time()-t0, 1))


if __name__ == '__main__':
    assert series.verify(); print('series identity verified through degree', series.DEG, flush=True)
    path = os.path.join(HERE, '../results/certificate.json')
    for b in sys.argv[1:] or sorted(TARGET):
        o = one(b)
        res = json.load(open(path)) if os.path.exists(path) else {}      # another process may have written
        res[b] = o
        print(b, 'certified' if o['certified'] else 'FAILED', 'alpha<=%.6f gap>=%.6f' % (o['alpha_upper'], o['gap_lower']), o['seconds'], 's', flush=True)
        json.dump(res, open(path, 'w'), indent=1)
