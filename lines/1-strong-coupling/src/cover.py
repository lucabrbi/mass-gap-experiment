"""Rigorous branch-and-bound over all 3x3 complex Y with ||Y||_op <= r of derivatives of
     W(Y) = log int_{SU(3)} exp(Re tr UY) dU ,     Rem(Y) = W(Y) - c2 |Y|_F^2 - c3 Re det Y.
W is bi-invariant, so Y = e^{i theta/3} diag(s1,s2,s3), s1>=s2>=s3>=0; theta -> -theta is complex conjugation.
Interval arithmetic: IEEE doubles, every operation widened outward by one ulp (numpy + - * / are correctly rounded);
cos, sin, log are widened by 1e-14 (relative + absolute), far above the error of any libm."""
import numpy as np
from math import factorial as f, pi
from flint import arb
import series

up = lambda a: np.nextafter(a, np.inf)
dn = lambda a: np.nextafter(a, -np.inf)


class I:
    __slots__ = ('l', 'h')
    def __init__(s, l, h=None): s.l = np.asarray(l, float); s.h = s.l if h is None else np.asarray(h, float)
    @staticmethod
    def of(o): return o if isinstance(o, I) else I(o)
    def __add__(s, o): o = I.of(o); return I(dn(s.l+o.l), up(s.h+o.h))
    __radd__ = __add__
    def __neg__(s): return I(-s.h, -s.l)
    def __sub__(s, o): return s + (-I.of(o))
    def __rsub__(s, o): return I.of(o) + (-s)
    def __mul__(s, o):
        o = I.of(o); a, b, c, d = s.l*o.l, s.l*o.h, s.h*o.l, s.h*o.h
        return I(dn(np.minimum(np.minimum(a, b), np.minimum(c, d))), up(np.maximum(np.maximum(a, b), np.maximum(c, d))))
    __rmul__ = __mul__
    def inv(s): assert (s.l > 0).all(); return I(dn(1/s.h), up(1/s.l))
    def mag(s): return np.maximum(abs(s.l), abs(s.h))
    def sq(s):
        m = s.mag(); k = np.minimum(abs(s.l), abs(s.h))
        return I(np.where((s.l <= 0) & (s.h >= 0), 0, np.maximum(dn(k*k), 0)), up(m*m))
    def sqrt(s): return I(np.maximum(dn(np.sqrt(np.maximum(s.l, 0))), 0), up(np.sqrt(s.h)))


def widen(l, h): return I(l - 1e-14*(1+abs(l)), h + 1e-14*(1+abs(h)))
def ilog(a): return widen(np.log(a.l), np.log(a.h))
def icos(a):                                   # argument inside [0, 3.1415926536]
    return widen(np.where(a.h >= pi, -1., np.cos(a.h)), np.cos(a.l))
def isin(a):
    l, h = np.sin(a.l), np.sin(a.h)
    return widen(np.minimum(l, h), np.where((a.l <= pi/2) & (a.h >= pi/2), 1., np.maximum(l, h)))


COEF = {}
for (j, k, l, n), q in series.closed().items():
    COEF.setdefault(n, []).append((j, k, l, q))


def _flt(q):
    c = q.numerator/q.denominator      # correctly rounded true division of ints
    return np.nextafter(c, 0), np.nextafter(c, np.inf)

ORD = [(a, b, c, d) for a in range(3) for b in range(3) for c in range(3) for d in range(3) if a+b+c+d <= 2]
TAB = {}
for o in ORD:
    t = {}
    for n, L in COEF.items():
        if n < o[3]: continue
        for j, k, l, q in L:
            if j < o[0] or k < o[1] or l < o[2]: continue
            fac = f(j)//f(j-o[0])*(f(k)//f(k-o[1]))*(f(l)//f(l-o[2]))*(f(n)//f(n-o[3]))
            t.setdefault(n-o[3], []).append((j-o[0], k-o[1], l-o[2], *_flt(q*fac)))
    TAB[o] = t


def ipow(v, N, d):
    p = [np.ones_like(v)]
    for _ in range(N): p.append((up if d > 0 else lambda a: np.maximum(dn(a), 0))(p[-1]*v))
    return p


def F_partials(x, y, z, D):
    """enclosures of all partial derivatives of order <=2 of the degree-26 polynomial."""
    X = [(ipow(np.maximum(v.l, 0), 13, -1), ipow(v.h, 13, 1)) for v in (x, y, z)]
    Dp = [I(np.ones_like(D.l))]
    for m in range(1, 9): Dp.append(Dp[-1]*D if m % 2 else Dp[m//2].sq())
    out = {}
    for o, t in TAB.items():
        tot = I(np.zeros_like(D.l))
        for n, L in t.items():
            lo = np.zeros_like(D.l); hi = np.zeros_like(D.l)
            for j, k, l, cl, ch in L:
                lo = np.maximum(dn(lo + np.maximum(dn(dn(dn(cl*X[0][0][j])*X[1][0][k])*X[2][0][l]), 0)), 0)
                hi = up(hi + up(up(up(ch*X[0][1][j])*X[1][1][k])*X[2][1][l]))
            tot = tot + I(lo, hi)*Dp[n]
        out[o] = tot
    return out


def tails(r):
    """bounds for T=Z-Z_26 and its first two derivatives in Y (directions of unit Frobenius norm), as upper floats"""
    R = 3*arb(r); T = []
    for m in range(3):
        s = sum((R**(n-m)/arb(f(n-m)) for n in range(27, 90)), arb(0))
        s += R**(90-m)/arb(f(90-m))*2           # geometric tail, ratio < 1/2
        T.append(float((s*arb(3).sqrt()**m).upper())*(1+1e-12))
    return T


def opnorm_sym(M, R):
    """upper bound for spectral norm of symmetric matrices with midpoint M (..,6,6) and entrywise radius R"""
    _, Qm = np.linalg.eigh(M)
    Qt = np.swapaxes(Qm, -1, -2)
    row = lambda A: abs(A).sum(-1).max(-1)
    eps = row(Qt@Qm - np.eye(6)) + 1e-13         # 1e-13 >> 6*6*2^-53 * (norms <= few)
    B = row(Qt@M@Qm) + 1e-13*(1+row(M))
    return B/(1-eps)*(1+1e-13) + row(R)*(1+1e-13)


def evaluate(s, th, c2, c3, T):
    """s: three I arrays, th: I array.  c2,c3 = enclosures (floats lo,hi).
    returns upper bounds for ||D^2 Rem||, ||grad Rem||_op and an enclosure of Rem"""
    j = [I(a.l/2, a.h/2) for a in s]             # J = Y/2, exact
    q = [a.sq() for a in j]
    c, sn = icos(th), isin(th)
    x = q[0]+q[1]+q[2]; y = q[0]*q[1]+q[0]*q[2]+q[1]*q[2]; z = q[0]*q[1]*q[2]
    D = 2*(j[0]*j[1]*j[2])*c
    P = F_partials(x, y, z, D)
    e = lambda *a: tuple(sum(k == i for k in a) for i in range(4))
    Zi = P[e()].inv()
    w = [P[e(i)]*Zi for i in range(4)]
    ww = {(i, k): P[e(i, k)]*Zi - w[i]*w[k] for i in range(4) for k in range(i, 4)}
    v = [w[0]-4*I(*c2), w[1], w[2], w[3]-4*I(*c3)]
    ev = np.zeros_like(D.l)
    for a, b, m in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
        A = v[0]+q[m]*v[1]
        base = j[a]*j[b]*(v[1]+q[m]*v[2])
        re = base + c*j[m]*v[3]; im = sn*j[m]*v[3]
        Bm = 2*(re.sq()+im.sq()).sqrt()
        ev = np.maximum(ev, ((2*A).mag()+Bm.h)*(1+1e-14)/4)
    G = [[None]*6 for _ in range(4)]; O = I(np.zeros_like(D.l))
    S = [[[O]*6 for _ in range(6)] for _ in range(4)]
    for i in range(3):
        a, b = [k for k in range(3) if k != i]
        G[0][i] = 2*j[i]; G[1][i] = 2*j[i]*(q[a]+q[b]); G[2][i] = 2*j[i]*(q[a]*q[b])
        G[3][i] = 2*c*(j[a]*j[b]); G[3][3+i] = -2*sn*(j[a]*j[b])
        for m in range(3): G[m][3+i] = O
        for r in (i, 3+i):
            S[0][r][r] = I(2+0*D.l); S[1][r][r] = 2*(q[a]+q[b]); S[2][r][r] = 2*(q[a]*q[b])
        for m in (a, b):
            t = 3-i-m
            S[1][i][m] = 4*(j[i]*j[m]); S[2][i][m] = 4*(j[i]*j[m])*q[t]
            S[3][i][m] = 2*c*j[t]; S[3][3+i][3+m] = -2*c*j[t]
            S[3][i][3+m] = -2*sn*j[t]; S[3][3+i][m] = -2*sn*j[t]
    n = len(D.l); M = np.zeros((n, 6, 6)); R = np.zeros((n, 6, 6))
    for a in range(6):
        for b in range(a, 6):
            tot = v[0]*S[0][a][b]
            for i in range(1, 4): tot = tot + v[i]*S[i][a][b]
            for (i, k), h in ww.items():
                g = G[i][a]*G[k][b] if i == k else G[i][a]*G[k][b]+G[k][a]*G[i][b]
                tot = tot + h*g
            m = (tot.l+tot.h)/2; rad = up(np.maximum(tot.h-m, m-tot.l))
            M[:, a, b] = M[:, b, a] = m/4; R[:, a, b] = R[:, b, a] = rad/4
    ev = np.maximum(ev, opnorm_sym(M, R))
    gr = np.zeros_like(D.l)
    for i in range(3):
        re = v[0]*G[0][i]+v[1]*G[1][i]+v[2]*G[2][i]+v[3]*G[3][i]; im = v[3]*G[3][3+i]
        gr = np.maximum(gr, (re.sq()+im.sq()).sqrt().h/2)
    val = ilog(P[e()]) - 4*I(*c2)*x - 4*I(*c3)*D
    # truncation: Z>=1, Z_26>=1-T0, |Z'|<=sqrt3 Z, |Z''|<=3Z (unit Frobenius directions)
    k = 1/(1-T[0])*(1+1e-12)
    d1 = (T[1]+3**.5*T[0])*k*1.001; d2 = ((T[2]+3*T[0])*k + 2*3**.5*d1 + d1*d1)*1.001
    return ev+d2+1e-13, gr+d1*3**.5+1e-13, I(val.l-2*T[0]*k-1e-13, val.h+2*T[0]*k+1e-13)


def cover(r, c2, c3, e2, e1, vlo, vhi, L3, mode='rem', batch=6000, maxbox=12_000_000):
    """Prove, for all ||Y||_op<=r:  ||D^2Rem||<=e2, ||grad Rem||_op<=e1, vlo<=Rem<=vhi.
    Values are enclosed at box centres; the box is handled by (NOTES, Lemma 7)
      mode 'var' (c2=c3=0): ||D^2W(Y)|| <= ||D^2W(c)|| exp(2 sqrt3 d)   (no input needed)
      mode 'rem': ||D^2Rem(Y)|| <= ||D^2Rem(c)|| + L3 d,
    d = Frobenius radius of the box, |grad Rem|_F<=sqrt3 ||grad Rem||_op, and Taylor for Rem."""
    T = tails(r); ru = float(np.nextafter(r, 9)); s3 = 1.7320508075688776
    g = np.linspace(0, ru, 5); tg = np.linspace(0, 3.1415926536, 5)
    B = np.array([[a, A, b, Bb, c, C, t, u] for a, A in zip(g, g[1:]) for b, Bb in zip(g, g[1:]) for c, C in zip(g, g[1:])
                  for t, u in zip(tg, tg[1:]) if A >= Bb and Bb >= C])
    n = 0; mx = [0, 0, 9, -9]
    while len(B):
        cur, B = B[-batch:], B[:-batch]
        c = (cur[:, 0::2]+cur[:, 1::2])/2
        hw = np.maximum(cur[:, 1::2]-c, c-cur[:, 0::2])*(1+1e-14)
        # |Y-Yc|_F <= |dsigma| + |sigma| |dtheta|/3
        smax = np.sqrt((cur[:, [1, 3, 5]]**2).sum(1))
        d = (np.sqrt((hw[:, :3]**2).sum(1)) + smax*hw[:, 3]/3)*(1+1e-12)
        E2, E1, V = evaluate([I(c[:, i]) for i in range(3)], I(c[:, 3]), c2, c3, T)
        E2b = (E2*np.exp(2*s3*d) if mode == 'var' else E2 + L3*d)*(1+1e-13)
        E1b = (E1 + e2*d)*(1+1e-13)
        dv = (s3*E1*d + e2*d*d/2)*(1+1e-12)
        ok = (E2b <= e2) & (E1b <= e1) & (V.l-dv >= vlo) & (V.h+dv <= vhi)
        n += len(cur)
        mx = [max(mx[0], E2.max()), max(mx[1], E1.max()), min(mx[2], V.l.min()), max(mx[3], V.h.max())]
        if mx[0] > e2 or mx[1] > e1 or mx[2] < vlo or mx[3] > vhi: return dict(ok=False, boxes=n, violated=[float(m) for m in mx])
        bad = cur[~ok]
        if len(bad):
            k = np.arange(len(bad)); w = 2*hw[~ok]; w[:, 3] *= smax[~ok]/3
            a = w.argmax(1); mid = c[~ok][k, a]
            L, H = bad.copy(), bad.copy(); L[k, 2*a+1] = mid; H[k, 2*a] = mid
            N = np.concatenate([L, H])
            N = N[(N[:, 1] >= N[:, 2]) & (N[:, 3] >= N[:, 4])]      # boxes meeting s1>=s2>=s3
            B = np.concatenate([B, N])
        if n > maxbox: return dict(ok=False, boxes=n, left=len(B), last=cur[0].tolist())
    return dict(ok=True, boxes=n, proved=dict(hess=e2, grad=e1, rem_lo=vlo, rem_hi=vhi),
                largest_at_centres=[float(m) for m in mx], tails=T)


def rat(p, q):
    v = p/q; return float(np.nextafter(v, 0)), float(np.nextafter(v, 9))


if __name__ == '__main__':
    import time
    t = time.time(); print(cover(1.8, (0, 0), (0, 0), .33, .42, -.01, 2.0, None, 'var'), time.time()-t, flush=True)
    t = time.time(); print(cover(.5956, (0, 0), (0, 0), .2175, .125, -.01, .4, None, 'var'), time.time()-t, flush=True)
    t = time.time(); print(cover(1.8, rat(968, 12000), rat(79, 2400), .0745, .0165, -.0004, .0238, .87), time.time()-t)
