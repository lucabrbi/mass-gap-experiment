"""Volume-uniform bounds (Theorems A, A2, B) and the one-plaquette closed form (Theorem C)."""
from flint import arb
from core import one_plaq, lo, up

def thmA(x, q):
    """SU(2): gap(h) >= 3/2 (1+sqrt(1-16 q x/3)) for x <= 3/(16q); None outside"""
    D = 1 - arb(16) * q * arb(x) / 3
    if not D >= 0: return None
    return arb(3) / 2 * (1 + D.sqrt())

def thmA_suN(x, q, N):
    """SU(N): c0/2 (1+sqrt(1-x/x*)), c0=2(N^2-1)/N, x*=(N^2-1)^{3/2}/(4 q N^3)"""
    c0 = arb(2 * (N * N - 1)) / N
    xs = arb(N * N - 1)**1.5 / (4 * q * N**3)
    D = 1 - arb(x) / xs
    return (c0 / 2 * (1 + D.sqrt()) if D >= 0 else None), xs, c0

def thmA2(x, q):
    """second-order version, SU(2); None if the contraction condition is not verified"""
    x = arb(x); u1 = arb(8) / 9; h = arb(1) / 2; f = x * x / 9
    A1 = 2 * q * x; B1 = A1 / 3
    # (coefficient*norm*u, casimir) for the three families of terms in P Gamma(phi1,phi1)
    fam = [(q * u1 * 9, arb(8)),                                   # same plaquette: -chi_1(p), norm 9
           (arb(q * (q - 1)) / 2 * 2 * u1 * 3, arb(13) / 2),       # pair glued on e itself, spin-1 channel
           (3 * q * (q - 1) * 2 * h * 3, arb(9) / 2),              # pair glued on another link, spin-0 channel
           (3 * q * (q - 1) * 2 * h * 3, arb(13) / 2)]             # same, spin-1 channel
    A2 = f * sum((a for a, c in fam), arb(0)); B2 = f * sum((a / c for a, c in fam), arb(0))
    rho = 2 * (A1 * B2 + B1 * A2) + 2 * A2 * B2
    a = 2 * ((A1 + A2) / 3 + B1 + B2)
    if not a < 1: return None
    D = (1 - a)**2 - arb(8) / 3 * rho
    if not D >= 0: return None
    eta = ((1 - a) - D.sqrt()) * 3 / 4
    return 3 * (1 - 2 * (B1 + B2 + eta / 3))

def thmB(x, q):
    """upper bound on the gap on every even torus L>=4, q=2(d-1):  (3-t)/(1+t-m^2)"""
    x = arb(x)
    m = min(up(-arb(one_plaq(x * (1 + arb(s)), q=arb(q), k=1)[0]) / (x * arb(s))) for s in (0.7, 1.0, 1.4))
    t = max(lo(arb(one_plaq(x, q=arb(q), s=-(x * arb(r)), k=1)[0]) / (x * arb(r))) for r in (1.0, 1.6, 2.4))
    den = 1 + arb(t) - arb(m)**2
    return (3 - arb(t)) / den if den > 0 else None

def thmC(x):
    """one plaquette, every x>=0: lower bound on the gap of h1"""
    x = arb(x)
    b = (-5 + (25 + 16 * x).sqrt()) / 4                    # 2b^2+5b=2x
    E1 = 5 * b - 2 * x + (3 + (9 + 16 * b * b).sqrt()) / 2
    a = x.sqrt()
    if x == 0: return arb(3)
    r = 2 * a / (arb(3) / 2 + (arb(25) / 4 + 4 * a * a).sqrt())   # <= <z>
    return E1 + (2 * x - 3 * a / 2) * r if 2 * x >= 3 * a / 2 else E1   # E0<=0 always
