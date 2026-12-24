"""One-link integral of SU(3):  Z(J)=int_{SU(3)} exp(tr JU + tr J*U*) dU.
Exact rational check that the closed form
   sum 2 x^j y^k z^l D^n / ((j+2k+3l+n+2)! (k+2l+n+1)! j! k! l! n!)
(x,y,z = elementary symmetric functions of JJ*, D = 2 Re det J) agrees, through total degree DEG in J,
with the Schur-function expansion, which is proved in NOTES.md (Lemma 5)."""
from fractions import Fraction as Q
from math import factorial as f
from collections import defaultdict
import itertools
DEG = 26


def closed():
    return {(j, k, l, n): Q(2, f(j+2*k+3*l+n+2)*f(k+2*l+n+1)*f(j)*f(k)*f(l)*f(n))
            for j in range(DEG//2+1) for k in range(DEG//4+1) for l in range(DEG//6+1) for n in range(DEG//3+1)
            if 2*j+4*k+6*l+3*n <= DEG}


def mul(a, b):
    r = defaultdict(Q)
    for m, c in a.items():
        for n, e in b.items():
            r[tuple(i+j for i, j in zip(m, n))] += c*e
    return r


def add(a, b, s=1):
    r = defaultdict(Q, a)
    for n, e in b.items(): r[n] += s*e
    return r


def schur(mu):
    """s_mu(e1,e2,e3) for 3 variables by the dual Jacobi-Trudi formula: s_mu = e3^m3 * s_(mu1-mu3,mu2-mu3);
    the two-row remainder via complete symmetric h: s_(a,b)=h_a h_b - h_{a+1} h_{b-1}."""
    a, b, c = mu[0]-mu[2], mu[1]-mu[2], mu[2]
    s = add(mul(h(a), h(b)), mul(h(a+1), h(b-1)), -1)
    return mul(s, {(0, 0, c, 0): Q(1)})


_h = {}
def h(n):
    if n < 0: return {}
    if n == 0: return {(0, 0, 0, 0): Q(1)}
    if n not in _h:
        r = mul({(1, 0, 0, 0): Q(1)}, h(n-1))
        r = add(r, mul({(0, 1, 0, 0): Q(1)}, h(n-2)), -1)
        _h[n] = add(r, mul({(0, 0, 1, 0): Q(1)}, h(n-3)))
    return _h[n]


def character():
    # p_k = det^k + conj(det)^k ,  p_k = D p_{k-1} - z p_{k-2}
    p = [{(0, 0, 0, 0): Q(2)}, {(0, 0, 0, 1): Q(1)}]
    for k in range(2, DEG//3+1):
        p.append(add(mul({(0, 0, 0, 1): Q(1)}, p[-1]), mul({(0, 0, 1, 0): Q(1)}, p[-2]), -1))
    tot = defaultdict(Q)
    van = lambda l: (l[0]-l[1])*(l[0]-l[2])*(l[1]-l[2])
    for n in range(DEG//2+1):
        for m3 in range(n//3+1):
            for m2 in range(m3, (n-m3)//2+1):
                mu = (n-m2-m3, m2, m3)
                l = (mu[0]+2, mu[1]+1, mu[2])
                dim = Q(van(l), 2)
                S = schur(mu)
                c = lambda l: Q(van(l), f(l[0])*f(l[1])*f(l[2]))
                for k in range((DEG-2*n)//3+1):
                    w = c(l)*c(tuple(i+k for i in l))/dim
                    P = {(0, 0, 0, 0): Q(1)} if k == 0 else p[k]
                    for m, v in mul(S, P).items(): tot[m] += w*v
    return {m: v for m, v in tot.items() if v}


def verify():
    return closed() == character()


if __name__ == '__main__':
    print('closed form == Schur expansion through degree', DEG, ':', verify())
