"""Lemma 6: Lambda(a) <= spectral gap of exp(Re tr Vh + const) dV on SU(3) for every ||h||_op <= a.
J_a = diag(2 C2(p,q)) - (2a/3) * (3-adjacency + 3bar-adjacency) on nontrivial irreps (p,q).
Certified by Barta / Collatz-Wielandt on p+q<=L (non-positive off-diagonal, positive test vector, 256-bit balls)
and a 2x2 block bound for the tail."""
import numpy as np
from flint import arb, arb_mat, ctx


def Lambda_lower(a, L=16):
    old, ctx.prec = ctx.prec, 256
    try:
        a = arb(a)
        idx = {}
        for s in range(1, L+1):
            for p in range(s+1): idx[(p, s-p)] = len(idx)
        n = len(idx)
        nb = {R: [S for S in ((R[0]+1, R[1]), (R[0]-1, R[1]+1), (R[0], R[1]-1), (R[0], R[1]+1), (R[0]+1, R[1]-1), (R[0]-1, R[1])) if S in idx] for R in idx}
        cas = lambda p, q: arb(2*(p*p+q*q+p*q+3*p+3*q))/3
        J = arb_mat(n, n)
        for R, i in idx.items():
            J[i, i] = cas(*R)
            for S in nb[R]: J[i, idx[S]] = -2*a/3
        u = arb_mat(n, 1, [1]*n)
        for _ in range(25):                    # inverse iteration; J is an M-matrix so u stays positive
            u = J.solve(u); m = u[0, 0].mid()
            u = arb_mat(n, 1, [(u[i, 0]/m).mid() for i in range(n)])
        assert all(u[i, 0] > 0 for i in range(n))
        Ju = J*u
        lam = min((Ju[i, 0]/u[i, 0]).lower() for i in range(n))
        lam = arb(lam)
        # tail p+q>=L+1: 2C2 >= s^2/2+2s, hopping norm on the tail <= 4a, coupling between shells <= 4a/3
        s = L+1; T = arb(s*s)/2+2*s-4*a; b = 4*a/3
        res = (lam+T)/2 - (((T-lam)/2)**2+b*b).sqrt()
        return res.lower(), lam.lower()
    finally:
        ctx.prec = old


if __name__ == '__main__':
    for a in (0., .1, .5956, 1.):
        print(a, *(float(x) for x in Lambda_lower(a)))
