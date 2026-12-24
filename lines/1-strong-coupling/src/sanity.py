"""Independent NUMERICAL checks (floating point, Monte Carlo with fixed seed).  Nothing here is used in the proof."""
import json, os
import numpy as np
import cover as C
rng = np.random.default_rng(20261224)
T0 = [0., 0., 0.]


def haar(n):
    Z = rng.normal(size=(n, 3, 3))+1j*rng.normal(size=(n, 3, 3))
    q, r = np.linalg.qr(Z); d = np.einsum('nii->ni', r); q = q*(d/abs(d))[:, None, :]
    return q/np.linalg.det(q)[:, None, None]**(1/3)


def logZ(Y):
    J = Y/2; q = np.linalg.eigvalsh(J@J.conj().T).clip(0)
    X = [q.sum(), q[0]*q[1]+q[0]*q[2]+q[1]*q[2], q.prod(), 2*np.linalg.det(J).real]
    return np.log(sum(c*X[0]**j*X[1]**k*X[2]**l*X[3]**n for (j, k, l, n), c in CO))
CO = [(m, float(c)) for m, c in C.series.closed().items()]
U = haar(400000)
rt = lambda A: A.reshape(len(A), 9)
out = {}

# 1. one-link integral, gradient and covariance against Haar Monte Carlo; 2. cover.evaluate against finite differences
z = []; fd = []
for _ in range(6):
    G = rng.normal(size=(3, 3))+1j*rng.normal(size=(3, 3)); Y = G/np.linalg.norm(G, 2)*rng.uniform(.5, 1.8)
    w = np.exp(np.einsum('nij,ji->n', U, Y).real); z.append((w.mean()-np.exp(logZ(Y)))/(w.std()/len(w)**.5))
    s = np.sort(np.linalg.svd(Y)[1])[::-1]; th = abs(np.angle(np.linalg.det(Y)))
    c2, c3 = .968/12, .79/24
    f = lambda Y: logZ(Y)-c2*np.linalg.norm(Y)**2-c3*np.linalg.det(Y).real
    E = [np.eye(9)[k].reshape(3, 3)*p for k in range(9) for p in (1, 1j)]; h = 1e-3
    H = np.array([[(f(Y+h*a+h*b)-f(Y+h*a-h*b)-f(Y-h*a+h*b)+f(Y-h*a-h*b))/4/h/h for a in E] for b in E])
    g = np.array([(f(Y+h*a)-f(Y-h*a))/2/h for a in E]); Gm = (g[::2]+1j*g[1::2]).reshape(3, 3)
    I = C.I; e = C.evaluate([I(np.array([v])) for v in s], I(np.array([th])), (c2, c2), (c3, c3), T0)
    fd.append([abs(np.linalg.norm(H, 2)-e[0][0]), abs(np.linalg.norm(Gm, 2)-e[1][0]), abs(f(Y)-e[2].l[0])])
out['one_link_integral_MC_zscores'] = z
out['cover_vs_finite_difference_max_abs_error(hess,grad,value)'] = np.max(fd, 0).tolist()

# 3. spectral gap bound: Rayleigh quotients of random and class trial functions never below Lambda(a)
from spectral import Lambda_lower
a = .5956; lam = float(Lambda_lower(a)[0]); worst = 9
V = U[:200000]
for th in np.linspace(0, np.pi, 7):
    ph = np.exp(1j*th); tr = np.einsum('nii->n', V); w = np.exp(a*(ph*tr).real); w /= w.sum()
    # trial space: Re/Im tr V, tr V^2 (eigenphase functions): generalized Rayleigh quotient
    ev = np.linalg.eigvals(V[:50000]); ww = w[:50000]/w[:50000].sum()
    F = np.stack([ev.sum(1).real, ev.sum(1).imag, (ev**2).sum(1).real, (ev**2).sum(1).imag], 1)
    p = np.angle(ev); D = np.stack([-np.sin(p), np.cos(p), -2*np.sin(2*p), 2*np.cos(2*p)], 2); D -= D.mean(1, keepdims=True)
    M = F-(ww[:, None]*F).sum(0); Cv = (ww[:, None]*M).T@M; Di = np.einsum('n,nka,nkb->ab', ww, D, D)
    worst = min(worst, np.linalg.eigvals(np.linalg.solve(Cv, Di)).real.min())
out['gap_bound'] = dict(a=a, Lambda=lam, smallest_trial_Rayleigh_quotient=float(worst))

# 4. mixed derivative of one D-link term against the bound used in the row sum (beta=0.9), random + aligned links
t = .3; bd = 2*c2*t*t+9.66*c3*t**3+t*t*.0745; bs = 10*c2*t*t+30*c3*t**3+t*t*.0745+t*.0165
def su3():
    X = rng.normal(size=(3, 3))+1j*rng.normal(size=(3, 3)); X = X-X.conj().T; X -= np.trace(X)/3*np.eye(3); return X/np.linalg.norm(X)
def exp(X): w, v = np.linalg.eigh(-1j*X); return v@np.diag(np.exp(1j*w))@v.conj().T
md = ms = 0; h = 1e-2
for k in range(3000):
    eps = rng.choice([0, .3, 1, 5]); s = [exp(eps*su3()) for _ in range(6)]; X, Y_ = su3(), su3()
    if k % 3 == 0: Y_ = X
    if k % 3 == 1: Y_ = -X
    R = sum(s[2:]); m = lambda a, b: logZ(t*(exp(a*h*X)@s[0]+s[1]@exp(b*h*Y_)+R)); md = max(md, abs(m(1, 1)-m(1, -1)-m(-1, 1)+m(-1, -1))/4/h/h)
    R = sum(s[1:]); m = lambda a, b: logZ(t*(exp(a*h*X)@s[0]@exp(b*h*Y_)+R)); ms = max(ms, abs(m(1, 1)-m(1, -1)-m(-1, 1)+m(-1, -1))/4/h/h)
out['mixed_derivative(max found, bound)'] = dict(different_plaquette=[md, bd], same_plaquette=[ms, bs])

# 5. how much is lost: influence of linear test functions at the fully aligned configuration, exact conditional law
tr = lambda A: np.einsum('nii->n', A)
W = V[:4000]; one = np.eye(3)
Psi = np.array([6*logZ(t*(v+5*one)) for v in W]); w = np.exp(Psi-Psi.max()); w /= w.sum()
X = su3(); g = np.array([(logZ(t*(v+exp(h*X)+4*one))-logZ(t*(v+exp(-h*X)+4*one)))/2/h for v in W])
gs = np.array([(logZ(t*(v@exp(h*X)+5*one))-logZ(t*(v@exp(-h*X)+5*one)))/2/h for v in W])
f = np.einsum('nij,ji->n', W, X).real; cov = lambda a, b: (w*a*b).sum()-(w*a).sum()*(w*b).sum()
out['aligned_row_sum_linear_test_function'] = float(60*abs(cov(f, g))+6*abs(cov(f, gs)))
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../results/sanity.json'), 'w'), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
