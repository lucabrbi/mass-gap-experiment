# Line 2: the Kogut-Susskind Hamiltonian

**Outcome.** An explicit volume-uniform gap at strong coupling, with a short proof and a window about 100 times
wider in the coupling ratio than the one explicit SU(3) bound we found. Certified gap curves for one and two
plaquettes. A clear statement of why none of this reaches the continuum. The Clay problem is untouched.

## Setup

Spatial lattice in d dimensions (d=3 is physical), G = SU(N) on each link, tr T^aT^b = 1/2 delta^ab. C_e = -Laplacian_e is
the quadratic Casimir (j(j+1) for SU(2), C_F=(N^2-1)/(2N) for the fundamental).

    H = (g^2/2) sum_e C_e + (2/g^2) sum_p (N - Re tr U_p) = (g^2/2) h + const,
    h = sum_e C_e - x sum_p Re tr U_p ,      x = 4/g^4

Only x and h matter below. (With 1/g^2 in front of the magnetic term instead, x = 2/g^4 and nothing else changes.)
Everything is in the gauge-invariant sector. Lattice spacing is 1. q = largest number of plaquettes on a link, so q = 2(d-1) in bulk.
"Lattice" means any open box, or a torus with all sides even and at least 4.

A finite-volume gap is automatically positive (compact resolvent, unique ground state). The informative content is
the size of the constant, its uniformity in volume, or its behaviour with g and L.

## Results

**Theorem A (PROVED; SU(N), d>=2, uniform in volume, strong coupling only).** Let c0 = 4 C_F = 2(N^2-1)/N and
x* = (N^2-1)^(3/2) / (4 q N^3). For 0 <= x <= x*, on every such lattice,

    gap(h) >= (c0/2) (1 + sqrt(1 - x/x*)).

For SU(2) the constant improves to x* = 3/(16q): gap(h) >= (3/2)(1 + sqrt(1 - 16qx/3)).
The same bound holds in every infinite-volume limit of the finite-volume ground states.

| group | d | x* | holds for g^2 >= | bound at x=0 (exact) | bound at x* |
|---|---|---|---|---|---|
| SU(2) | 2 | 0.09375 | 6.54 | 3 | 1.5 |
| SU(2) | 3 | 0.046875 | 9.24 | 3 | 1.5 |
| SU(3) | 2 | 0.10475 | 6.18 | 16/3 | 8/3 |
| SU(3) | 3 | 0.05237 | 8.74 | 16/3 | 8/3 |

**Theorem A2 (CERTIFIED, same setting, SU(2)).** Treating second order explicitly extends the window to
x <= 0.1123 (d=2, g^2 >= 5.97) and x <= 0.0537 (d=3, g^2 >= 8.64), with gap(h) >= 1.54 at the end.

**Theorem B (PROVED formula, CERTIFIED numbers; SU(2), even torus L>=4, uniform in volume).** With m=<chi_p>,
t=<chi_p^2>-1 in the ground state, gap(h) <= (3-t)/(1+t-m^2); m and t are bounded by one-plaquette eigenvalues.

Two-sided, all even tori L>=4 and their infinite-volume limits:

| qx | A2 lower, d=2 | A2 lower, d=3 | B upper, d=2 and 3 |
|---|---|---|---|
| 0.01 | 2.9598 | 2.9597 | 3.0171 |
| 0.05 | 2.7950 | 2.7936 | 3.1000 |
| 0.10 | 2.5748 | 2.5677 | 3.2409 |
| 0.15 | 2.3233 | 2.3012 | 3.4321 |
| 0.20 | 1.9834 | 1.9027 | 3.6874 |

**Theorem C (one SU(2) plaquette, every coupling).** PROVED: with b=(-5+sqrt(25+16x))/4 and
r = 2 sqrt(x)/(3/2+sqrt(25/4+4x)),

    gap(h1) >= 5b - 2x + (3+sqrt(9+16b^2))/2 + max(0, 2x - (3/2)sqrt x) r   for all x >= 0,

which equals 3 at x=0 and is >= 4 sqrt x - 7.6875 (x >= 9/16), the correct leading order at weak coupling.
CERTIFIED: two-sided enclosure on all of 0 <= x <= 674 with relative width at most 7.3% (about 1e-9 or better at grid points).
Together: gap(h1) >= 2.999 for every x >= 0, and in units of H (multiply by g^2/2 = 1/sqrt x) gap(H1) >= 2.93 for every g > 0.
The spectrum itself is a Mathieu problem and is classical.

**Result D (CERTIFIED; two SU(2) plaquettes sharing a link).** Two-sided enclosure for all 0 <= x <= 46.1 (g^2 >= 0.59),
relative width at most 9%; gap(h) >= 2.997 and gap(H) >= 2.75 there. Not covered: x > 46.1, where only the limit in E is known.

| x | one plaquette gap(h) | two plaquettes gap(h) | two: ratio to weak-coupling law 2 sqrt(3x) |
|---|---|---|---|
| 1 | 3.42628 | 3.35458 | 0.968 |
| 5 | 7.49626 | 6.96531 | 0.899 |
| 25 | 18.67641 | 16.65642 | 0.962 |

(Certified lower bounds, rounded down. The upper bounds agree to about 1e-6 or better; grid intervals are in `results/`.)

**Proposition E (PROVED given Simon's semiclassical theorem; SU(2), open L1 x L2 box of plaquettes, d=2).**

    lim_{g->0} gap(H) = 2 sqrt(mu),   mu = 4 - 2cos(pi/(L1+1)) - 2cos(pi/(L2+1)).

So the limit is 4 for one plaquette, sqrt(12)=3.464 for two, tends to 2 sqrt 2 for an infinitely long ladder, and behaves as
2 sqrt 2 pi/(L+1) -> 0 for L x L (1.748 at L=4, 0.522 at L=16, 0.137 at L=64).
Hence **no positive lower bound on gap(H) can hold for all g and all L at once**. This is expected: the
physical gap in lattice units must vanish as g -> 0. What would matter is a bound such as gap(H) >= c g^2 (d=2) or
c exp(-const/g^2) (d=3) uniform in L, and no method here gives one.

## Proof of Theorem A

*Ground state as an exponential.* For smooth phi put Gamma(f,k) = sum_e grad_e f . grad_e k = (1/2)(fCk + kCf - C(fk)), C = sum_e C_e.
Then h e^phi = e^phi (C phi - Gamma(phi,phi) - x sum Re tr U_p). If phi is real and gauge invariant and, P removing the constant part,

    F = x sum_p Re tr U_p + P Gamma(phi,phi),   F = C phi,                         (1)

then e^phi > 0 is an eigenfunction, hence the ground state, and h - E0 is conjugate to C - 2 Gamma(phi, .).

*Norm.* Write f(U) = sum_J tr(pi_J(U) M_J), J running over irreps of G^links, and ||f|| = sum_J ||M_J||_1 (trace norm; the Fourier algebra norm).
It is submultiplicative, additive over J, and components of a product are obtained by compressing M_J (x) M_K, which only lowers trace norms.
The lattice is bipartite. Orient every link from its even to its odd end (this leaves C unchanged). Gauge invariance then says
M_J maps vectors invariant under the gauge group of the even sites to vectors invariant under that of the odd sites.
Re tr U_p has norm N^2 (each plaquette corner contributes a contraction vector of norm sqrt N).

*Key lemma.* For gauge-invariant f_J, k_K and a link e,

    ||Gamma_e(f_J,k_K)|| <= E(J_e,K_e) ||f_J|| ||k_K||,  E(j,k) = sum_L |c_j+c_k-c_L|/2 . dim(L)mult/(d_j d_k) <= sqrt(c_j c_k / dim G).

Proof. By singular value decomposition take M_J = |xi><eta|, M_K = |xi'><eta'|. Link e has exactly one even end v and one odd end.
eta is invariant under the gauge group at v, and e is a single factor there, so its reduced density matrix on V_{J_e} commutes with an irreducible
representation, hence is 1/d_j. Same for the others. So the weight of channel L on e is exactly dim(L)mult/(d_j d_k) on both sides, and
||P_L M_J(x)M_K P_L||_1 = ||P_L xi xi'|| ||P_L eta eta'|| is that weight. Gamma_e multiplies channel L by (c_j+c_k-c_L)/2 = -(T_J.T_K).
For the last step use Cauchy-Schwarz and tr T^aT^b/d = c delta^ab/dim G. QED

*Weights.* Let cm = C_F be the smallest nonzero Casimir and u(k) = sqrt(c_k/(cm dim G)). Then E(j,k) <= c_j u(k) for j != 0.
For SU(2) the exact supremum is u(k) = (4/3)k(k+1)/(2k+1): for j=1/2 this is an equality, and for j>=1 the bound sqrt(c_j c_k/3)/c_j <= sqrt(c_k/6)
is smaller since sqrt(c_k)/(2k+1) >= sqrt(3)/4. In both cases u increases and u(L) <= u(j)+u(k) for L in j(x)k.
(General: c_L <= c_j+c_k+2(lambda,mu) <= (sqrt c_j+sqrt c_k)^2. SU(2): with a=2j+1, b=2k+1 >= 2 it reads 1/a+1/b <= 1+1/(a+b-1).)
Set N(phi) = sup_e sum_J u(J_e) ||phi_J||. Summing the lemma over links gives

    ||Gamma(phi,f)|| <= N(phi) ||Cf||,                                              (2)
    N(Gamma(phi,chi)) <= N(C phi) N(chi) + N(phi) N(C chi).                          (3)

*Lowest electric energy.* If J != 0 is gauge invariant, its support has no site of degree 1, so it contains a cycle, of length at least 4:
sum_e c(J_e) >= 4 C_F = c0. Hence N(phi) <= N(C phi)/c0 on functions without constant part.

*Fixed point.* N(x sum_p Re tr U_p) <= K = x q N^2 u(F). By (3) the map (1) satisfies n -> K + (2/c0) n^2 and has Lipschitz constant (4/c0) n.
It contracts the ball of radius n = (c0/4)(1 - sqrt(1-8K/c0)) when 8K/c0 < 1. The solution is real by uniqueness and smooth by elliptic regularity
(finite volume). N(phi) <= n/c0.

*Gap.* Let f be a nonconstant gauge-invariant eigenfunction, Cf - 2 Gamma(phi,f) = z f, z>0, and f' its nonconstant part. Applying P,
||Cf'|| <= (z/c0) ||Cf'|| + 2N(phi) ||Cf'||, so z >= c0 - 2n = (c0/2)(1+sqrt(1-8K/c0)). Inserting u(F) = 1/sqrt(N^2-1), or 1/2 for SU(2), gives A.
The endpoint x = x* follows by continuity of eigenvalues in finite volume. QED

*Infinite volume.* The gap says int Gamma(f,f) dmu >= gap Var_mu(f), mu = ground state squared, for local smooth gauge-invariant f. Both sides pass to
weak limits of mu, with the same constant.

*Theorem A2.* Use phi1 = (x/3) sum chi_p and C phi2 = P Gamma(phi1,phi1), with exact norms. The same plaquette gives -chi_1(U_p), norm 9, C=8.
Two plaquettes sharing a link split into spin 0 on it (weight 3/4, norm 4, C=9/2) and spin 1 (weight -1/4, norm 12, C=13/2). Then (3) bounds the residual rho and
the linear part a, and eta = rho + a eta + (2/3) eta^2 is solved in ball arithmetic (`bounds.py: thmA2`). gap >= 3(1 - 2N(phi)).

## Proof of Theorem B

Use f = chi_p in the variational inequality: Gamma(chi_p,chi_p) = 4 - chi_p^2, so gap <= (4-<chi^2>)/(<chi^2>-m^2). On the torus
sum_e C_e = sum_p (1/q) sum_{e in p} C_e, so E0(x,s) of h + s sum_p chi_1(U_p) is at least |P| eps(x,s), where eps is the bottom of
n(n+2)/q - x chi + s chi_1 on one plaquette (its ground state is a class function). E0 is concave, E0(0,0)=0 and E0(x,0)<=0. Slopes of concave functions give, for any s>0,

    0 <= m <= -eps(x+s,0)/s,     t >= eps(x,-s)/s.

By symmetry all plaquettes are equivalent. eps is certified with the truncation below. QED

## Proof of Theorem C

h1 = -d^2/dy^2 - 1 - 2x cos y on (0,pi), Dirichlet, levels n(n+2) at x=0. Let z = cos y and f = sin y exp(bz)(z-z0), where z0 in (0,1) is a root of 2bz^2+3z-2b.
Then h1 f/f = -b^2 + b^2 z^2 + (5b-2x)z + 2b/z0. Inserting a wall at the node of f interlaces eigenvalues, and Barta's inequality on each side gives E1 >= inf h1f/f.
With 2b^2+5b = 2x the infimum is at z=1. For E0 take sin y exp(az), a = sqrt x: h1f/f = -a^2+a^2z^2+(3a-2x)z, and <1-z^2> = 3<z>/(2a), so
E0 <= -(2x-3a/2)<z>. Here <z> = I2(2a)/I1(2a) >= l(2a), l(t) = t/(3/2+sqrt(25/4+t^2)): the ratio solves r' = 1-3r/t-r^2, and l' <= 1-3l/t-l^2
reduces to 3/2 + 25/(4R) <= 4 with R = sqrt(t^2+25/4) >= 5/2, with equal slopes 1/4 at 0. Also E0 <= 0.
For large x use b >= sqrt x - 5/4 and r >= 1 - 3/(4 sqrt x) - 25/(32x). QED

## Certified numerics (C, D)

* Truncated matrices alone give upper bounds only. For lower bounds, let Q be the discarded spin networks and V the plaquette term (norm <= v). Then
  2|<Pu,VQu>| <= v(|P_b u|^2+|Qu|^2), P_b = states coupled to Q. So h >= (PhP - v P_b) + (min_Q C - 2v), and the second block lies above the eigenvalues used (asserted in code).
* Two-plaquette matrix elements are squares of spin-1/2 6j symbols in exact rational form.
* Eigenvalues: floating diagonalisation, then residual and orthogonality defect in 100-bit ball arithmetic (Ostrowski and Weyl).
* No coupling is skipped: E0 and E0+E1 are concave in x, so chords bound them below and extended neighbouring chords above, on whole intervals.
  Near x=0 the symmetry x -> -x supplies the missing neighbour.

## Proof of Proposition E

In a maximal-tree gauge the box has SU(2)^(number of plaquettes) and a residual global SU(2). The box is simply connected, so the magnetic term has its unique minimum
at the trivial connection, and it is nondegenerate. Near it 2 - tr U_p = |(DA)_p|^2/4, so H is a set of colour-triplet oscillators with omega^2 = mu, mu an eigenvalue of D D^T
(4 on the diagonal, -1 between neighbouring plaquettes up to orientation). One quantum is not a colour singlet; the lowest singlet has two quanta in the softest mode: 2 omega_min.
Simon's theorem (B. Simon, 1983, semiclassical analysis of low-lying eigenvalues; cited from memory, not opened) turns this into the limit. On a torus flat connections form a continuum (torons), so this argument does not apply.

## Literature

Opened as pages: 2503.15539v3, 2611.11534 (in part), the Lean 4 page, Yarotsky, and the abstracts of 2611.39042, 2610.06272, 2607.04247.
Seen only through search summaries: 2307.11829, 2204.12737, 2508.00061. Pages were read through a summarising tool, so check quoted constants against the PDFs before publishing.

* [Mathieu solution of one plaquette and a mixed basis](https://arxiv.org/pdf/2307.11829): known; we use it only as calibration.
* [arXiv:2503.15539v3](https://arxiv.org/html/2503.15539v3): preprint, SU(3), d=3, H = a sum L_e + b sum(1-F_p): volume-uniform gap >= 8a/3 for b/a <= 1/648.
  In that notation x = b/(3a), so Theorem A gives gap >= (8a/3)(1+sqrt(1-x/x*)) >= 8a/3 for b/a <= 0.157, about 101 times larger. **So a volume-uniform explicit bound is not new; the size of the constant and the method are what we did not find.**
* [arXiv:2611.11534](https://arxiv.org/html/2611.11534): preprint, SU(2): a gap bound for every finite box and coupling that decays exponentially with volume, and a certified one-plaquette benchmark. We could read only part of the text, so we do not claim that certified one-plaquette gaps are new.
* [Lean 4 project](https://github.com/lluiseriksson/sun-strong-coupling-mass-gap-lean4): Euclidean-type transfer operator, beta <= (1/4)log(393/392). Different object, so no direct comparison.
* [Yarotsky](https://ar5iv.labs.arxiv.org/html/math-ph/0412040): general stability theorem, constants not explicit.
* [Shen, Zhu, Zhu](https://arxiv.org/pdf/2204.12737): Euclidean lattice, explicit window, Bakry-Emery method. [Shen 2026](https://arxiv.org/abs/2611.39042): anisotropic Euclidean lattice.
* [Truncation errors](https://arxiv.org/html/2508.00061v1), [ground-state bounds for Z2](https://arxiv.org/abs/2610.06272), [guaranteed Galerkin lower bounds](https://arxiv.org/abs/2607.04247): related tools.

Writing the ground state as an exponential of local terms is the Kirkwood-Thomas idea, and is old. We did not find in the literature: the Fourier-algebra norm with the maximally mixed link lemma,
the closed form in Theorem A, Theorem B, the all-coupling closed form in Theorem C, or enclosures over an interval of couplings for two plaquettes. The search was a handful of queries, not a survey.

## Checks

`test_hamiltonian.py`: Mathieu values from scipy; larger cutoffs; a Haar-sampling check of a matrix element; the channel lemma on the two-plaquette graph for spins up to 5/2, and the norms 4 and 12;
the supremum u(k); the fixed point solved for one plaquette, with its norm below the proof's bound and its energy equal to the Mathieu energy; A and A2 below certified gaps (q=1,2);
SU(3) one-plaquette gap above Theorem A; Theorem C against enclosures; no holes in the coupling covers.

U(1) test: the method also gives a strong-coupling gap for U(1), as it should. It stops at a finite x, so there is no conflict with massless weak-coupling U(1).

## What failed or was dropped

* First norm estimate: sending all links the same way round gives a plaquette norm 16 instead of 4 and a window 16/3 times smaller than the final one (x* = 9/(256q) after the first refinement). Bipartite orientation and gauge invariance repaired it.
* Bakry-Emery on the ground-state measure: starts from 1/2 instead of 3 at x=0, since it does not see gauge invariance, and needs volume-uniform Hessian control. Dropped after an estimate.
* Knabe or martingale criteria: h is not frustration free. After the exponential transform it is, but the local terms then depend on phi, whose control is the real problem. Not pursued.
* Explicit bound for two plaquettes at x > 46, and any certified 2x2 or torus system: not done.
* The channel test was first written as an equality; it is only an inequality in general, as the proof says. The test was corrected.

## Where it stops

The bounds need the electric term to dominate. In d=3 that means g^2 >= 8.6, and the continuum limit is g -> 0. The true loss in Theorem A is large: at the end of the window
the lower bound is 1.5 while the upper bound is 3.6. At weak coupling Proposition E shows the finite-box gap is that of two free gluons in a box, about 1/L, and says nothing about the dynamical mass.
To see the mass one needs L large compared with a correlation length that itself diverges as g -> 0. Nothing here survives a -> 0.

## Reproduce (from the project root, about 25 s)

    .venv/bin/python lines/2-hamiltonian/src/run_all.py
    .venv/bin/python -m pytest -q lines/2-hamiltonian
