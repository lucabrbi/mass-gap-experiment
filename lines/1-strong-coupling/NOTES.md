# Line 1: an explicit strong-coupling mass gap for 4D SU(3) lattice Yang-Mills up to beta = 0.90

**Scope.** Lattice only, spacing fixed, gauge group SU(3), dimension 4, infinite volume, strong coupling.
Nothing here survives the continuum limit (beta -> infinity). The Clay problem is untouched.

Normalisation: weight `exp(-S)`, `S = beta * sum_p (1 - Re tr U_p / 3)`, each unoriented plaquette once
(this is the usual `beta_W = 6/g^2`). Put `t = beta/3`, so a plaquette contributes `exp(t Re tr U_p)`.

## 1. Question and what is known

How large can beta be with a complete, explicit proof of a mass gap?
Everything below is converted to our beta (`beta = N^2 beta'` for the 't Hooft-scaled `beta'`).

| Source | Status | SU(2) | SU(3) |
|---|---|---|---|
| Osterwalder-Seiler 1978, Seiler 1982 (cluster expansion) | refereed; **not opened by us** | we found no explicit number quoted | same |
| [Shen-Zhu-Zhu](https://arxiv.org/abs/2204.12737), `beta' < 1/(16(d-1))` | refereed | 1/12 | 3/16 = 0.1875 |
| [Total-variation Dobrushin preprint](https://www.alphaxiv.org/abs/2612.dobrushin-criterion-su2-lattice-yang-mills.pdf) | unrefereed | 0.1310 (exact for that criterion) | 0.2328 |
| [Rajabu](https://zenodo.org/records/23691339): line gauge + exact decimation, chordal W1 | unrefereed | 0.419 in that version; the record's newest version (v2.4, 20 Dec 2026, [record 25434121](https://zenodo.org/records/25434121)) announces **0.81379** by a strand-packet expansion | not treated |
| [Bhattacharjee et al., Zenodo 4.31.0](https://zenodo.org/records/23895262): line ("forest") gauge + plaquette blocks | unrefereed | 0.351 | 0.77 |
| [same group, v7](https://hexagonmath.org/2610.00341v7) | unrefereed | 0.348 | 0.52 by hand proof; 0.77 by computation; says the route stops near 0.77-0.78 |
| **Here (Theorem 1)** | unrefereed, computer-assisted | no improvement | **0.90** |

[Shen 2026](https://arxiv.org/abs/2611.39042) treats anisotropic couplings with non-explicit constants. We did not check the
proofs of the unrefereed entries. We read their text or their record pages, not their code. A search result also
described a GitHub repository claiming an SU(3) lattice gap at beta = ln 8 = 2.08; the page was not available (404) on 24 Dec 2026,
so we have not assessed it. If it is correct, 0.90 is not the largest claimed threshold.

**What is not new here:** the line gauge, integrating out a second line class (Rajabu, for SU(2)), Wasserstein-Dobrushin
uniqueness, and the passage to the transfer matrix. **What we did not find in the literature:** the decimated argument for
SU(3); the threshold 0.90; and the three SU(3)-specific steps that make it work, namely Lemma 3 (the cubic term is linear in
each link), Lemma 5 (an irrep-norm bound that turns the one-link spectral gap into the lowest eigenvalue of an explicit
matrix) and the fitted remainder of Lemma 4. This field moved weekly in autumn 2026, so an unseen overlap is possible.

## 2. Result

**Theorem 1 (CERTIFIED: complete proof below, five constants by rigorous computation).**
Let 0 < beta <= 0.90, G = SU(3), d = 4.
1. All infinite-volume Gibbs (DLR) states of the Wilson action agree on bounded gauge-invariant local observables.
2. For gauge-invariant Lipschitz local F, G at coordinate distance n (maximum over coordinates),
   `|<FG> - <F><G>| <= C(F,G) exp(-m n)`, with C independent of n and of volume, and
   `m(beta) >= -(1/2) log alpha(beta)`, `alpha(beta) <= (beta/0.9) * 0.98850`. So `m >= (1/2) log(0.9/beta) + 0.0057`.
3. The transfer matrix T of the reconstructed gauge-invariant Hilbert space satisfies
   `spec(T restricted to vacuum complement)` in `[-e^{-m}, e^{-m}]`: a unique vacuum and a gap at least m in lattice units.

Sharper certified values from separate runs with constants tuned to each beta:

| beta | alpha <= | gap m >= | boxes | seconds |
|---|---|---|---|---|
| 0.2 | 0.02219 | 1.9041 | 626177 | 51 |
| 0.4 | 0.10162 | 1.1432 | 3068596 | 222 |
| 0.6 | 0.30109 | 0.6001 | 4233109 | 279 |
| 0.8 | 0.66812 | 0.2016 | 3807014 | 297 |
| 0.9 | 0.98850 | 0.0057 | 5898000 | 447 |

At beta = 0.90 the bound is positive but tiny. It is a proof of a gap, not an estimate of its size: the leading strong-coupling
value is `-4 log(beta/18)`, about 12 at beta = 0.9.

## 3. Proof

Metric: `|X|^2 = tr X*X` on su(3), `|A|` Frobenius, `||A||` operator norm; geodesic distance on SU(3).
The Laplacian acts on an irrep (p,q) as `-2 C2`, with `2 C2 = (2/3)(p^2+q^2+pq+3p+3q)`: 8/3 for the fundamental.
`diam SU(3) = D0 <= 5.14`.

### Step 1. Gauge fixing (PROVED, incidences by exhaustive check, `src/geometry.py`)
There are 2-periodic sets F, D of straight lattice lines such that every site lies on exactly one F-line and every
plaquette contains exactly one F-link, one D-link and two others ("kept" links, K). Every D-link meets 12 distinct
kept links, every kept link meets 6 distinct D-links, and two kept links sharing a D-link have midpoints differing by at most 2
in every coordinate. For a kept link there are 66 (D-link, other kept link) pairs, 6 of them inside a common plaquette.

F-lines are disjoint and infinite. For a configuration U define g along each F-line by g = 1 at a base site and the
recursion that makes the transformed F-links equal to 1. This is a measurable map using only F-links. Let mu be any DLR state.
Conditionally on the F-links and all links outside a finite set A of non-F links, the links in A have density `exp(-S)`
with respect to Haar measure; the map multiplies them left and right by fixed group elements, which preserves Haar
measure and S. So the image of mu is a DLR state of the model with F-links set to 1, and gauge-invariant observables have the same
expectation. Hence uniqueness and decay for the fixed model give parts 1 and 2 for every DLR state, including torus limits.
(No finite-volume gauge fixing on a torus, where a line closes up, is ever used.)

### Step 2. Exact decimation (PROVED)
No plaquette has two D-links, so given K the D-links are independent. A D-link sees `exp(t Re tr U M)`, where `M` is a sum of six
matrices `s_1..s_6` in SU(3), each a product of two kept links or inverses (cyclicity and `Re tr A = Re tr A*`). With
`W(Y) = log int exp(Re tr UY) dU`, the kept links form a finite-range Gibbs state with density `exp( sum_{D-links} W(t M) )`,
and `||tM|| <= 6t = 2 beta =: r`.

### Step 3. Splitting W
**Lemma 3 (PROVED).** Write `W(Y) = c2 |Y|^2 + c3 Re det Y + Rem(Y)`, for any constants c2, c3 > 0. Fix all kept links but one, V.
Then for each D-link meeting V, `c2|tM|^2 + c3 Re det(tM)` equals `const + Re tr(V B)` (or the same with V^{-1}), exactly.
*Proof.* `M = s + R`, s containing V, R the sum of the other five. `|s+R|^2 = 3 + |R|^2 + 2 Re tr(R* s)`. And
`det(s+R) = 1 + tr(adj(s) R) + tr(s adj(R)) + det R`, with `adj(s) = s^{-1} = s*`, so `Re tr(s* R) = Re tr(R* s)`. QED
With `||R|| <= 5`, `||adj R|| <= 25`: `||B|| <= 10 c2 t^2 + 30 c3 t^3`. Summing over 6 D-links, the law of V given the rest is
`mu = exp( Re tr(Vh) + E(V) ) dV / Z`, `||h|| <= a := 6(10 c2 t^2 + 30 c3 t^3)`, `osc E <= 6 osc(Rem)`.

**Lemma 4 (PROVED): mixed derivatives.** Move another kept link V' along a unit-speed geodesic, and let g(V) be the derivative of
the exponent coming from one D-link meeting both. Then `g = Re tr(V delta) + const + g_rem(V)` (or with V^{-1}), where, with
`e2 = sup ||D^2 Rem||`, `e1 = sup ||grad Rem||` over `||Y|| <= r`:
* different plaquettes: `|delta| <= 2 c2 t^2 + 9.66 c3 t^3`, `|grad g_rem| <= t^2 e2`;
* same plaquette: `|delta| <= 10 c2 t^2 + 30 c3 t^3`, `|grad g_rem| <= t^2 e2 + t e1`.

*Proof.* Different: `M = s + s' + Q`, Q a sum of four. The quadratic part gives `2 c2 t^2 Re tr(s* s'Y)`, |Y| = 1, Y in su(3).
In det M the terms containing both s and s' are the trilinear `T(s,s',s_j)` for the four j, and `tr(s^{-1}s')`, `tr(s'^{-1}s)`.
The last two contribute at most 1 each. For T multiply by `s_j^{-1}`: `d^2 det(1)[A,B] = tr A tr B - tr AB = tr(A(b - B))`, b = tr B,
`|b - B|^2 = 3|b|^2 - 2|b|^2 + |B|^2 = |b|^2 + 1`, and |b| is at most the trace norm of a unit traceless anti-Hermitian Y,
which is `2 max|y_i| <= 2 sqrt(2/3)`. So each j gives at most `sqrt(11/3)`; `4 sqrt(11/3) + 2 = 9.6594 <= 9.66`.
Same: s contains V and V', `s -> sY'`-type motion; `2 c2 t^2 Re tr(R* s)` gives `|delta| <= 2*5 c2 t^2`; `tr(s adj R)` gives at most 25 and
`tr(s^{-1}R)` at most 5. The remainder: `D^2 Rem(tXs, tsY)` and, only when both move the same s, `t <grad Rem, XsY>`,
with `|Re tr(G* XsY)| <= ||G|| |X||Y|`. QED

**Certified constants (CERTIFIED, `src/cover.py`).** W is a function of singular values and arg det, since it is
invariant under SU(3) x SU(3). It equals log of the series
`Z = sum 2 x^j y^k z^l D^n / ((j+2k+3l+n+2)!(k+2l+n+1)! j!k!l!n!)`, x,y,z the elementary symmetric functions of `JJ*`, `D = 2Re det J`, `J = Y/2`.
We do not rely on the literature for this. For irreps of U(3), `exp(tr JU) = sum_l c_l s_l(JU)` with `c_l = f_l/|l|!`; two irreps agree on SU(3) iff
they differ by a power k of det, and `int |s_m(JU)|^2 dU = s_m(JJ*)/d_m`, so
`Z = sum_m c_m^2 s_m/d_m + sum_{k>=1} sum_m c_m c_{m+k} (det^k + conj) s_m(JJ*)/d_m`.
`src/series.py` checks in exact rational arithmetic that both agree through degree 26 in J. Only that polynomial is used, and the rest is
bounded by `sum_{n>26} (3r)^n/n!` and its analogues for two derivatives (at most 5e-7).
*Box step.* `|D^3 W(f,g,h)|` is a third cumulant of `Re tr U delta`'s, each with range in `[-sqrt3, sqrt3]`, so it is at most
`||f - Ef||_inf sqrt(Var g Var h)`. This gives (i) `||D^2 W(Y)|| <= ||D^2 W(Y_0)|| exp(2 sqrt3 |Y-Y_0|)`, which needs no input and
certifies `||D^2 W|| <= V = 0.315`, `||grad W|| <= G = 0.385` on r = 1.8; then (ii) `D^2 Rem` has Lipschitz constant
`L3 = sqrt3 (1+G) V + 6 c3/sqrt27` (a symmetric trilinear form attains its norm on the diagonal, and `|6 det A| <= 6/sqrt27` for |A| = 1).
Interval values at box centres plus these Lipschitz bounds cover all of `||Y|| <= r`.
At beta = 0.9 (r = 1.8, `c2 = 0.968/12`, `c3 = 0.79/24`): `e2 <= 0.0745`, `e1 <= 0.0165`, `-0.0004 <= Rem <= 0.0238`.
The same routine gives `v(a) = sup_{||h||<=a} ||D^2 W(h)|| <= 0.2175`, i.e. `Var_h(Re tr V delta) <= v |delta|^2`, for a = 0.5956.

Taylor's values c2 = 1/12, c3 = 1/24 would be hopeless (`e2 = 0.109`, `osc = 0.087` at r = 1.8). Refitting them costs nothing in Lemma 3.

### Step 4. Spectral gap of the one-link law
**Lemma 5 (PROVED).** For `||h|| <= a`, the measure `mu_h ~ exp(Re tr Vh) dV` has Poincare constant
`lambda_1(mu_h) >= Lambda(a)`, the lowest eigenvalue of the matrix on nontrivial irreps
`J_a = diag(2 C2(R)) - (2a/3)(N + N^T)`, where `N_{RR'} = 1` iff R' occurs in R x 3.
*Proof.* Put `Psi = Re tr Vh`, `phi = u e^{Psi/2}`. Then `int |grad u|^2 e^Psi = <phi, H phi>`,
`H = -Delta + Delta Psi/2 + |grad Psi|^2/4 >= -Delta - (4/3) Re tr Vh`. By min-max the second eigenvalue of H is at least the infimum of the form over
phi orthogonal to constants. For fixed phi the right side is affine in h, so extreme points suffice: h = a times a unitary,
and translating V reduces it to `h = a e^{i theta}`, preserving all irrep norms `n_R = ||phi_R||`.
*Multiplication by tr V from the R block to the R' block has norm at most 1:* for `f = sqrt(d_R) tr(A R(V))`, `||f|| = |A|`, and J: R' -> R x 3 the
isometric embedding, the component is `sqrt(d_R) tr(Phi(A) R'(V))`, `Phi(A) = J*(A x 1)J`, of norm `sqrt(d_R/d_R') |Phi(A)|`. Phi is unital and completely positive, so
`|Phi(A)|^2 <= tr Phi(A*A) = tr((A*A x 1) JJ*) = (d_R'/d_R)|A|^2`. Hence `<phi, Re(e^{i theta} tr V) phi> <= sum_{R' in R x 3} n_R n_R'`. QED
The matrix is infinite; `src/spectral.py` truncates at p+q <= 16, certifies the finite part by Barta's bound (positive
test vector, non-positive off-diagonal) in 256-bit ball arithmetic, and bounds the tail by a 2x2 block. `Lambda(0.5956) >= 2.130` (Haar: 8/3).

### Step 5. Row sum
For f 1-Lipschitz, `d/dtau E f = Cov_mu(f, g)`. The density of mu against mu_h is at most `e^{osc E}`, so variances grow by at most this factor and
`|Cov_mu(f,g)| <= e^{osc E} Lambda^{-1/2} ( |delta| sqrt(v) + sup|grad g_rem| Lambda^{-1/2} )`.
This bounds the W1 influence of V' on V through one D-link. Coincident pairs only add, so summing over the 60 + 6 pairs,

`alpha = 6 e^{6 osc Rem} [ S sqrt(v/Lambda) + (11 t^2 e2 + t e1)/Lambda ]`, `S = 10(2c2 t^2 + 9.66 c3 t^3) + 10 c2 t^2 + 30 c3 t^3`.

**beta = 0.9: alpha <= 0.98850 < 1 (CERTIFIED, `results/certificate.json`).** With the constants held fixed every term of alpha is at least linear in t and
nondecreasing through v and Lambda (the domains shrink; J_a decreases in a), so `alpha(beta) <= (beta/0.9) alpha(0.9)` below 0.9.

### Step 6. Uniqueness and decay (PROVED, standard)
Let `c_ij` be the influence matrix, `sum_j c_ij <= alpha`. Call (a_i) an *estimate* for two states if
`|nu F - nu' F| <= sum_i Lip_i(F) a_i` for local Lipschitz F. The constant D0 is one. If the states share the conditional laws at i, then replacing
`a_i` by `sum_j c_ij a_j` keeps it an estimate, because `Lip_j(P_i F) <= Lip_j(F) + c_ij Lip_i(F)`.
*Uniqueness:* iterating gives `alpha^n D0 -> 0`. *Decay:* condition on the kept links in a finite set B with two values. Then `a = D0` on B and off B the iterates are at most
`s_i + alpha^n D0` for any supersolution s of `s >= c s`. Take `s_i = D0 exp(-m dist(i,B))`, `m = -(1/2) log alpha`: influence range is at most 2, so
`sum_j c_ij s_j <= alpha e^{2m} s_i = s_i`. Hence `|Cov(F,G)| <= D0 ||G - EG||_1 sum_{i in supp F} Lip_i(F) exp(-m dist(i,B))`.
Observables containing D-links are first replaced by their conditional expectation given K (Lipschitz, support enlarged by at most 2);
for supports that share no D-link this does not change the covariance.

### Step 7. Transfer matrix (PROVED, using Osterwalder-Seiler reflection positivity)
Wilson measures on even tori are reflection positive, and any limit is a DLR state, hence by part 1 equals our state on gauge-invariant observables.
On the reconstructed space `<F, T^n F> - |<1,F>|^2 = <theta F ; tau_n F>_trunc = O(e^{-mn})` for local gauge-invariant Lipschitz F
supported at positive times, a dense set. T is a self-adjoint contraction, so the spectral measure of F minus its vacuum part
is supported in `[-e^{-m}, e^{-m}]` (take n even). Density gives the claim for all vectors orthogonal to the vacuum. QED

What decays: truncated correlations of gauge-invariant local observables (Wilson loops, plaquettes). Nothing is claimed about the area law.

## 4. Hostile checks
* **Conditional measures.** Boundary conditions enter only via `||h|| <= a`, `osc E` and `||Y|| <= r`, all suprema over every configuration.
* **Neighbour count.** Unfixed: 18. Line gauge: 12. Decimated: 66 pairs, verified by enumeration on 8^4 (interaction range 2, no wrap).
* **Metric.** `Var_Haar(Re tr U delta) = |delta|^2/6` and gap 8/3 give the Haar response 1/4; both limits are tested.
* **Independent numerics (NUMERICAL, `src/sanity.py`).** Series against 400,000 Haar samples at 6 random Y: z-scores between -1.3 and 1.8.
  `cover.evaluate` against finite differences of all 18x18 second derivatives: agreement to 1e-8. Trial functions for
  mu_h never beat Lambda: smallest Rayleigh quotient 2.31 against the bound 2.13. Largest mixed derivatives found over 3000 random configurations:
  0.0191 (bound 0.0298) and 0.0956 (bound 0.1109).
* **Falsification test.** The cover rejects a false claim (`v <= 0.21`), and a perturbed series coefficient fails the identity.
* **U(1) test.** The method uses smallness of beta throughout, so it would also give U(1) a gap at small beta, where it does have one. It says nothing at weak coupling. No conflict.
* **Rounding.** Interval code uses IEEE doubles widened outward per operation; cos, sin, log get a 1e-14 margin, and the 6x6 eigenvalue step a 1e-13 margin. This assumes
  numpy's basic operations are correctly rounded and its libm is accurate to 1e-14. The cover is not in python-flint; the final assembly and Lambda are.

## 5. Where it stops, and why
Floating-point evaluation of the same formula with refitted c2, c3 crosses 1 between beta = 0.905 and 0.91, so 0.90 is essentially the end of **this** argument.
At 0.90 about three quarters of alpha is the linear part `S sqrt(v/Lambda)`; the rest is the remainder.
Three separate causes:
1. *Worst cases that cannot coexist.* The sup is taken separately over the drift h, each delta and Rem. At the fully aligned configuration the row sum
   measured with a linear test function is only about 0.34 (NUMERICAL, a lower bound for one configuration, not a bound on the true row sum).
2. *Coherent staples.* The drift grows like `5 beta^2/9` plus a cubic term from det. As it grows, v rises and Lambda falls: the one-link law moves away from Haar and
   perturbation about Haar loses.
3. *Single-site contraction is the wrong tool at large beta.* Uniform contraction for every boundary condition is much stronger than a mass gap. As beta grows the one-link law concentrates
   and follows its neighbours almost rigidly, so the row sum exceeds 1 whether or not the model has a gap.
The scaling region of SU(3) is near beta = 6, far outside.

## 6. What failed
* First target, single-link W1 in a line gauge: already published. Dropped.
* **SU(2): no improvement.** A leading-order estimate of the same scheme gives about 0.39, below published claims (0.419, and 0.81379 in the newest version of the same record).
* Bakry-Emery curvature (Ric = 3/2) after decimation: about beta = 0.75-0.8, before higher-order losses. Replaced by the spectral gap 8/3.
* Crude potential bound `inf V` for the gap: about 0.8. Replaced by Lemma 5.
* Taylor coefficients in Step 3: the oscillation factor alone is about e^0.5. Replaced by the fit.
* Direct interval evaluation over boxes: more than 1.5 million boxes without finishing. Replaced by the centred form.

**Second check (separate code, `verification/check_line1_su3.py`, NUMERICAL).** W was recomputed from the U(3) determinant formula with Bessel functions
at 60 digits, which this folder does not use. First and second derivatives at 38 points agree with `cover.evaluate` and never exceed its bounds. A dense floating-point scan at beta = 0.9
gives 0.0717 (claimed 0.0745), 0.0148 (0.0165), Rem in [-0.0001, 0.0236] (claimed [-0.0004, 0.0238]) and v = 0.2157 (0.2175). An independent row sum gives 0.9874.

Weakest step: the box cover, because it is home-made interval code rather than a standard library, and no human has reviewed it. The analytic steps are short, but the whole
argument has had no independent human review.

## 7. Reproduce (from the project root)
```
.venv/bin/python lines/1-strong-coupling/src/geometry.py
.venv/bin/python lines/1-strong-coupling/src/main.py 0.2 0.4 0.6 0.8 0.9
.venv/bin/python lines/1-strong-coupling/src/sanity.py
.venv/bin/python -m pytest lines/1-strong-coupling
```
Each beta takes about 1 to 8 minutes on one core (0.90: about 7.5). The certificate for 0.90 alone is `main.py 0.9`.
