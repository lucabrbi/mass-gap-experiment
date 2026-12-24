# Line 5: barriers

**Question.** Which natural strategies for a lattice mass gap provably cannot reach all couplings, and what must a proof use?

**Short answer.** Two method classes are ruled out here, with proofs. (A) Anything that looks at a theory only through
its single-link influence matrix. (B, C) Anything that needs worst-case boundary influence on a block to be small, unless
the block side grows at least like `(beta/log beta)^(1/4)`. Neither says the mass gap is false or unprovable. Both are
lattice statements about proof methods. The proofs are short, and part of the content overlaps recent preprints (see Novelty).

Conventions: Z^d, links carry elements of a compact group, weight `exp(beta * sum_p Re U_p)` for U(1) and
`exp(beta * sum_p (1/2) Re tr U_p)` for SU(2) (so beta = 4/g^2). On SU(2), `dist(U,1) = t` in [0,pi] with `(1/2)tr U = cos t`;
this metric is bi-invariant. Write `g(t) = 1 - cos t`. TV is total variation distance.

**External input (cited, not reproved).**
(FS) There is beta_0 such that for all beta >= beta_0 the 4D U(1) Wilson theory has an infinite-volume state in which
charge-one Wilson loops do not obey an area law (Guth; Frohlich-Spencer, CMP 83, 1982).
We could not open the full Frohlich-Spencer text. We rely on its abstract as shown by a search, and on
[Chatterjee 2006.16229](https://arxiv.org/abs/2006.16229), which cites both for non-confinement of U(1).
No explicit beta_0 is used in the proofs.

**Property P** (what a criterion is supposed to deliver): in every infinite-volume Gibbs state, Wilson loops in every
irreducible representation acting non-trivially on the centre obey an area law. Chatterjee's Theorem 2.4 shows that
exponential decay under arbitrary boundary conditions implies P, so criteria of Dobrushin-Shlosman type do deliver it.
By (FS), 4D U(1) at beta >= beta_0 fails P. A criterion that concludes only a weaker property, and not P, is not covered.

---

## Theorem A (influence-matrix barrier). PROVED, given (FS). 4D, infinite volume, SU(2).

For links e, f let `C_ef` be the supremum, over configurations differing only at f, of the TV distance between the
conditional laws of link e. Call a *criterion* any set of accepted matrices, however complicated the acceptance rule.
Call it *sound on a class of theories* if every accepted theory in the class has P.

> There is beta* < infinity such that every criterion sound for {4D U(1) Wilson, beta >= beta_0} and SU(2) rejects
> 4D SU(2) at every beta >= beta*. The same holds if soundness is required only for the **non-abelian** groups U(1) x SU(2).

**Proof.** Two links are either in no common plaquette, giving C_ef = 0, or in exactly one. In the second case e has 2(d-1) staples,
f lies in exactly one of them, and different staples share no link. So the staple values are free and independent of the
pair, and `C = c(beta) * Adj` with Adj the link-neighbour matrix and
`c_G(beta) = sup TV(nu_{sigma+f}, nu_{sigma+f'})`, sigma a sum of 2(d-1)-1 = 5 group elements.
The matrix therefore carries one real number.
1. c_U(1) is continuous (supremum over a compact set of a jointly continuous function) and < 1 (positive densities).
2. c -> 1 for both groups. Five group elements can sum to zero: in U(1), 1, -1 and the three cube roots of unity; the same
   elements lie in SU(2). Then f = 1, f' = -1 gives two laws concentrating at antipodal points.
3. By 1, 2 and the intermediate value theorem, {c_U(1)(beta): beta >= beta_0} contains [c_U(1)(beta_0), 1). Each such value is
   the matrix of a theory without P, so a sound criterion rejects every matrix c*Adj with c in [c_U(1)(beta_0), 1).
4. For SU(2), c(beta) >= L_1(beta)/I_1(beta) (antipodal pair; Struve over Bessel). This equals the ratio of
   integrals of sinh(beta x) and cosh(beta x) over x > 0, is increasing (differentiate), and tends to 1; and c < 1. Take beta* to be the
   point where it reaches c_U(1)(beta_0).

For U(1) x SU(2) with couplings (beta, b'), the product theory fails P through (charge 1) x (trivial). Its coefficient is
continuous in both couplings, is < 1, is at least c_U(1)(beta), and tends to c_U(1)(beta_0) at (beta_0, b') as b' -> 0. Hence its values
cover (c_U(1)(beta_0), 1). QED

**Depth: low to moderate.** Once the matrix is seen to be one number, the rest is the intermediate value theorem. The use is that
no monotonicity, norm or form of the acceptance rule is assumed, so a cleverer use of the same matrix cannot help.
The second sentence of the theorem matters: "the group is non-abelian" is not enough information. A proof must use simplicity
(no abelian factor), or something outside the matrix.

**Number (NUMERICAL, not rigorous).** If beta_0 is replaced by the Monte Carlo transition point 1.0111331
([hep-lat/0210010](https://arxiv.org/abs/hep-lat/0210010)), the level is c = 0.5658 and **beta* = 1.505**.
So under that assumption no single-link TV influence argument passes beta = 1.505, below the region (roughly beta > 2.2) where SU(2) continuum
scaling is usually studied. Calibration: 18c = 1 at beta = 0.13103077, the threshold in a
[recent preprint](https://www.alphaxiv.org/abs/2612.dobrushin-criterion-su2-lattice-yang-mills).

**Not covered:** Wasserstein influence, gauge-fixed links (the matrix then has several distinct entries), block influence (see B, C),
and criteria that read the weight itself.

---

## Theorem B (blocks must grow). PROVED, unconditional. SU(2), every d >= 2, finite box, every beta >= 1.

Box {0..M}^d, 4 | M, all links in the boundary faces fixed to xi. Let `J_M(beta)` be the supremum over pairs xi, xi' of the TV distance
between the laws of the gauge-invariant functions of links in the central box {M/4..3M/4}^d.

> There is C_d with: beta/(1 + log beta) >= C_d M^4 implies J_M(beta) >= 1/2. More precisely 1 - J_M <= 2 delta with
> log delta = -beta E_0 + 8P + n(1.5 log beta + 1.9), E_0 >= 0.0338 * 2^-(d-2) * M^(d-4),
> P <= C(d,2)(M+1)^d, n <= d(M+1)^d. For d = 4, C_4 = 16200 is enough.

**Corollary (PROVED).** Suppose a Dobrushin-Shlosman type condition bounds the sum over boundary links f of the influence of f on
the central box by alpha < 1/2. By telescoping, J_M <= alpha. So at coupling beta it can hold only for
M >= c_d (beta/(1 + log beta))^(1/4). No fixed block size, and no computation in boxes of bounded size, verifies it for all beta.

**Proof.** *Boundary conditions.* xi_A: all links 1. xi_B: restriction of U*, with U*_(x,2) = exp(i phi x_1 sigma_3), all others 1,
phi = theta/M^2, theta = pi/2. Its 12-plaquettes equal exp(i phi sigma_3); all others equal 1.

*Observable.* For each y in {M/4..3M/4}^(d-2) let rho_y be the distance to 1 of the holonomy of the square
[M/4, 3M/4]^2 in the 12-plane at height y. There are K = (M/2+1)^(d-2) >= (M/2)^(d-2) of these.
F = {rho_y > theta/8 for at least half the y}. F is gauge invariant and lives in the central box.

*Stokes.* The holonomy around a lattice disc is a product of conjugates of its plaquettes, one each, and around an annulus one
conjugate of the inner holonomy is added. By bi-invariance, in each slice (t_p = dist(U_p,1)):
sum over the inner square of t_p >= rho_y, and under xi_B, whose outer loop is fixed at distance theta,
sum over the annulus >= theta - rho_y, and sum over the slice >= theta.

*Convexity.* For s <= 1/2 and t in [0,pi], g(t) >= g(s) + sin(s)(t - s). On [0,pi/2] g is convex. On [pi/2,pi] g is concave, so
check the ends: t = pi/2 is done, and at t = pi we need 1 + cos s >= (pi - s) sin s, true as 1.87 > pi/2. Hence n plaquettes with
sum t_p >= T and T/n <= 1/2 have action >= n g(T/n).

*xi_B.* Each full slice has action >= M^2 g(phi), attained by U*, so U* minimises the action S; S* = S(U*).
If rho_y <= theta/8, use tangents at phi/2 on the inner M^2/4 plaquettes and at 7phi/6 on the outer 3M^2/4. The
linear terms add to at least (theta/8 - rho_y)(sin(7phi/6) - sin(phi/2)) >= 0, so the slice action is at least
M^2[g(phi/2)/4 + 3g(7phi/6)/4]. Since g'' >= cos(1/2) on [0,1/2], this exceeds M^2 g(phi) by at least
cos(1/2) theta^2/(24 M^2) >= 0.0902/M^2. On the complement of F more than K/2 slices do this, and no slice is below its minimum.

*xi_A.* S* = 0. If rho_y > theta/8, the slice action is >= (M^2/4) g(phi/2) >= cos(1/2) theta^2/(32 M^2) >= 0.0676/M^2.
On F at least K/2 slices do this. In both cases the wrong event costs S - S* >= E_0 := 0.0338 K/M^2.

*Entropy.* Numerator: at most exp(-beta(S* + E_0)). Partition function: move each of the n free links from the minimiser by exp(iX),
|X| <= r = beta^(-1/2). The first derivative of S vanishes at a minimiser, and the second derivative along the path is at most
(4r)^2 per plaquette, so S - S* <= 8 r^2 P. A Haar ball of radius r <= 1 has mass >= 0.15 r^3. So
Z >= exp(-beta S* - 8P)(0.15 beta^(-3/2))^n. This gives P_A(F) <= delta, P_B(not F) <= delta, J_M >= 1 - 2 delta. QED

**Depth: moderate, elementary.** The estimate is an energy-entropy comparison. It loses a lot: 1/4 is not claimed to be optimal, and in d = 2 the exact
solution crosses J = 1/2 for this pair and the central loop at beta = 5.89 M^2, i.e. exponent 1/2 (NUMERICAL, `src/block.py`).
Asymptotic freedom suggests the true requirement in d = 4 is exponential in beta. So B is a necessary condition only.
B does **not** obstruct a condition on a cube of fixed physical size, whose lattice side is expected to grow exponentially in beta.

---

## Theorem C (combined barrier). PROVED, given (FS). 4D SU(2).

A criterion may now read the whole list (J_M)_{M <= R, 4 | M}, with any acceptance rule that is *monotone*
(lowering influences never turns acceptance into rejection).

> Every monotone criterion sound for 4D U(1) at the single coupling beta_0 rejects SU(2) at every beta >= 1 with
> beta/(1 + log beta) >= 33400 (1 + beta_0) R^4.

**Proof.** For U(1) at beta_0, a change of boundary condition alters only plaquettes containing both a boundary and a free link, at most
144(M+1)^3 of them, each by at most 2 beta_0 in the exponent. With the normalisation the density ratio is at least
exp(-576 beta_0 (M+1)^3), so J_M^U(1)(beta_0) <= 1 - exp(-576 beta_0 (M+1)^3). By B, J_M^SU(2)(beta) >= 1 - 2 delta.
For M >= 4, (M+1)^4 <= 2.45 M^4 and (M+1)^3 <= 0.49 M^4, so 2 delta is the smaller error once
0.00845 beta >= M^4[137 + 14.7 log beta + 283 beta_0], which the hypothesis implies for all M <= R. SU(2) then has entrywise larger influences than a theory
without P. The criterion rejects the U(1) list, so by monotonicity it rejects the SU(2) list. QED

**Depth: moderate**, B plus a domination argument. It removes the threshold "alpha < 1/2" from B: any monotone rule is covered.
Not covered: rules using the influence of each boundary link separately, averaged boundary conditions, or the effective action.

---

## Proposition D (lattice gap at every beta is not a continuum gap). PROVED. Known in spirit; no novelty claimed.

2D SU(2) x SU(2) with heat-kernel plaquette weights at times t = 1/beta and t' = 1/beta^2. The two fundamental
string tensions are exactly 3t/4 and 3t'/4 in lattice units (Casimir 3/4 with density exp(-t C)), positive at every beta. Fix the spacing by the first,
a^2 = t. Then the second physical tension is 3t'/(4t) = 3/(4 beta) -> 0. So "positive for each beta" says nothing about
the limit without a rate in units of the spacing. The better-known physical example is 3D U(1): Gopfert and Mack proved a positive
string tension at every coupling
([discussed here](https://arxiv.org/abs/2602.00436)). We did not verify the statements about its continuum limit.

## What this says a proof must do

1. Use simplicity of the group, not just that it is non-abelian (A).
2. Use more than single-link influence (A).
3. If it uses worst-case block influence, use blocks that grow with beta (B, C).
4. Give a rate: the lattice gap must be bounded below by a constant times a(beta) (D).

## Where the known strategies stop

| Strategy | Exact stopping point | Basis |
|---|---|---|
| Strong-coupling / cluster expansion | small beta only | known (Osterwalder-Seiler) |
| Single-link Dobrushin, TV | fails for beta >= 0.1310 (4D SU(2)); any reuse of the same matrix fails for beta >= beta* | preprint above; Theorem A |
| Wasserstein, curvature, gauge-fixed links | published ranges are bounded (preprints reach beta about 0.345 for SU(2)); not covered by A | [preprint](https://hexagonmath.org/2610.00341v3), unrefereed |
| Fixed-size block / Dobrushin-Shlosman | block side must be >= c(beta/log beta)^(1/4) | Theorem B; similar bound in same preprint |
| Cube of fixed physical size | not ruled out; the estimate itself is open | same preprint |
| Decay under arbitrary boundary conditions => confinement (Chatterjee) | the implication is proved; the hypothesis is open at large beta and false for U(1) | [2006.16229](https://arxiv.org/abs/2006.16229) |
| Balaban renormalisation group | controls the ultraviolet in finite volume; Jaffe-Witten say new ideas are needed for a gap uniform in volume | [Clay text](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf) |
| Magnen-Rivasseau-Seneor | infrared cutoff is never removed, so no statement about a gap | search summary only |
| Compactness of lattice limits | the Clay text does not count existence by compactness alone | Clay text via the status note below |
| A general algorithm for spectral gaps | none exists for general 2D spin systems; says nothing about one specific model such as Yang-Mills | [1502.04135](https://arxiv.org/abs/1502.04135) |

Context: a [status note dated 30 Nov 2026](https://ncatlab.org/nlab/files/YM-Mass-Gap-Status_2026-11-30.pdf) reports a Lean-checked
construction of a 4D Yang-Mills theory and states that the mass gap is not claimed. The working group's own
[repository](https://github.com/yang-mills-group/YM) says the same. We did not check the construction itself.

## Novelty

- **B overlaps prior work.** [Hexagon 2610.00341v3](https://hexagonmath.org/2610.00341v3) (unrefereed, Oct 2026), Corollary 70 and
  Propositions 73-74, already has failure at every fixed cube size and the same power (beta/log beta)^(1/4), for SU(N), d = 4, for a
  *gauge-fixed*, boundary-averaged Wasserstein cube condition. We found that paper after sketching B. What we did not find there:
  a gauge-invariant observable at the centre of the box, TV distance, no gauge fixing, all d >= 2. Its condition averages over
  boundaries, so in that respect it is stronger than B. Treat B as a variant, not a discovery.
- The remark that U(1) defeats the cube condition is in [a related preprint](https://doi.org/10.20944/preprints202611.1282.v2), Section 15(c).
- **A and C:** we did not find in the literature a statement about *all* criteria reading the influence matrix, the U(1) x SU(2) version,
  the value beta* = 1.505, or the domination result C. Confidence moderate (about 65%): the U(1) test itself is folklore, and
  the search was a handful of queries plus three full texts searched by keyword.

## Weakest steps

1. (FS) is an input we did not read in full, and its beta_0 is not explicit. beta* = 1.505 rests on Monte Carlo and quadrature.
2. "Criterion" is a definition. An author may add information (the group, the weight) and leave the class. The theorems say which
   information is insufficient, not that a method family is dead.
3. B uses smooth boundary flux, a worst case that a typical boundary may not resemble.

## What failed or was dropped

- Improving 1/4 in B: needs the fluctuation of averaged holonomies at weak coupling, not just energy against entropy.
- A bound on the decay rate in Chatterjee's definition: changing one boundary link costs a factor e^(O(beta)), which swamps the gain.
- Extending C to separate boundary-link influences: we could not show each one dominates its U(1) counterpart.
- Finite non-abelian groups inside SU(2) as counterexamples for A (this would show that being a Lie group must be used): needs a
  proved failure of the area law at large beta that we did not track down.
- A minimal list of hypotheses for a continuum gap with a counterexample for each: not attempted.

## Reproduce

    .venv/bin/python lines/5-barriers/src/influence.py
    .venv/bin/python lines/5-barriers/src/block.py
    .venv/bin/python -m pytest -q lines/5-barriers

About 10 seconds in total. The scripts check constants and inequalities; they are not part of the proofs.
