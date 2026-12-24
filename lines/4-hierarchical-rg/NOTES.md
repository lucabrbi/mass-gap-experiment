# Line 4: the renormalisation group in the Migdal-Kadanoff caricature

**Read this first.** Everything here is about the Migdal-Kadanoff (MK) recursion, which is exact only on an
artificial "hierarchical" lattice. A result about the hierarchical model is **not** a result about Yang-Mills theory,
on the lattice or in the continuum. The inequality that would transfer it is stated in section 7. It is not
available, and its group-independent form is false (U(1)).

## 1. Question and definitions

Plaquette weight `f = sum_j d_j c_j chi_j`, `c_0 = 1`, `d_j = j+1` (j = twice the spin) for SU(2). One MK step, D = 4,
length factor b, `lambda = b^2`:

    f  ->  f^lambda (bond moving)   then   c_j(new) = ( c_j[f^lambda] )^lambda (decimation)

Default b = 2, lambda = 4. Start: Wilson weight `f = exp(beta cos theta)`, beta = 4/g^2, eigenvalues `e^{+-i theta}`.
In the hierarchical model a Wilson loop of side b^n has expectation c_1(n), so the string tension in lattice units is
`sigma(beta) = - lim 4^{-n} log c_1(n)`. The same map is the 2D SU(2)xSU(2) hierarchical spin model with length factor
b^2, and there the same number is the mass gap.

## 2. What was already known

| known result | source |
|---|---|
| MK recursions; SU(2), SU(3) beta function and plaquette by numerics and approximations | [Nauenberg, Toussaint 1981](https://inspirehep.net/literature/9983) |
| **Confinement for all beta in the 4D hierarchical MK model, SU(N) and U(N)** | Ito, PRL 55 (1985) 558 (INSPIRE abstract); restated as Theorem 2.1 of [Ito, Seiler 2007](https://ar5iv.labs.arxiv.org/html/0711.4930) |
| No Kosterlitz-Thouless line for U(1) in MK at the critical dimension | Ito, PRL 54 (1985) 2383, doi 10.1103/PhysRevLett.54.2383 (abstract) |
| Short convergence proof for compact connected Lie groups, with lower bounds on string tension and mass gap | Mueller, Schiemann 1988, doi 10.1007/BF00419586 (abstract) |
| Continuum limit of hierarchical 4D SU(2): asymptotic freedom, positive string tension | Mueller, Schiemann 1987, doi 10.1007/BF01207367 (abstract) |
| Weak-coupling expansion of the MK-stable SU(2) action | Lerda, Sciuto 1985, doi 10.1007/BF02901997 (abstract) |
| Oscillatory amplitudes are a general feature of hierarchical models | [Derrida, Itzykson, Luck 1984](https://link.springer.com/doi/10.1007/BF01212352) (search abstract only) |
| Interval-arithmetic certificates on the MK lattice, for spin glasses | [arXiv:2609.38220](https://arxiv.org/abs/2609.38220) |
| Tomboulis' all-coupling SU(2) claim and its criticism | [Ito, Seiler 2007](https://ar5iv.labs.arxiv.org/html/0711.4930), [reply](https://arxiv.org/pdf/0712.2620), [Ito, Seiler 2008](https://arxiv.org/pdf/0803.3019), [0901.4246](https://arxiv.org/pdf/0901.4246), [Kanazawa](https://web3.arxiv.org/pdf/0805.2742) |

So "the hierarchical model confines for every beta" is **not** new and is not claimed. The 1980s papers were available
to us only as abstracts (paywalled); of the criticism we read 0711.4930 and 0901.4246, the others as search summaries.
Our target is quantitative: certified two-sided values.

## 3. Method (error control)

Function space: class functions with norm `||f|| = sum_j w_j sum_k |a_{j,k}|`, where `f = sum a_{j,k} chi_j u^k`,
`beta = beta0 + h u`, `|u| <= 1`; `w_j = d_j` for SU(2), `w = 1, 2, 2, ...` for U(1), `d_{pq}` for SU(3). This is a
Banach algebra under pointwise multiplication (`||chi_i chi_j|| <= d_i d_j`) and dominates the sup norm.

A state is a finite table of integers (units 2^-p) plus one integer eps with `||f - P|| <= eps`.

* Product: error `||P|| eps' + ||P'|| eps + eps eps'` + discarded characters + discarded powers of u + rounding.
* Decimation: if `sum w_j|e_j| <= eps`, the error is `<= lambda M^{lambda-1} eps`, `M = max|c_j| + eps`.
* Start: all coefficients of the Wilson weight in (chi_j, u^k) are positive, so the truncated tail is exactly
  `1 - (computed norm)` after dividing by `e^{beta0+h}`.
* Normalisation is free: the map is homogeneous, so f may be multiplied by any polynomial in u.

After an Arb (python-flint) initialisation everything is exact integer arithmetic, rounded outwards. K = 0 gives a
single beta; K > 0 gives **every** beta in an interval. About 8 bits are lost per step for a single beta.

**Lemma 1 (PROVED).** f has non-negative character coefficients at every step (true for the Wilson weight, preserved by
products and by powers of coefficients). Hence `a_1[f^4] >= 4 a_1[f]` and `a_0[f^4] >= 1` when a_0[f] = 1.

**Lemma 2 (strong-coupling basin, PROVED), lambda = 4.** Let `S = sum_{j>=2} d_j^2 c_j`.
(SU(2)) If `c_1 <= 1e-4` and `S <= 10 c_1^2`, both persist, and `|log c_1' - 4 log(4 c_1)| <= 40 c_1`. Therefore

    sigma = 4^{-n} ( -log c_1(n) - (4/3) log 4 + err ),   |err| <= 40 c_1(n)/3.

*Proof.* Write f = 1 + X, `||X|| <= x = 4c_1 + S`. In f^4 everything except 1 and the linear term `4*(2c_1 chi_1)` has
norm at most `T = 4S + 6x^2 + 4x^3 + x^4 <= 136.1 c_1^2`. So `a_0[f^4] <= 1+T`, and
`4c_1/(1+T) <= c_1[f^4] <= 4c_1 + T/4`. This gives the logarithmic bound (relative error `T/(16c_1) <= 8.6 c_1`,
times 4). For j >= 2, `sum d_j^2 (x_j/d_j)^4 <= T^4/3^6` when `sum d_j x_j <= T`, so
`S' <= T^4/729 <= 10 (4c_1/(1+T))^8 <= 10 c_1'^2`. Solve the recursion for `-log c_1` and sum the geometric series. QED
(U(1)) Same with `S = sum_{|m|>=2} c_m <= c_1^2` and the same constant 40: of `6X^2` only `12 c_1^2` lies in |m| >= 2.
(SU(3)) With c = c_(1,0) `<= 1e-6` and `S = sum_{others} d^2 c <= c^{3/2}`: both persist and
`|log c' - 4 log 4c| <= sqrt(c)`; here `x = 18c + S`, `T <= 5.95 c^{3/2}`, `S' <= T^4/6^6`.
(The exponent 3/2 is needed: with 2 in its place the hypothesis does not persist, because the adjoint c_8 is generated
at order c^2 and then grows relative to c^2.) The worst-case numbers are checked in exact rationals in `test_mk.py`.

**Lemma 3 (U(1), PROVED using Ginibre's inequality).** `c_1[f^4] >= c_1[f]`, hence `sigma <= 4^{-n}(-log c_1(n))`.

## 4. Results for SU(2), b = 2

Put `p = 4 ln4/15 = 0.36968` and

    R(beta) = ln sigma(beta) + 8 ln2 * beta - p ln beta.

**Theorem A (CERTIFIED).** Hierarchical MK model, SU(2), D = 4, b = 2, Wilson start, infinite volume.
For **every** real beta in [1, 20], `2.3647 <= R(beta) <= 2.4502`, that is

    10.64  <=  sigma(beta) / ( beta^p 2^{-8 beta} )  <=  11.60 .

| beta range (every beta in it) | R lower | R upper |
|---|---|---|
| [1, 2] | 2.36470 | 2.41868 |
| [2, 5] | 2.41851 | 2.44011 |
| [5, 10] | 2.43953 | 2.44692 |
| [10, 20] | 2.44614 | 2.45015 |

For beta in [1/2500, 1] the cells in `results/window.json` give explicit two-sided bounds on sigma, and for
0 < beta <= 1/2500 Lemma 2 applies at once (`S <= 0.376 beta^2 < 10 c_1^2`). So every beta in (0, 20] is covered, from
strong coupling to sigma of order 1e-46.

**Theorem B (CERTIFIED), single couplings**

| beta | ln sigma (error < 1e-12) | R |
|---|---|---|
| 1/2 | -0.970763667774 | 2.058066662 |
| 1 | -3.180408355485 | 2.364769089 |
| 2.3 | -10.022640107021 | 2.423359423 |
| 5/2 | -11.098494525020 | 2.425716106 |
| 4 | -19.232004624427 | 2.436221939 |
| 10 | -52.154062211684 | 2.446496038 |
| 20 | -107.346350035723 | 2.449741052 |
| 40 | -217.992225663634 | 2.451172706 |
| 80 | -439.542409651887 | 2.451844889 |
| 160 | -882.899886762493 | 2.452321730 |

At beta = 160 this is 640 steps, sigma about 10^-383.4.

**Result C (CERTIFIED at finite beta): asymptotic scaling is modulated by an oscillation.** R does not approach its
limit monotonically. Over one RG period (beta to beta + 1/4):

| start | R at +0 | +1/32 | +2/32 | +3/32 | +4/32 | +5/32 | +6/32 | +7/32 | +8/32 |
|---|---|---|---|---|---|---|---|---|---|
| 20 | 2.449741 | 2.449779 | 2.449717 | 2.449595 | 2.449486 | 2.449456 | 2.449527 | 2.449659 | 2.449779 |
| 40 | 2.451173 | 2.451305 | 2.451384 | 2.451366 | 2.451261 | 2.451132 | 2.451054 | 2.451074 | 2.451181 |

Each number has a certified error below 1e-10; the peak-to-peak size is 3.3e-4. It is the same size at beta = 80 and also
appears with a heat-kernel start (`results/osc.json`, `hk.json`).
**CONJECTURE:** `R(beta) = P(4 beta - (4/15) ln beta) + O(1/beta)`, P non-constant with period 1. So "sigma / (two-loop
formula)" has **no** limit in this model. Oscillations are a known disease of discrete RG maps (Derrida et al.).

**NUMERICAL:** heat-kernel start minus Wilson start tends to 0.924 = 8 ln2 / 6 in R, i.e. a shift of beta by 1/6.

## 5. What MK gets right and wrong about asymptotic freedom

**Statement D (FORMAL: power-series derivation, checked in exact rationals; not a theorem about the true flow).**
On the weak-coupling trajectory, with t = 1/beta normalised by the n^2 term of log c,

    beta' = beta - A - B/beta + O(beta^-2),   A = (lambda-1)/(3 lambda),   B = (lambda-1)/(9 lambda (lambda+1)),
    sigma ~ beta^p exp(-beta ln(lambda)/A),    p = B ln(lambda)/A^2 = lambda ln(lambda)/(lambda^2 - 1).

*Derivation.* On scales x = theta/sqrt t, write `log c = -y^2/2 + v t^2 y^4`, y = n sqrt t. The class-function sine
transform multiplies by theta/sin theta, whose log is `t x^2/6 + t^2 x^4/180`. The power gives a quadratic coefficient
`-(lambda - (lambda-1)t/3 + 20 lambda v t^2)/2` and a quartic `t^2[(lambda-1)/180 + lambda v]`. Transforming back and
raising to the power lambda, the quartic has the fixed value `v = 1/(180 lambda (lambda+1))`, and the quadratic part gives
A and `B = 20(lambda-1)v`. (`src/perturb.py` redoes this term by term.) Images around the group, of order e^{-c beta},
are dropped. That step is what keeps this formal.

Check (NUMERICAL, `bdep.py`): drift of R averaged over a period, extrapolated in 1/beta:
lambda = 2: 0.46204 (formula 0.46210); 4: 0.36965 (0.36968); 9: 0.24711 (0.24719).

Comparison with the true theory (`b0 = 11N/(48 pi^2)`, `b1/b0^2 = 102/121`):

| | true | MK b=sqrt2 | b=sqrt3 | b=2 | b=3 | b=4 |
|---|---|---|---|---|---|---|
| one-loop coefficient, MK/true = 2 pi^2 (1-1/lambda)/(11 ln lambda) | 1 | 1.294 | 1.089 | **0.971** | 0.726 | 0.607 |
| power of beta in sigma, p | 0.843 | 0.462 | 0.412 | **0.370** | 0.247 | 0.174 |

* The one-loop coefficient is nearly right at b = 2, by accident: it depends on b, and MK/true = 1 at lambda = 3.8.
* The two-loop power cannot be repaired. p increases to at most 1/2 as b -> 1, below 0.843 for every b.
* The same argument with the root sum in place of theta^2/6 gives A proportional to C_A and p independent of N (FORMAL).

SU(3), b = 2, Wilson (beta = 6/g^2, A = 9/16), CERTIFIED:

| beta | ln sigma | R = ln sigma + beta ln4/A - p ln beta |
|---|---|---|
| 1 | -0.2159983550 | 2.248525 |
| 3 | -4.2045496858 | 2.782887 |
| 6 | -11.3372288785 | 2.787536 |
| 10 | -21.0027771310 | 2.791240 |
| 20 | -45.388224 (error 4e-7) | 2.794784 |

R is almost flat from beta = 3 to 20, which supports the N-independence.

**Against Monte Carlo for real SU(2)** (values quoted in [Cheng, Tomboulis](https://ar5iv.labs.arxiv.org/html/1206.3816)):

| beta | a sqrt(sigma), MC | ln(sigma a^2), MC | ln sigma, MK (certified) |
|---|---|---|---|
| 2.3 | 0.3690(30) | -1.99 | -10.02 |
| 2.4 | 0.2660(20) | -2.65 | -10.56 |
| 2.5 | 0.1905(8) | -3.32 | -11.10 |
| 2.6 | 0.1360(40) | -3.99 | -11.64 |

The hierarchical string tension is smaller by a factor of 2000 to 3000. MK has the right shape and the wrong scale.

## 6. The U(1) control

Same code, U(1) with `f = exp(beta cos theta)`. The true 4D theory has a transition at
[beta = 1.0111331(21)](https://arxiv.org/abs/hep-lat/0210010) and zero string tension above it.

| beta | steps to basin | ln sigma (CERTIFIED) |
|---|---|---|
| 0.5 | 6 | -5.22714 |
| 0.6 | 11 | -11.69787 |
| 0.7 | 28 | -35.15732 |
| 0.8 | 94 | -127.21398 |
| 0.9 | 357 | -490.95305 |
| 1.0 | 1399 | -1935.54895 |
| 1.2, 1.5, 2 | > 1500 | below -2080 (upper bound, Lemma 3) |

* MK confines U(1) too, at every beta (Ito 1985). That is the **wrong** answer for real 4D U(1) above 1.011. So
  "the MK flow reaches strong coupling" carries no information about whether the real theory confines.
* What differs is the rate. SU(2) needs about 4 beta steps. For U(1) the number of steps grows about fourfold for each
  0.1 in beta, so sigma falls like an exponential of an exponential. MK turns the U(1) transition into a sharp but
  smooth crossover. On the plateau c_1 changes by less than 1e-4 per step at beta = 1.2.
* An all-coupling argument through MK must therefore use the non-abelian drift A > 0 (A is proportional to C_A, and is zero for U(1)).

## 7. The missing inequality

To transfer Theorem A one would need, for the true Wilson-action lattice theory at the same beta,

    (T)    sigma_true(beta) >= sigma_MK(beta),    or    Z^(-)/Z >= Z^(-)_MK(n) / Z_MK(n)   (vortex form, eq. 2.2 of 0901.4246;
                                          the direction was inferred from their eq. 2.1, the sign was lost in our text extraction)

* What is known: bond moving gives an **upper bound on each partition function**. (T) concerns a **ratio**, and upper
  bounds on numerator and denominator say nothing about a ratio. Tomboulis' interpolation was meant to close this;
  Ito and Seiler argue that it rests on an unproved comparison (their A > A^+).
* **(T) is false for U(1) (PROVED from cited theorems):** Ito gives sigma_MK > 0 for all beta, while
  sigma_true = 0 at large beta (Guth; Froehlich-Spencer). So no proof of (T) can be group-independent.
* For SU(2) nothing here contradicts (T). At 2.3 <= beta <= 2.6 it holds numerically with a factor of 2000 to spare, and
  for every integer b >= 2 the one-loop ratio in section 5 is below 1 (formally MK falls faster). For b = 2 the margin is
  only 3 percent, and it has the opposite sign for b = sqrt3 or smaller. Consistency is not evidence of a proof.

## 8. Checks

* Independent SU(2) and SU(3) flows by floating-point quadrature agree (`test_mk.py`).
* Different precision, truncation and stopping scale give overlapping balls.
* A deliberately poor truncation (34 characters, 150 bits) still contains the accurate answer inside its error ball.
* Point values lie inside the interval cells; the cells cover [1/2500, 20] without gaps (exact rationals).
* A separate fixed-point program without error tracking (`explore.py`) reproduces ln sigma to all printed digits tried.

## 9. What failed

* **Uniform bound for all beta.** The attempt was to sandwich f_n between heat kernels in likelihood-ratio order.
  By our own sketch (not written out as a proof, nothing above uses it), convolution with a class function f preserves
  that order when (Laplacian f)/f is non-decreasing in theta. The Wilson
  weight violates this near theta = pi, and powers of a heat kernel violate it there too. The violation is exponentially
  small in beta, but the flow amplifies errors by 16^(4 beta). We found no way round it.
* First cells of width 1/4 failed: an error ball chosen for the whole cell was too large where c_1 is 1e-20. Cured by
  applying Lemma 2 separately, at its own step, on up to 400 subintervals, with local re-expansion.
* The first beta inputs were 53-bit; at beta = 81.3 the certified error exploded. Inputs are now exact rationals.
* The SU(3) version of Lemma 2 with S <= s c^2 is false; replaced by the exponent 3/2.

## 10. Where it stops

* Theorem A stops at beta = 20 and Theorem B at 160 because of cost, not principle. The missing piece for **all** beta is
  a weak-coupling theorem with explicit constants, controlling Statement D including the exponentially small images.
  Mueller and Schiemann (1987) prove a qualitative version of the scaling limit; we did not make it quantitative.
* A continuum limit exists for the hierarchical model (their theorem), so in this caricature the gap survives a -> 0.
  That says nothing about Yang-Mills: see section 7.
* Novelty: we did not find certified enclosures of the MK string tension, the closed form p = lambda ln(lambda)/(lambda^2-1),
  or the oscillation of the gauge-theory scaling amplitude in the literature. Confidence: fairly high for the first,
  moderate for the oscillation, **low** for the closed form, which may be in Lerda-Sciuto or Kerler-Scholz (not readable to us).

## 11. Reproduce (from the project root)

    D=lines/4-hierarchical-rg
    .venv/bin/python -m pytest -q $D                       # 3 s
    .venv/bin/python $D/src/perturb.py                     # exact rational check of A, B, p
    .venv/bin/python $D/src/points.py su2                  # Theorem B (also: osc, hk, u1)
    .venv/bin/python $D/src/window.py 0 2 20 & .venv/bin/python $D/src/window.py 1 2 20; wait   # Theorem A, about 15 min
    .venv/bin/python $D/src/merge_window.py
    .venv/bin/python $D/src/mksu3.py 1 3 6 10 20           # SU(3), about 4 min
    .venv/bin/python $D/src/bdep.py                        # dependence on b (numerical)

In the JSON files the strings of the form `[x +/- r]` are rigorous balls; the `R_bounds` decimals are rounded to nearest in the last digit.
