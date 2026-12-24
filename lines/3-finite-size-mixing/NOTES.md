# Line 3: how far could a finite block computation prove the lattice mass gap?

Everything here is **NUMERICAL** unless marked otherwise. Setting: 4D hypercubic lattice, Wilson action
`beta * sum_p s_p`, `s_p = 1 - Re tr U_p / 2`, gauge group SU(2) (main) and U(1) (control), finite blocks of L cells per
side with frozen surface links. Nothing here is a statement about the continuum limit, and nothing here proves a gap.

## Short answer

1. With the boundary classes we tested, a surface-weighted mixing criterion for SU(2) would need blocks of about
   21 to 26 cells per side at beta = 2.3 and 23 to 30 at beta = 2.5. At beta = 2.7 our data only allow 15 to 52.
   These are optimistic: the true supremum over boundaries can only be larger than what sampling finds.
2. Sampling cannot certify such a criterion, and U(1) shows how badly it can mislead. The direct Dobrushin-Shlosman (DS)
   sum comes out as 0.10 for massless U(1) at beta = 1.2, L = 8, where the true value has to be at least 1.
   SU(2) at beta = 2.3 gives 0.13. This version of the indicator does **not** tell SU(2) from U(1).
3. A boundary carrying a weak constant abelian flux is the only class that exposes the massless U(1) phase: at 0.1 rad per plaquette,
   70 to 80% of it reaches the block centre, with no visible decay from L = 6 to 12. The separation from SU(2) is not clean, though.
   At 0.2 rad SU(2) at beta = 2.5 loses the flux by L = 10, but so, largely, does U(1) at beta = 1.05, and so does SU(2) at beta = 8, where
   such blocks are far too small to feel the gap. Persisting flux shows a massless phase; losing it is not evidence of a gap.

## What is known

- DS condition: a finite check, sum over boundary sites of Wasserstein influences < volume, gives uniqueness and exponential
  decay. Stated in [arXiv:1901.08697](https://ar5iv.labs.arxiv.org/html/1901.08697), which evaluates it for 2D Ising
  antiferromagnets with blocks up to 3x3, and in [arXiv:2505.24750](https://arxiv.org/html/2505.24750v2), which shows that for
  the Ising model such checks reach the exact critical temperature as the block grows. We did not open the original DS or
  Martinelli-Olivieri papers.
- Rigorous gap at strong coupling: [arXiv:2204.12737](https://ar5iv.labs.arxiv.org/html/2204.12737), for |b| < 1/(16(d-1)) with weight
  exp(N b Re Tr). In our normalisation (N = 2, d = 4) this is beta < 1/12. The crossover is at beta about 2.2.
- [arXiv:2611.39042](https://arxiv.org/pdf/2611.39042): gap and Gibbs uniqueness uniformly in the exterior configuration for some
  anisotropic couplings; it also stresses that boundary influence must be controlled separately from clustering.
- Boundary influence in the sense of a centre twist on a periodic lattice was measured for SU(2):
  vortex free energy, [hep-lat/0002004](https://arxiv.org/pdf/hep-lat/0002004). Its link to a box "insensitive to boundary
  conditions" is discussed in [arXiv:0808.3442](https://arxiv.org/pdf/0808.3442).
- SU(2) with frozen links and an abelian background field: [hep-lat/9903005](https://arxiv.org/pdf/hep-lat/9903005) (energy density).
- U(1) flux response (helicity modulus) as order parameter: [hep-lat/0311006](https://arxiv.org/pdf/hep-lat/0311006);
  transition at beta = 1.0111331(15), quoted from [hep-lat/0409135](https://arxiv.org/pdf/hep-lat/0409135).
- Calibration: [arXiv:2106.00364](https://arxiv.org/pdf/2106.00364) and [hep-th/9812187](https://arxiv.org/pdf/hep-th/9812187).

**Novelty.** We did not find in the literature a measurement of a DS-type influence sum, or of the block-size dependence of
the centre plaquette under several frozen boundary classes, in 4D lattice gauge theory. Confidence is moderate: a handful of
searches, abstracts and parts of papers. The flux part is close to the helicity modulus and to background-field work.

## Method

`src/lgt.c`: heat bath (Kennedy-Pendleton, Creutz for small coupling, Best-Fisher for U(1)) plus overrelaxation (1 per heat bath
in production). Boundary classes: `cold` (all links 1), `frus` (signs that make every surface plaquette -1), `flux2` (constant
abelian field of angle theta in planes 12 and 34), `equil` (cut from a thermalised periodic lattice), and in the pilot also
Haar-random, single-plane flux and a thin centre vortex.

Observables: mean of the 144 plaquettes within one cell of the centre, and its **anisotropy** (planes 12, 34 minus the other
four). The anisotropy is exactly zero for `cold` and `frus` by symmetry, so it needs no subtraction.

- `D(L)` = largest difference of the centre plaquette between tested classes.
- `Gamma(L) = N_b D / 2`, with `N_b = 24 L (L-1)^2` live boundary links; s/2 lies in [0,1], so D/2 bounds a total variation distance
  from below. If D were the true supremum, Gamma < 1 would make the sum of all single-link influences on this
  observable less than 1. `L*` is where Gamma reaches 1. **This is a stand-in, not a theorem.** Controlling a centre observable
  alone is not sufficient: DS needs a joint coupling of the whole block, and single-link marginals carry no information here
  because gauge averaging at interior sites makes them Haar.
- `G_DS`, a lower bound for the actual DS sum divided by the volume (next section).

### Lower bound for the DS sum (PROVED, for exact expectations; the inputs are sampled)

Let `d(U,V) = |U-V|/2` (quaternion norm, diameter 1), `W` the Kantorovich distance for `sum_e d` over the `N_i = 4L(L-1)^3` live
interior links, and `k_t` the supremum of `W(mu^tau, mu^tau')` over boundary pairs differing only at link t. The DS condition asks
`sum_t k_t < N_i`. Take `F = sum_p s_p` over live plaquettes. Changing one link from U to V changes each of its at most 6 plaquettes by
`|Re((U-V)W)| <= |U-V| = 2d`, so F is 12-Lipschitz and Kantorovich duality gives `k_t >= |<F>_tau - <F>_tau'| / 12`. Hence for any tau

    (1/N_i) sum_t k_t  >=  G_DS := (1/(12 N_i)) sum_t |<F>_tau - <F>_{tau, U_t -> -U_t}| .

Each flip is computed from one run by exact reweighting with `exp(-2 beta Re tr U_p(t) / 2)`, since each live boundary link lies in exactly
one live plaquette. To avoid noise bias from the absolute value, signs are learnt on half of the data and applied to the other half.
We report the larger of this and the absolute value of the plain signed sum.

## Validation (`results/validation.json`)

19 checks, chi2 = 11.4, largest deviation 1.55 sigma.

| check | ours | reference |
|---|---|---|
| 2D frozen box with flux, SU(2) and U(1), 6 cases | | exact character sums, all within 1 sigma |
| SU(2) 8^3x16, beta 2.2986 | 0.398202(97) | 0.3981677(78), arXiv:2106.00364 |
| SU(2) 10^3x16, beta 2.3714 | 0.377220(67) | 0.3772871(41) |
| SU(2) 12^3x16, beta 2.427 | 0.363543(68) | 0.3635705(26) |
| SU(2) 16^3x20, beta 2.509 | 0.346293(48) | 0.3462794(12) |
| SU(2) beta 0.5; U(1) beta 0.4 | 0.876175(52); 0.802745(66) | strong coupling 0.87616; 0.80262 |
| U(1) beta 6 | 0.042592(11) | weak coupling 0.04252(6), 1/(4b) + 1/(32b^2) |
| frozen 4D L=4 with flux, 4 cases | | separate Metropolis update, within 1.5 sigma |
| frozen 4D L=2 with flux | 0.65466(45) | separate numpy code 0.6525(48) |
| equilibrium boundaries, L=4 vs bulk | 0.39734(38) | 0.39699(7) |

The U(1) beta = 6 reference error is a guess at the next term. The derivation: plaquette angles have Gaussian variance G = 1/(2 beta),
the quartic term of cos and of the action give G/2 + G^2/8.

Production used an ordered and a Haar-random start for every scan point. 204 pairs agree (chi2 = 222, worst 2.9 sigma).
Four disagree by more than 5 sigma and are treated as metastable, with half the difference added to the error: U(1) beta = 1.2 at
(L, theta) = (10, 0.4), (12, 0.2) and SU(2) beta = 8 at (8, 0.2), (10, 0.1). Autocorrelation times are of order one measurement.

## Results

`D(L)` and `Gamma(L)`, SU(2):

| beta | D(8) | D(10) | D(12) | Gamma at largest L | rate fitted, L >= 8 | published m(0++) |
|---|---|---|---|---|---|---|
| 2.0 | 0.0033(3) | 0.0003(3) | | 3.2(2.4) | (2.3(8)) | 1.76(16) |
| 2.2 | 0.0142(2) | 0.0037(3) | 0.0008(3) | 14.5(4.3) | 1.37(7) | 1.44(8) |
| 2.3 | 0.0134(2) | 0.0059(2) | 0.0022(2) | 38(4) | 0.86(3) | 1.22(2) |
| 2.4 | 0.0099(2) | 0.0041(2) | 0.0025(2) | 43(3) | 0.78(3) | 0.93 (interp.) |
| 2.5 | 0.0073(2) | 0.0026(2) | 0.0015(2) | 26(3) | 0.94(5) | 0.67 (interp.) |
| 2.7 | 0.0040(2) | 0.0013(2) | | 12(2) | (1.2(1)) | 0.365(4) |

The rate m is from `D ~ exp(-m L/2)`; values in brackets have no degrees of freedom. Only beta = 2.2 shows the glueball mass
cleanly (chi2/dof 0.2/1). At 2.3 the fit is acceptable (2.1/1) but the rate is too low. From 2.4 up a power law fits at least as
well as an exponential: for frus-cold at beta = 2.5, L >= 6, L^-4.4 has chi2/dof 0.4/2 and the exponential 17/2.
At 2.7, L^-5.5 fits L = 4 to 10 (0.5/2). **Blocks up to 12 do not see the gap at beta >= 2.4.** They see short-distance behaviour, and
fitted rates move with the window (beta = 2.5: 1.84, 1.21, 0.94 for L >= 4, 6, 8).

`L*` from Gamma = 1, statistical errors only:

| beta | decay continued with published mass | with our fitted rate | L* a sqrt(sigma) (first column) |
|---|---|---|---|
| 2.0 | 12.9(7) | 11.5(2) | |
| 2.2 | 17.4(6) | 17.9(5) | 8.1 |
| 2.3 | 20.8(3) | 26.0(8) | 7.6 |
| 2.4 | 25.0(3) | 28.6(1.0) | 6.7 |
| 2.5 | 30.1(6) | 23.3(1.0) | 5.6 |
| 2.7 | 51.5(1.2) | 15.1(3) | 5.0 |

The gap between the two columns is the real uncertainty. Both use a single exponential from the last useful block.

**Against asymptotic scaling.** In the first column L* grows by 1.45 from beta = 2.3 to 2.5 (two-loop 1/(a Lambda): 1.65; published
1/(a sqrt(sigma)): 2.0) and by 1.71 from 2.5 to 2.7 (two-loop 1.66). The late agreement is largely built in, since that column uses the
published mass; the slower early growth reflects the falling prefactor. L* is about 19 to 25 correlation lengths.

**Cost** (`cost` in `summary.json`; blocks beyond 2.7 are two-loop extrapolations):

| beta | L* | interior dimensions | boundary dimensions |
|---|---|---|---|
| 2.2 | 18 | 1.1e6 | 3.8e5 |
| 2.3 | 21 | 2.0e6 | 6.1e5 |
| 2.5 | 31 | 1.0e7 | 2.0e6 |
| 3.0 | 108 | 1.6e9 | 8.9e7 |
| 4.0 | 1400 | 4.6e13 | 2.0e11 |

Sampling such blocks is easy up to beta about 2.7. Proving the bound is not: a net of radius 1/2 on the boundary links alone has about
10^(320000) points at beta = 2.3, and every point needs a rigorous integral over 2 million dimensions. Brute force is out even in the
crossover, so a proof would need an analytic reduction of the boundary (monotonicity, convexity, renormalisation). And because
L* grows like exp(3 pi^2 beta / 11), no fixed block covers all beta: checks of this kind cannot reach the continuum limit alone.

## U(1) control

- **DS sum: fails to discriminate.** Largest G_DS over cold, flux and frus backgrounds at L = 4 / 6 / 8: SU(2) beta 2.3: 0.24 / 0.17 / 0.13;
  U(1) beta 1.05: 0.23 / 0.18 / 0.12; U(1) beta 1.2: 0.18 / 0.13 / 0.10. If the Coulomb phase is massless the true value is at least 1 for every L,
  so the sampled bound is low by a factor of 10 or more at L = 8. All SU(2) values below 1 are therefore uninformative.
- **Cold versus frustrated boundary: gives a false pass.** At U(1) beta = 1.2 the difference is 0.0003(2) at L = 10 and 12, as small as in a gapped
  theory. At beta = 1.05 it even falls like an exponential with m about 1.0 (poor fit, chi2/dof 29/1), with a naive L* of 26.
- **Weak fixed flux: exposes U(1).** Anisotropy at theta = 0.1 for L = 6, 8, 10, 12: constant 0.0036(1) at beta = 1.05 (chi2/dof 1.8/3) and 0.0041(1)
  at 1.2 (3.2/3); fitted powers L^0.14(13) and L^-0.13(11). A signal that does not decay makes Gamma grow like L^3, so the criterion
  correctly fails. We see a constant, not a power law. In the confined phase (beta = 0.9) the signal is gone by L = 8.
- **SU(2), same flux.** beta = 2.5, theta = 0.2, L = 4 to 12: 0.0116(2), 0.0066(2), 0.0006(2), -0.0002(2), -0.0000(2). At theta = 0.1 we only have
  0.0019(2) and 0.0015(2) for L = 6, 8, which alone would not exclude a slow decay.
- **But it is not a gap detector.** SU(2) at beta = 8 holds the flux in small blocks (theta = 0.1: 0.0045, 0.0042, 0.0039 for L = 4, 6, 8) and then loses it:
  0.0009(1) at theta = 0.2, L = 10, with metastable points on the way, when the flux through a face, theta L^2, is about 10 to 13. Non-abelian flux can
  unwind. U(1) also expels stronger flux in larger blocks (theta = 0.2, beta = 1.05 dies between L = 8 and 10), presumably through monopoles,
  so the U(1) plateau itself may end beyond L = 12 at theta = 0.1.

## Weakest points

1. The supremum over boundaries. All D, Gamma and G_DS are lower estimates, and U(1) shows the shortfall can be large.
2. Gamma < 1 is a stand-in for a criterion, not one of the published conditions.
3. For beta >= 2.4 L* rests on the published mass, not on decay we observed.
4. G_DS uses one Lipschitz function and single flips only; a better function could raise it.

## What failed or changed on the way

- Pilot runs with theta = 0.4 to 1.2 made U(1) look gapped, because strong flux is expelled. Weaker flux fixed that.
- theta = 0.1 for U(1), theta = 0.1 for SU(2) beta = 2.5 and the SU(2) beta = 8 runs were added after seeing the first results. The 5 sigma metastability rule was also set then.
- Some L = 10 and 12 points were dropped during the run to save time (listed in `src/production.py`).
- The influence of flips on the centre alone, and the spread over equilibrium boundaries at L >= 6, are mostly lost in noise.
- A buffer in the flip code was too small for L = 2 blocks. The tests caught it; production used L >= 4, where the buffer was large enough.
- Production took about 58 minutes on 5 processes, over the 40 planned, on a busy machine.

## Reproduce (from the project root)

    .venv/bin/python -m pytest lines/3-finite-size-mixing                      # 20 s
    .venv/bin/python lines/3-finite-size-mixing/src/validate.py               # 2 min
    .venv/bin/python lines/3-finite-size-mixing/src/analyse.py                # tables and plots from saved raw data
    .venv/bin/python lines/3-finite-size-mixing/src/production.py             # about 1 h; skips points already in results/raw.jsonl

Plots: `results/influence_max.png`, `influence_aniso.png`, `flux_fixed.png`, `gamma.png`, `lstar.png`.
