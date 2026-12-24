# How far can five AI agents get on the Yang–Mills mass gap?

*24 December 2026. Not peer reviewed. No human expert has checked the proofs.*

## Summary

We gave five AI agents one open Millennium Prize Problem, the Yang–Mills mass gap, and asked how far they could get and what would stop them. They did not solve it. They produced:

1. a computer-assisted proof that 4D SU(3) lattice Yang–Mills has a mass gap for 0 < β ≤ 0.90;
2. an explicit, volume-independent gap bound for the SU(N) lattice Hamiltonian at strong coupling;
3. a numerical estimate of what a finite, computer-checked proof of the SU(2) lattice gap would cost;
4. certified string tensions in a solvable simplified model;
5. two theorems about which kinds of proof cannot work.

Labels: **PROVED** (written proof), **CERTIFIED** (proof plus rigorous computation), **NUMERICAL** (evidence only), **CONJECTURE**.

## 1. The problem, and what changed in 2026

The [Clay problem](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf) asks for a quantum Yang–Mills theory on four-dimensional space-time, for every compact simple gauge group, with a gap Δ > 0 between the vacuum and everything else.

The existence half has moved. In November 2026 a [working group](https://github.com/yang-mills-group/YM) chaired by David Gross gave its opinion that a submission from OpenAI, checked in the Lean proof assistant, constructs such a theory as a scaling limit of lattice gauge theory. The group says the submission does **not** prove a mass gap, or that the infinite-volume limit is unique. We have not checked that work and use nothing from it. The gap remains open, and it is the subject here.

**Conventions.** Weight exp(β Σ Re tr U_p / N) over plaquettes, so β = 2N/g². Small β is strong coupling. The continuum limit is β → ∞; for SU(3), simulations meet continuum behaviour near β = 6.

## 2. Results

### 2.1 An SU(3) lattice mass gap up to β = 0.90

**Theorem 1 (CERTIFIED).** Take SU(3), four dimensions, infinite volume and 0 < β ≤ 0.90. All infinite-volume states agree on local gauge-invariant observables, their truncated correlations decay exponentially, and the transfer matrix has a unique vacuum and a gap m ≥ ½ log(0.9/β) + 0.0057.

| β | 0.2 | 0.4 | 0.6 | 0.8 | 0.9 |
|---|---|---|---|---|---|
| contraction constant (must be below 1) | 0.0222 | 0.1016 | 0.3011 | 0.6681 | 0.9885 |
| gap at least | 1.904 | 1.143 | 0.600 | 0.201 | 0.0057 |

*Idea.* Fix a quarter of the links to 1 by choice of gauge and integrate out another quarter exactly. Then bound how strongly each remaining link can influence the others. If the total influence is below 1, correlations must decay. Two steps make SU(3) work: the main part of the resulting interaction, including its cubic term, is exactly linear in each link; and the spectral gap of one link reduces to the lowest eigenvalue of an explicit matrix.

These numbers are weak lower bounds, not estimates. The true gap at β = 0.9 should be near 12. [Full proof](lines/1-strong-coupling/NOTES.md).

### 2.2 A volume-independent Hamiltonian gap

Write the Kogut–Susskind Hamiltonian as (g²/2)h + constant, with h = Σ C_e − x Σ Re tr U_p and x = 4/g⁴. Let q = 2(d−1), with d the number of space dimensions.

**Theorem 2 (PROVED).** On every open box, and every torus with even sides of at least 4, for 0 ≤ x ≤ x* = (N²−1)^{3/2}/(4qN³),

gap(h) ≥ ((N²−1)/N) · (1 + √(1 − x/x*)).

For SU(2) the constant improves to x* = 3/(16q). In three space dimensions this covers g² ≥ 9.24 for SU(2) and g² ≥ 8.74 for SU(3).

*Idea.* Write the ground state as an exponential and solve for the exponent by a contraction, in a norm where gauge invariance makes every link maximally mixed. That is what keeps the constants small.

There are also certified gaps for one SU(2) plaquette at every coupling, and for two plaquettes with g² ≥ 0.59. [Full proof](lines/2-hamiltonian/NOTES.md).

### 2.3 What a finite check would cost

In principle, exponential decay follows from a finite computation showing that a block's interior barely feels its boundary. We measured this for 4D SU(2) by Monte Carlo, with U(1) as a control because it has a massless phase.

**NUMERICAL.** An optimistic block size is 21–26 cells per side at β = 2.3, and 23–30 at β = 2.5. At β = 2.7 the data allow anything from 15 to 52. Asymptotic scaling then suggests growth like exp(3π²β/11). Even at β = 2.3, a crude net over the boundary has about 10^320000 points.

**A negative result.** The direct influence measure could not tell SU(2) from massless U(1): it gave 0.13 and 0.10 where a massless phase needs at least 1. Sampling boundaries misses the worst ones badly. A weak magnetic flux on the boundary does expose the U(1) phase, but losing that flux is not evidence of a gap. [Details](lines/3-finite-size-mixing/NOTES.md).

### 2.4 A simplified model, followed all the way

The Migdal–Kadanoff recursion replaces the real lattice by a hierarchical one where the flow from weak to strong coupling is an explicit map. That the SU(2) model confines at every coupling was announced by Ito in 1985. We add numbers.

**Theorem 3 (CERTIFIED, model only).** For SU(2) with scale factor 2 and every β in [1, 20], the string tension σ satisfies

10.64 ≤ σ / (β^p 2^{−8β}) ≤ 11.60, with p = 4 ln 4 / 15.

The range 0 < β ≤ 1 is covered too, along with single couplings up to β = 160, where σ is about 10^−383. The ratio to the smooth scaling law wobbles, with a certified size of about 3·10⁻⁴ at finite β. That the wobble never dies out is a **CONJECTURE**.

**This says nothing about real Yang–Mills.** The same model confines 4D U(1) at every coupling, which is wrong. Its SU(2) string tension is 2000 to 3000 times too small in the range where simulations exist. [Details](lines/4-hierarchical-rg/NOTES.md).

### 2.5 What cannot work

**Theorem 4 (PROVED, given the known massless phase of 4D U(1)).** Consider any criterion that sees a theory only through how strongly single links influence each other in total variation. If it is sound for U(1) and SU(2), it must reject 4D SU(2) at every β above some finite β*.

**Theorem 5 (PROVED).** For SU(2) in d ≥ 2 dimensions, let J be the largest effect a block's boundary can have on gauge-invariant observables in its middle. There is a constant C_d such that J ≥ ½ whenever β/(1 + log β) ≥ C_d M⁴, where M is the block side. In four dimensions C₄ = 16200 is enough. So no fixed block size works for all β.

A third theorem combines the two. The massless phase is a theorem of Guth and of Fröhlich and Spencer that we cite but could not read in full. [Proofs](lines/5-barriers/NOTES.md).

## 3. What stopped each line

| Line | Where it stops | Why |
|---|---|---|
| 1 | β ≈ 0.905 | Worst cases are added up though they cannot all happen together. Beyond that, asking for contraction under *every* boundary is much stronger than having a gap |
| 2 | g² ≈ 9 | The magnetic term is treated as a perturbation of the electric one |
| 3 | β ≈ 2.2–2.4 | Larger β needs blocks bigger than the 12 cells we could run |
| 4 | the model itself | The inequality linking it to the real theory is false for U(1) and unproved for SU(2) |
| 5 | method classes only | It says which information is not enough, not what would be enough |

The common wall is weak coupling. The mass should shrink there like exp(−const/g²), a size no expansion around a solvable point can see. A proof has to use something special to simple non-abelian groups, and it has to work at a length scale that grows without limit in lattice units. Nothing here does that.

## Novelty

These are statements about what a limited search found, not priority claims.

- **Theorem 1.** The gauge choice, the exact integration step (for SU(2)) and the contraction method were already published in preprints. We did not find the SU(3) version or the range 0.90. The largest earlier SU(3) range we could read is [0.77](https://zenodo.org/records/23895262), unrefereed. A search result also described a GitHub repository claiming β = ln 8 ≈ 2.08; the page was not available when we tried it, so we could not assess it. For SU(2) we have no improvement: a [preprint of 20 December 2026](https://zenodo.org/records/25434121) announces 0.814.
- **Theorem 2.** Explicit volume-independent bounds were known. For SU(3), an earlier [preprint](https://arxiv.org/abs/2503.15539) proves the same size of gap for a coupling ratio up to 1/648; ours reaches 0.157, about 101 times further. We did not find the method or these constants elsewhere.
- **Theorem 3.** Confinement in the model is Ito's. We did not find certified two-sided values. The formula for p may already be in older papers we could not read.
- **Theorem 4.** The idea of testing arguments on U(1) is folklore. We did not find this precise form.
- **Theorem 5** is a variant. A [preprint](https://hexagonmath.org/2610.00341v3) already has the same growth rate for a related condition.

## How it was checked

A sixth agent wrote the rules, then acted as referee. It read the main written proofs of lines 1, 2 and 5 step by step. It recomputed the key bounds of Theorem 1 with a different formula, and three values behind line 4 with separate code. It re-ran the β = 0.90 certificate and the full line 4 interval cover from scratch, and rebuilt the line 3 tables from raw data. It also corrected an outdated literature comparison.

The referee is an AI as well, so it may share the blind spots of the agents it checked. This is no substitute for review by a mathematician. Not independently recomputed: the SU(3) and U(1) numbers of line 4, the small-system certificates of line 2, and the simulation runs themselves.

## Where to look for errors

1. `lines/1-strong-coupling/src/cover.py`: home-made interval arithmetic. It assumes correctly rounded basic operations and accurate `sin`, `cos` and `log`. The margin at β = 0.90 is about 1%; at 0.80 it is comfortable.
2. The key lemma of Theorem 2, on the weights of the channels of one link.
3. The error-tracking code in `lines/4-hierarchical-rg/src/mkball.py`.
4. The constant 16200 in Theorem 5, which has little slack.
5. The novelty statements. Many sources were preprints, and some were read only as abstracts or search summaries. Each `NOTES.md` says which.

## What we would try next

- Larger blocks in line 1, which would let worst cases cancel instead of add.
- A formal proof of Theorem 2 in Lean. It is short and uses no heavy computation.
- A weak-coupling theorem with explicit constants for the simplified model, to cover all β.
- A boundary test in the style of line 3 that provably separates U(1) from SU(2).
