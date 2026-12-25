# The Mass Gap Experiment

**Five AI agents were pointed at the Yang–Mills mass gap, one of the open Millennium Prize Problems. This is how far they got, and what stopped them.**

> **This does not solve the problem.** Nobody expected it to. No human expert has reviewed the proofs here. Every result is about a lattice or a simplified model, and none of them survives the continuum limit, which is where the prize problem lives.

![Coupling ranges with a claimed proof of the SU(3) lattice mass gap](https://cdn.jsdelivr.net/gh/lucabrbi/mass-gap-experiment@main/figures/su3_reach.png)

## The question

Yang–Mills theory describes the force that holds atomic nuclei together. Its waves should be massless, like light, yet its lightest particle appears to have a positive mass. Simulations show this *mass gap* clearly. Nobody has proved it.

The usual route is to put the theory on a grid (a lattice) and then shrink the spacing to zero. The coupling β tells you where you are: small β is a coarse grid where proofs are possible, and β → ∞ is the real world.

## What came out

| | Attack | Result | Status |
|---|---|---|---|
| 1 | [Strong coupling](lines/1-strong-coupling/NOTES.md) | SU(3) on an infinite 4D lattice has a mass gap for every 0 < β ≤ 0.90. The best explicit range we could verify in other papers is 0.77 | Computer-assisted proof |
| 2 | [Hamiltonian](lines/2-hamiltonian/NOTES.md) | A gap bound independent of lattice size, for SU(N) at strong coupling. For SU(3) in 3 space dimensions the range is about 101 times wider than the one explicit bound we found | Proof |
| 3 | [Simulation](lines/3-finite-size-mixing/NOTES.md) | Proving the SU(2) lattice gap by checking one finite block would need blocks of at least roughly 21–26 cells per side at β = 2.3. Brute force is hopeless | Numerical |
| 4 | [Simplified model](lines/4-hierarchical-rg/NOTES.md) | Rigorous two-sided string tension in the Migdal–Kadanoff model, for every SU(2) coupling 0 < β ≤ 20 | Computer-assisted proof, **model only** |
| 5 | [Barriers](lines/5-barriers/NOTES.md) | Two classes of proof method cannot reach all couplings | Proof, partly relying on a cited theorem |

The full story is in **[PAPER.md](PAPER.md)**.

## What stopped it

All five lines hit the same wall from different sides: **every method that works needs the coupling to be strong, and the real theory is the weak-coupling limit.**

- Lines 1 and 2 treat the interaction as a small disturbance. It stops being small.
- Line 3 shows a finite check needs blocks that grow exponentially with β.
- Line 4 follows the flow all the way in a simplified model, but the model also "confines" 4D U(1), which is known to be wrong. So its answer cannot be trusted for the real theory.
- Line 5 proves part of this: a method that would work equally well for U(1) must fail.

## How new is it?

Each agent had to search the literature first. "We did not find this" is the strongest claim made here, never "this is the first". This area was moving weekly in late 2026, and much of what we compare with is unrefereed. The [paper](PAPER.md#novelty) lists what overlaps with earlier work.

## Run it

Python 3.12, and `clang` for the simulator. Built and tested on an Apple M4 Pro.

```bash
python3.12 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python -m pytest lines
```

The tests take a little over a minute. To redo the main certificate from scratch (about 7 minutes):

```bash
.venv/bin/python lines/1-strong-coupling/src/main.py 0.9
```

Each line's `NOTES.md` ends with its own commands. [verification/](verification/README.md) holds second checks written separately from the code they check.

## Found a mistake?

Please open an issue. The places most likely to be wrong are listed in the [paper](PAPER.md#where-to-look-for-errors).

## How it was made

The mathematics, code and text were produced by AI agents: five working in parallel, and a sixth that set the rules, checked the results and wrote this up. The rules they worked under are in [BRIEF.md](BRIEF.md). Licence: [MIT](LICENSE).
