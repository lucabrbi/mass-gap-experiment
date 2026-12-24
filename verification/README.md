# Second checks

Written after the five lines were finished, by a separate checker, using different formulas from the ones being checked.
They are floating-point or high-precision comparisons, **not** proofs.

| script | what it checks | how | time |
|---|---|---|---|
| `check_line1_su3.py` | the bounds behind the SU(3) theorem at beta = 0.90 | the one-link integral recomputed from a Bessel determinant formula, then a dense scan and an independent row sum | about 1 min |
| `check_line4_mk.py` | three string tensions of the hierarchical model | plain 40-digit quadrature of the flow | 3 s |

Also done by the checker, without a script: the written proofs of lines 1, 2 and 5 were read step by step; the full beta = 0.90 certificate
and the full interval cover of line 4 were re-run from scratch and matched the saved results (line 4's saved file is that clean run);
the tables of line 3 were rebuilt from the raw data and were identical.
