# Confirmation of the surrogate master

Written before the confirmation runs.

- Tuning: seeds 7001 to 7010 only (`tuning.jsonl`). Setting frozen: `gp_all_3`.
- Confirmation: the 20 starting points of the paper, 12 functions, 10 and 20
  variables, 10 intervals per variable, 2500 equivalent evaluations.
- Baseline: `random`, a random box in the trust region, same starting points.
- Test: two-sided Wilcoxon signed-rank per function, Holm correction over the 12
  functions of a dimension, differences below 1e-6 counted as ties.
- Success, in each dimension: significantly better on at least 7 functions of 12
  and significantly worse on none.
