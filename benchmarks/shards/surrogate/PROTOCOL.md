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

## Outcome

Wins and losses against `random`, then functions significantly better and worse.

- 10 variables: 212/26, 11 better, 1 worse (Styblinski-Tang, 4/15): **not met**.
- 20 variables: 221/19, 11 better, 0 worse: **met**.

On Styblinski-Tang in 10 variables, 9 runs of 20 stay in the wrong basin of
several variables: the surrogate, started from 4 boxes, fits a long length scale
and hardly samples the intervals of the other basin.

# Second confirmation: covering start and outer approximation of the surrogate

Written before its runs.

- Tuning: seeds 7001 to 7010, and the seeds of the paper on Styblinski-Tang in 10
  variables (`tuning-2.jsonl`). Setting frozen: `gp_cut_3_2`.
- Confirmation: seeds 8001 to 8020, never used before, 12 functions, 10 and 20
  variables, 10 intervals per variable, 2500 equivalent evaluations.
- Main comparison: `gp_cut_3_2` against `random`, same test and same criterion of
  success as above.
- Secondary comparisons, reported whatever they show: against `two`, the
  configuration of the paper with two intervals, and against `gp_all_3_2`, the same
  surrogate minimized by local search.

In `tuning-2.jsonl`, the fields `certified` and `gap_max` of the runs `gp_cut` are
placeholders: this version gives no certificate on the surrogate.

## Outcome of the second confirmation

`python benchmarks/shards/surrogate/report.py` prints every comparison. Wins and
losses of `gp_cut_3_2`, then functions of 12 significantly better and worse.

| against | 10 variables | 20 variables |
|---|---|---|
| `random` | 221/15, 11 and 0 | 233/7, 12 and 0 |
| `two` | 162/38, 7 and 1 | 165/70, 7 and 1 |
| `gp_all_3_2` | 67/71, 0 and 0 | 89/107, 0 and 0 |

The criterion is met in both dimensions. Against `two`, the function significantly
worse is Styblinski-Tang in 10 variables, by about 1e-3 except for one run far from the optimum,
and its rotated version in 20 variables.

# Comparison with the methods of the paper

`gp_cut_3_2` on the seeds of the paper, against the runs already recorded in
`benchmarks/shards/problems`; `PYTHONPATH=src:. python
benchmarks/shards/surrogate/report_baselines.py` writes `baselines-report.txt`.
The seeds of Styblinski-Tang in 10 variables were used for tuning.

Runs reaching the optimum, of 200: 118 in 10 variables, the best baseline (DIRMIN)
80; 42 in 20 variables, against 81 for DIRMIN.
