<!--
 Copyright 2026 Simone Coniglio

 This work is licensed under the Creative Commons Attribution-ShareAlike 4.0
 International License. To view a copy of this license, visit
 http://creativecommons.org/licenses/by-sa/4.0/ or send a letter to Creative
 Commons, PO Box 1866, Mountain View, CA 94042, USA.
-->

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

## Second confirmation: covering start and outer approximation of the surrogate

Written before its runs.

- Tuning: seeds 7001 to 7010, and the seeds of the paper on Styblinski-Tang in
  10 variables (`tuning-2.jsonl`). Setting frozen: `gp_cut_3_2`.
- Confirmation: seeds 8001 to 8020, never used before, 12 functions, 10 and 20
  variables, 10 intervals per variable, 2500 equivalent evaluations.
- Main comparison: `gp_cut_3_2` against `random`, same test and same criterion
  of success as above.
- Secondary comparisons, reported whatever they show: against `two`, the
  configuration of the paper with two intervals, and against `gp_all_3_2`, the
  same surrogate minimized by local search.

In `tuning-2.jsonl`, the fields `certified` and `gap_max` of the runs `gp_cut`
are placeholders: this version gives no certificate on the surrogate.

## Outcome of the second confirmation

`python benchmarks/shards/surrogate/report.py` prints every comparison. Wins and
losses of `gp_cut_3_2`, then functions of 12 significantly better and worse.

| against | 10 variables | 20 variables |
|---|---|---|
| `random` | 221/15, 11 and 0 | 233/7, 12 and 0 |
| `two` | 162/38, 7 and 1 | 165/70, 7 and 1 |
| `gp_all_3_2` | 67/71, 0 and 0 | 89/107, 0 and 0 |

The criterion is met in both dimensions. Against `two`, the function
significantly worse is Styblinski-Tang in 10 variables, by about 1e-3 except for
one run far from the optimum, and its rotated version in 20 variables.

## Comparison with the methods of the paper

`gp_cut_3_2` on the seeds of the paper, against the runs already recorded in
`benchmarks/shards/problems`; `PYTHONPATH=src:. python
benchmarks/shards/surrogate/report_baselines.py` writes `baselines-report.txt`.
The seeds of Styblinski-Tang in 10 variables were used for tuning.

Runs reaching the optimum, of 200: 118 in 10 variables, the best baseline
(DIRMIN) 80; 42 in 20 variables, against 81 for DIRMIN.

## Improvements: cheaper boxes and a final local optimization

In 10 and 20 variables a box costs about 50 evaluations, so that the 20 covering
boxes take 20 % to 47 % of the budget in most cases. The modes `gp_cut_3_c_i_r`
use `c` covers, `i` iterations per box (0: the default, 40), and `r` evaluations
per variable kept for a local optimization over the whole design space.

- Tuning, written before its runs: `gp_cut_3_2_0_0` (the current method),
  `gp_cut_3_2_0_10`, `gp_cut_3_2_10_10`, `gp_cut_3_2_5_10`, `gp_cut_3_1_10_10`,
  `gp_cut_3_1_5_10`; 7 functions, 10 and 20 variables, seeds 7011 to 7014.
- Choice: one setting for both dimensions, the lowest mean rank over all the
  functions, dimensions and seeds, values within 1e-6 being ties.
- Then one confirmation on seeds never used, against the current method, and a
  comparison with the methods of the paper on the seeds of the paper.

Outcome of the tuning (`tuning-3.jsonl`), mean ranks: `2_10_10` 2.94, `1_10_10`
3.28, `1_5_10` 3.36, `2_5_10` 3.46, `2_0_10` 3.63, `2_0_0` (current) 4.33.
Setting frozen by the rule: `gp_cut_3_2_10_10`.

Third confirmation, written before its runs: seeds 9001 to 9020, never used, 12
functions, 10 and 20 variables, against `gp_cut_3_2`. Same tests as above.
Success, in each dimension: significantly better on more functions than worse,
and at most one function significantly worse. The comparison with the methods of
the paper, on its seeds, is reported whatever it shows.

Outcome of the third confirmation (`third-report.txt`, written by
`report_third.py`): criterion met. Against `gp_cut_3_2`, 103/33 in 10 variables
(4 functions significantly better, 0 worse) and 180/18 in 20 variables (8, 0).
On the seeds of the paper, optimum reached in 154 runs of 200 in 10 variables
(DIRMIN 80) and 131 in 20 variables (DIRMIN, paired 81); no method of the paper
is significantly better on any function. In 20 variables Ackley is solved in 18
runs of 20, its shifted version in 2.

## Shifted functions and short cantilever

Written before the runs. The method is frozen: `gp_cut_3_2_10_10`.

- Shifted bounds (`benchmarks/run_shifted.py`): Rastrigin, Ackley, Griewank and
  Styblinski-Tang, 10 and 20 variables, the 20 seeds, budget and settings of the
  paper for every method (GEKPLS: 200 evaluations, 10 variables). Same tests.
  The outcome is reported whatever it is. Three of these functions were used to
  tune the method, with other seeds and other variants of Styblinski-Tang.
- Cantilever (`benchmarks/cantilever/surrogate_study.py`): problem, first box,
  nine probes and 56000 designs of `box_low`. The frozen setting is transposed
  without tuning: two covers of the 54 poses, i.e. 20 boxes; a quarter of the
  iterations of a box, as 10 for 40 on the analytic problems, i.e. 450 for 1800;
  10 designs per variable, i.e. 1080, for the final MMA. This is the run
  compared with the table of the paper. Controls: the same run with a random box
  of the trust region instead of the surrogate, seeds 1 and 2; the surrogate
  with 1800 iterations per box. One run each: no statistical claim.

Outcome on the shifted bounds (`shifted-report.txt`, `report_shifted.py`).
Optimum reached, of 80 runs: 61 in 10 variables (DIRMIN 40) and 41 in 20 (the
swept configuration with two intervals 32, DIRMIN 20). Significantly worse on
Griewank in 10 variables than DIRMIN, CMA-ES, MLSL and the multistart, and on
Ackley in 20 than CMA-ES and TuRBO. The control value of GEKPLS was not
reproduced (9.018 for 10.459, Ackley, 10 variables, seed 101); that of TuRBO
was.

Outcome on the cantilever (`cantilever/`), compliance after and before the final
MMA: surrogate, 450 iterations per box, 81.43 and 82.01; surrogate, 1800
iterations, 82.13 and 82.31; random boxes, 82.36 and 82.49 (seed 1), 81.97 and
82.32 (seed 2). Published: `box_low` 82.07, multistart 82.38, tunneling 82.92,
MMA 84.03. One run each: no statistical claim. The runs were interrupted by a
restart of the machine and resumed from their caches.

## Number of intervals against the methods of the paper

Written before the runs. The comparison with the established methods was made with
ten intervals per variable only, whereas the runs with 7 and 13 intervals of
`../masters/intervals-report.txt`, on other seeds, show that this number favours
the method.

- Runs: `gp_cut_3_2_10_10` with 7 and 13 intervals (`run-density.sh`), 10 and 20
  variables, the ten functions of the comparison and the four functions with
  shifted bounds, on the 20 seeds of the paper. Nothing else changes; two covers
  give 14 and 26 first boxes. The runs of the other methods are those already
  recorded.
- Tests: those of the comparison with ten intervals, for each number of intervals.
- The outcome is reported whatever it is, for the three numbers of intervals,
  including in the abstract.
- DIRECT with local bias is run again with its volume and length tolerances set to
  zero (`direct_full`), since those of SciPy stop it long before its budget.

Outcome (`density-report.txt`, written by `report_density.py`), runs reaching the
optimum. Ten functions, of 200: 10 variables, 111, 154 and 110 with 7, 10 and 13
intervals, DIRMIN 80; 20 variables, 87, 131 and 74, DIRMIN 81. Shifted bounds, of
80: 10 variables, 55, 61 and 39, DIRMIN 40; 20 variables, 64, 41 and 16, best
established method 20. With ten intervals no method is significantly better on any
of the ten functions; with 7 and 13 several are, on one or two. In 20 variables the
advantage on the ten functions is clear with ten intervals only. Without its
tolerances DIRECT reaches the optimum of Styblinski-Tang in 10 variables, and is
better than ten intervals on the shifted Ackley function in 20.

## Data profiles of the surrogate master

Written before the runs. The runs of the surrogate master kept their final value
only, so that no data profile could be drawn for it, whereas the histories of the
other methods are recorded.

- Runs: `gp_cut_3_2_10_10` with 7, 10 and 13 intervals, 10 and 20 variables, the
  fourteen functions and the 20 seeds of the paper, again, with their history
  (`run-history.sh`, files `history-*.jsonl`). The runs are deterministic: each
  final value is compared with the one already published.
- Profiles: 20 targets per function, generated by `gemseo-benchmark` from the
  histories of all the methods compared, the last one being the optimum, or the
  best value found when no run reaches it. The ten functions with their original
  bounds and the four with shifted bounds are treated separately.
- These targets are taken from the runs which reach the optimum, hence from the
  runs of the surrogate master alone on the functions that it is the only one to
  solve. A second set of targets, which depends on no method, is therefore used as
  a check, added before any result was seen: 20 distances to the optimum in
  geometric progression from the median distance of the twenty starting points to
  the tolerance of the success criterion.
- Measure: area under the profile over the 2500 evaluations. The areas are
  compared by a 95 % bootstrap interval of the difference, paired by seed
  (10 000 samples), for each number of intervals. GEKPLS-EGO, whose budget is 200
  evaluations, is not compared. A run which failed has a zero area.
- The outcome is reported whatever it is, for the three numbers of intervals.

Outcome (`profiles-report.txt`, written by `report_profiles.py`).

- The runs are not strictly deterministic, contrary to what is written above: 24
  final values of 1680 differ from those published, and the optimum is reached in
  two more runs (7 intervals, 20 variables, rotated Styblinski-Tang; 13 intervals,
  20 variables, shifted Rastrigin). The no-good constraints of the programs were
  written in the order of a Python set, which changes from one process to the
  other and with it the box chosen among equivalent ones. With a fixed
  `PYTHONHASHSEED`, three repetitions of four runs give identical histories; it is
  now fixed by `run_all`. The package sorts these boxes. The published numbers of
  runs are kept, and the profiles are those of the new runs.
- Area, original bounds: 10 variables, 0.58, 0.65 and 0.54 with 7, 10 and 13
  intervals, DIRMIN 0.67, next established method 0.60; 20 variables, 0.55, 0.55
  and 0.45, DIRMIN 0.67. Shifted bounds: 0.60, 0.56, 0.50 against 0.65, and 0.58,
  0.47, 0.41 against 0.50. DIRMIN has a significantly larger area in all cases but
  one, 7 intervals in 20 variables with shifted bounds.
- With the targets which depend on no method, the area is larger than that of
  DIRMIN with ten intervals in 10 variables (0.57 against 0.53) and with 7 and ten
  intervals with shifted bounds in both dimensions; DIRMIN remains ahead in 20
  variables with the original bounds.

## Trust region of the surrogate master

Written before the runs. On the short cantilever, a random box of the trust region
is significantly better than the surrogate, which has no trust region
(`runs/cantilever-repeats`). A trust region is therefore tried on the analytic
functions, not on the cantilever.

- Candidates, all with the setting `3_2_10_10`: `gp_cut`, the current method;
  `gp_tr`, the surrogate minimized over the trust region of the random choice (at
  most two variables changed); `gp_wide`, at most a quarter of the variables
  changed from the best box; `gp_mix`, `gp_tr` for the first and third probes and
  `gp_cut` for the second and fourth.
- Control, not a candidate: `random_box_0_2_10_10`, a random box of the trust
  region, with the same first boxes, iterations per box and final local
  optimization. The random choice of the comparisons above had neither the
  covering boxes nor the final optimization.
- Tuning: 7 functions of the third tuning, 10 and 20 variables, 10 intervals,
  seeds 7021 to 7024, never used.
- Choice: one setting for both dimensions, the lowest mean rank among the four
  candidates, values within 1e-6 being ties. If it is `gp_cut`, the method is kept.
- If another setting is chosen: confirmation against `gp_cut` and the control on
  12 functions and seeds never used, then the cantilever with design seeds never
  used. The outcome is reported whatever it is.

Outcome of the tuning (`region-report.txt`, written by `report_region.py`), mean
ranks: `gp_cut` 2.28, `gp_wide` 2.46, `gp_mix` 2.50, `gp_tr` 2.77. The method is
kept by the rule, and no confirmation is run. In 10 variables the four settings
are close (2.39 to 2.62); in 20, `gp_cut` is ahead (2.02 against 2.52 or more).

Against the control, which has the same first boxes and final optimization,
`gp_cut` has 18 wins and 3 losses in 10 variables, 21 and 4 in 20: its advantage
on these functions is not due to the covering boxes or to the final optimization.
These are tuning runs, four seeds per function, without a test.

## Effect of the first boxes

Written before the runs. The repetitions of the cantilever draw the covers at
random, whereas the method uses a deterministic rule. Question: do random covers
make the surrogate master worse? `gp_cut_3_2r_10_10` (random covers) against
`gp_cut_3_2_10_10` (the runs `region-tuning-*`), same 7 functions, dimensions and
seeds, i.e. 56 pairs which differ by the first boxes only. Two-sided Wilcoxon
signed-rank test on the 28 pairs of a dimension, after division of the
differences by the range of the values of the function in this dimension; level
5%. The outcome does not change the method.

Outcome (`covers-report.txt`, written by `report_covers.py`): random covers are
better in 9 pairs and worse in 5 in 10 variables (p = 0.16), better in 11 and
worse in 10 in 20 (p = 0.38). No effect of the first boxes is shown on these
functions; with 28 pairs per dimension, a small one is not excluded, nor is an
effect on the 54 poses of the cantilever.
