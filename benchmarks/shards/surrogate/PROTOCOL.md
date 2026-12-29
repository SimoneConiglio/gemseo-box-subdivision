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

## Repetitions on the short cantilever

Written before the runs. The method is frozen: the settings of the run
`surrogate_450`, i.e. 450 iterations per box, a budget of 56000 designs and 1080
of them for the final MMA.

- The runs above start from the same 20 boxes, which contain no random number.
  Here, the order of the intervals of each variable in the two covers is drawn at
  random (`--design-seed`); the first box remains that of the initial design.
- Surrogate and random boxes of the trust region, five runs each, design seeds
  101 to 105, never used. The two runs of a seed start from the same 20 boxes, and
  the random choices use the same seed.
- Measure: the best feasible compliance at the end of the budget. The minimum, the
  median and the maximum of the five runs are reported, and all the values.
- Test: two-sided exact Mann-Whitney test between the two groups at the level of
  5%. The pairs are not used by the test: with five pairs, a signed-rank test
  cannot reach this level.
- The surrogate is said to be better than random boxes on this problem if this
  test is significant in its favour. The outcome is reported whatever it is, and
  the runs above are not added to the groups.
- Script: `run-cantilever-repeats.sh`, in the packages of the runs above
  (`cantilever-conda.txt`, `cantilever-pip.txt`). The two runs of a seed are made
  at the same time on the same machine, one thread each.

Outcome, compliance at the end of the budget, design seeds 101 to 105.

- Surrogate: 82.13, 82.75, 82.00, 82.73, 82.35 (minimum 82.00, median 82.35,
  maximum 82.75).
- Random boxes: 81.94, 81.76, 82.23, 81.85, 81.95 (81.76, 81.94, 82.23).
- Mann-Whitney test: U = 23, p = 0.032. The difference is significant in favour of
  the random boxes: the surrogate is not better on this problem, it is worse.

The first boxes of these runs are not those of the method, which contain no
random number: the runs compare the two choices of the following boxes, and are
not repetitions of `surrogate_450`. On the analytic problems, the seed changes the
starting point and the rule which gives the first boxes is kept.

## Four probes on the short cantilever

Written before the runs. The runs above have nine probes per iteration, as the
outer approximation, whereas the surrogate was tuned and confirmed with four. Two
consequences: the surrogate is updated 12 times only, against about 30 on the
analytic problems; and, its weight of the standard deviation being 0, 1, 2 and
then 3 for every other probe, six boxes of nine are those of the largest weight,
against one of four.

- Runs: the surrogate with four probes, everything else unchanged (450 iterations
  per box, 56000 designs, 1080 of them for the final MMA), design seeds 101 to
  105, i.e. from the same 20 boxes as the runs above. The setting is that of the
  analytic problems and is not tuned on this problem.
- The random boxes are not run again: the five runs above are the reference. They
  have nine probes, hence 12 updates of the best box, which is a limit of the
  comparison, in favour of the surrogate.
- Main test: surrogate with four probes against random boxes, two-sided exact
  Mann-Whitney test at the level of 5%, as above. Secondary: against the
  surrogate with nine probes, same test. The five values of the references were
  known when this was written.
- One more run, with the deterministic covers of the method (`rule`), reported
  beside `surrogate_450` (81.43) and the two random runs from the same boxes
  (82.36 and 81.97), without a test and not added to the five.
- The outcome is reported whatever it is, with the runs with nine probes.
- Script: steps `check4` and `run4` of `run-cantilever-repeats.sh`.

Change during the runs, before any result: the sub-problem of MMA is solved by
`benchmarks/cantilever/fast_mma.py`, twice as fast, and its solutions are stored
to resume an interrupted run. Its results are identical bit for bit on 410 calls
of two short runs, and the values of `check4` are unchanged.

Outcome (`repeats-report.txt`):

- Four probes, seeds 101 to 105: 82.23, 82.55, 81.97, 82.11, 81.68, median 82.11.
- Main test, against the random boxes (median 81.94): p = 0.421, no significant
  difference. Secondary, against nine probes (median 82.35): p = 0.222.
- With the covers of the method: 82.40, against 81.43 with nine probes.
- The surrogate is not better than the random boxes on this problem, although the
  comparison favours it.
- The runs were interrupted and resumed from their stored analyses, partly before
  and partly after the change of the sub-problem solver of MMA.

Correction of the test: the runs of a seed share their 20 first boxes, so that the
Mann-Whitney test fixed before the runs, which assumes independent samples, is not
valid. With the exact paired Wilcoxon test: nine probes against random boxes,
p = 0.19 (instead of 0.032); four probes against random boxes, p = 0.63; four
against nine probes, p = 0.19. With five pairs, the smallest p-value is 0.0625. No
difference is thus significant, in either direction.
