<!--
 Copyright 2026 Simone Coniglio

 This work is licensed under the Creative Commons Attribution-ShareAlike 4.0
 International License. To view a copy of this license, visit
 http://creativecommons.org/licenses/by-sa/4.0/ or send a letter to Creative
 Commons, PO Box 1866, Mountain View, CA 94042, USA.
-->

# Solvers of the literature as the master of the bi-level formulation

`benchmarks/master_solvers.py`; environment: `setup.sh <directory>
<repository>`.

## Trial, written before its runs

- 10 variables, 10 intervals, 2500 equivalent evaluations; `rastrigin_shifted`,
  `ackley_shifted`, `griewank_shifted`, `styblinski_tang_rotated`; seeds 10001
  to 10005, never used.
- Common to all: the 20 covering boxes, 10 iterations per box, the final local
  optimization of 10 evaluations per variable. Only the choice of the boxes
  differs.
- Solvers with their default settings: NOMAD 4.6.0, RBFOpt 4.3.0 (Bonmin,
  Ipopt), CASMOPOLITAN (settings of its script on categorical problems), SMAC
  2.4.1 (random forest), CMA-ES with margin (cmaes 0.13.1). NOMAD and CMA-ES
  start from the best covering box, the others receive the 20 boxes and their
  values.
- References: `gp` (the surrogate master, frozen), `gpseq` (the same surrogate,
  one box at a time, as the solvers above), `oa` (the outer approximation),
  `randomtr` (random box of the trust region), `uniform` (random box).
- Purpose: check the solvers and select those of the full comparison. Mean ranks
  over the 20 runs, values within 1e-6 being ties. No statistical claim.

Checks before the runs: the values of the 20 covering boxes are identical in the
loop of the package and in the driver; `gp` reproduces a recorded run exactly.

Added during the trial, after 167 runs and before any comparison of the solvers.

- 11 runs failed: the tolerances of GEMSEO on the loop over the boxes, and a
  budget spent inside a gradient, were not handled by the driver. Both are
  corrected, and only the runs without a result are launched again.
- The same tolerances, and the stop after 20 iterations without progress, end
  the loop of the package before its budget: `gp` stops below 2300 evaluations
  in 10 runs of 20, most often once the optimum is found. The variants `gpfull`
  and `oafull` ignore both, so as to spend the budget as the solvers do.

## Outcome of the trial (`trial-report.txt`, written by `report_trial.py`)

240 runs, 20 per solver. Mean rank and runs reaching the optimum: RBFOpt 3.60,
13; `gpfull` 3.95, 13; `gpseq` 4.00, 13; `gp` 4.05, 12; NOMAD 5.00, 10;
CASMOPOLITAN 5.78, 8; CMA-ES with margin 6.80, 3; `oafull` 8.20, 1; `oa` 8.47,
1; `randomtr` 8.50, 1; SMAC 8.88, 1; `uniform` 10.78, 0. Median time of
CASMOPOLITAN: 16 minutes per run, against 15 to 36 s for RBFOpt, NOMAD and the
surrogate master. The surrogate master was tuned on some of these functions with
other seeds; the solvers have their default settings. Seed 10002 of CASMOPOLITAN
on `rastrigin_shifted` failed in its session, before the correction of the
driver, and was run again.

## Full comparison, written before its runs

- Masters: `rbfopt`, `nomad`, `gpfull`, `oafull`, `randomtr`, `uniform`. The two
  masters of the package run with their whole budget, as the others do. Left out
  after the trial: SMAC and CMA-ES with margin (1 and 3 optima of 20),
  CASMOPOLITAN (16 minutes per run). `gp`, `gpseq` and `oa` are close to the
  variants kept.
- 12 functions, 10 and 20 variables, seeds 11001 to 11020, never used;
  everything else as in the trial. 2880 runs.
- RBFOpt needs one point more than the variables: in 20 variables it receives a
  21st box, the next of the covering design, paid out of its budget.
- Tests: two-sided Wilcoxon signed rank per function, Holm correction over the
  12 functions of a dimension and a pair of masters, differences below 1e-6
  being ties.
- Question 1, whether the formulation serves several solvers: each of `rbfopt`,
  `nomad`, `gpfull` and `oafull` against `randomtr` and `uniform`. A master is
  said to do better than random boxes in a dimension if it is significantly
  better than both on at least 7 functions of 12 and significantly worse than
  either on none.
- Question 2, which master to keep: `rbfopt`, `nomad` and `gpfull` against each
  other; runs reaching the optimum, mean ranks, and functions significantly
  better and worse. If no function separates two masters, they are reported as
  equivalent on this set.
- The surrogate master was tuned on several of these functions with other seeds;
  the other masters have their default settings. The outcome is reported
  whatever it is.

## Outcome of the full comparison (`full-report.txt`, written by `report_full.py`)

2880 runs, none missing. Eight runs of NOMAD crashed twice: NOMAD fails on a
long series of refused evaluations, which it received once the budget was spent.
The driver now gives it the worst value until it stops; five recorded runs
repeated with this change return the same values, and the eight runs were
launched again.

| Master | rank 10 | optima 10 (/240) | rank 20 | optima 20 (/240) |
|---|---|---|---|---|
| `gpfull` | 1.88 | 189 | 1.71 | 152 |
| `rbfopt` | 2.43 | 150 | 2.18 | 107 |
| `randomtr` | 3.47 | 60 | 3.23 | 19 |
| `nomad` | 3.80 | 66 | 4.13 | 15 |
| `oafull` | 3.93 | 44 | 4.47 | 6 |
| `uniform` | 5.50 | 8 | 5.28 | 11 |

- Question 1. `gpfull` meets the criterion in both dimensions: significantly
  better than both random masters on 8 and 10 functions, worse on none. `rbfopt`
  does not: better than both on 8 and 7 functions, but worse than `randomtr` on
  2 (Styblinski-Tang and Michalewicz). `nomad` (2 and 0; worse than `randomtr`
  on 4 and 7) and `oafull` (0 and 0; worse on 4 and 8) do not.
- Question 2, functions significantly better/worse: `gpfull` against `rbfopt`
  3/0 in 10 variables and 4/1 in 20 (worse on `ackley_shifted`); `gpfull`
  against `nomad` 9/0 and 11/0; `rbfopt` against `nomad` 7/0 and 9/0.
- Tuning. Nine of the 12 functions served to tune the surrogate master, with
  other seeds. On the other three (`ackley`, `griewank`, `rastrigin`, whose
  optimum is at the centre of the domain), optima of `gpfull` and `rbfopt`: 60
  and 51 of 60 in 10 variables, 56 and 43 in 20. On the two shifted functions:
  35 and 40 of 40, 22 and 22.

## Trial of SMT, written before its runs

Purpose: compare the surrogate master with the Gaussian processes of mixed
variables of Saves et al., as released in SMT 2.15.1. Same trial as above: 10
variables, the four functions, seeds 10001 to 10005, the same boxes and budget,
so that the 240 runs above serve for the comparison. No statistical claim: 20
runs per solver.

- Three models, with the default settings of SMT and trained again after every
  box: `smtint` (Kriging, ordered integers), `smtgower` (unordered intervals,
  Gower distance), `smtehh` (unordered intervals, exponential homoscedastic
  hypersphere kernel reduced by partial least squares, 2 components, the
  smallest number allowed).
- Two searches of the box of largest expected improvement. SMT rounds the
  variables, so the improvement is a step function, on which its own search
  (SLSQP, finite differences) does not move from its 20 random points:
  `smtint0`, `smtgower0`, `smtehh0`. The solvers without the final 0 use the
  same models with a local search over the unsolved boxes (200 random boxes and
  the neighbours of the three best, then improvement by single changes from the
  three best candidates).
- 120 runs. Test seed of the code: 10099.
- Questions: whether the order of the intervals helps (`smtint` against
  `smtgower` and `smtehh`), and whether one variant comes close enough to
  `gpfull` and `rbfopt` to enter the full comparison.

## Outcome of the trial of SMT (`trial-smt-report.txt`, written by `report_trial.py`)

120 runs, none failed. Mean rank among the 18 solvers and runs reaching the
optimum, of 20: `rbfopt` 4.83, 13; `gpfull` 5.10, 13; `smtehh` 7.03, 6; `smtint`
8.00, 10; `smtgower` 8.03, 8; `randomtr` 11.25, 1; `smtint0` 13.95, 1;
`smtgower0` 14.12, 0; `smtehh0` 14.35, 2; `uniform` 15.57, 0.

- Order of the intervals: no visible effect. Runs better/worse of `smtint`: 6/7
  against `smtgower`, 8/7 against `smtehh`. The orderings differ by function:
  more optima for the ordered integers on `ackley_shifted` (3, 1 and 0 of 5), a
  lower median gap for the unordered hypersphere kernel on `griewank_shifted`.
- Search of the next box: the same models are better with the local search over
  the boxes than with the search of SMT in 16/3, 18/2 and 18/2 runs.
- Against `gpfull`, runs better/worse: `smtint` 1/9, `smtgower` 2/10, `smtehh`
  3/10; against `rbfopt`: 2/10, 3/10, 3/10; against `randomtr`: 12/6, 13/5,
  15/4.
- The surrogate master was tuned on these four functions with other seeds, and
  SMT has its default settings (squared exponential kernel, no noise). No
  statistical claim.

## Full comparison with SMT, written before its runs

- `smtint` and `smtehh`, unchanged since the trial: the default settings of SMT,
  trained after every box, and the local search over the boxes for the expected
  improvement. Chosen after the trial: the most optima, and the best mean rank,
  of its three models.
- Same 12 functions, 10 and 20 variables, seeds 11001 to 11020, boxes and budget
  as the full comparison above, whose 2880 runs serve again. 960 runs. Test
  seed: 10099.
- Same tests: two-sided Wilcoxon signed rank per function, Holm correction over
  the 12 functions of a dimension and a pair of masters, differences below 1e-6
  being ties.
- Questions: whether each does better than random boxes (criterion of question 1
  above); functions significantly better and worse, runs reaching the optimum
  and mean ranks against `gpfull` and `rbfopt`; `smtint` against `smtehh` for
  the order of the intervals. If no function separates two masters, they are
  reported as equivalent.
- The surrogate master was tuned on nine of these functions with other seeds,
  SMT was not: the counts are also given on the three others. Reported whatever
  the outcome.

## Outcome

960 runs, none failed (`smt-full-report.txt`). Mean rank among the eight masters
and runs reaching the optimum, of 240; in brackets, of 60 on the functions not
used for tuning:

| master | 10 variables | 20 variables |
|---|---|---|
| `gpfull` | 2.54, 189 (60) | 2.24, 152 (56) |
| `rbfopt` | 3.33, 150 (51) | 2.88, 107 (43) |
| `smtint` | 3.36, 146 (40) | 3.44, 104 (23) |
| `smtehh` | 3.94, 110 (20) | 3.59, 53 (0) |
| `randomtr` | 4.85, 60 (3) | 4.73, 19 (0) |

- Better than random boxes: neither model meets the criterion (at least seven
  functions, worse on none). `smtint`: better on 6 and 6, worse than `randomtr`
  on 1 and 2. `smtehh`: better on 2 and 7, worse on 0 and 1 (Griewank, against
  `uniform`).
- Functions significantly better / worse, 10 then 20 variables: `smtint` against
  `gpfull` 0/3, 0/4, against `rbfopt` 1/2, 1/4; `smtehh` against `gpfull` 0/5,
  0/7, against `rbfopt` 3/5, 3/7.
- Order of the intervals: `smtint` against `smtehh` 2/1 and 3/2, so that neither
  dominates, although `smtint` reaches the optimum more often. The two models
  also differ by their number of hyperparameters, so that this does not isolate
  the order.
- Limits: SMT with default settings and our local search over the boxes, not its
  own; nine of the functions were used to tune `gpfull`; median time per run 261
  and 142 s in 10 variables, 772 and 394 s in 20, against 33 and 30 s for
  `gpfull`, on shared machines.

## Bayesian optimization with local search (BOwLS), written before its runs

Purpose: whether the boxes bring something over the closest method of the
literature, Gao, Yu and Li (2020), which learns the value of a local search as a
function of its starting point, without boxes. Script: `benchmarks/bowls.py`,
written from the article, which gives neither code, nor kernel, nor acquisition
function.

- Trial: 10 variables, the four functions and seeds 10001 to 10005 of the trial
  above, so that its runs serve again. Three models (`iso`, `ard`, `own`) by
  four searches (`5`, `10`, `conv`, `slsqp`), 240 runs. Same budget of 2500
  equivalent evaluations, same final local optimization; first starts at the
  centres of the 20 covering boxes.
- Selection: the variant of best mean rank among the twelve, and, if it is not
  one of them, the best variant with the search of the article, to convergence.
  No other setting is changed after the trial.
- Full comparison: the selected variants, 12 functions, 10 and 20 variables,
  seeds 11001 to 11020, against the recorded runs. Same tests and criteria as
  above.
- Question 1: the criterion against random boxes, as for the masters.
- Question 2: `gpfull` against each variant, functions significantly better and
  worse, runs reaching the optimum, mean ranks. The boxes are said to bring
  something in a dimension if `gpfull` is significantly better on at least 7
  functions of 12 and worse on none; to be equivalent if no function separates
  the two; otherwise the counts are given.
- `bowls-own` has the covariance and the acquisition function of `gpfull`:
  against it, the difference is that of the boxes (discrete choice and bounded
  search). If it is not selected, its best variant is added for this reason.
- `gpfull` was tuned on nine of the functions with other seeds, BOwLS only
  through this trial: the counts are also given on the three others. Reported
  whatever the outcome.

## Outcome of the trial of BOwLS (`trial-bowls-report.txt`), and the variants kept

240 runs, none failed. Mean rank among the twelve and optima of 20: `own-conv`
4.65, 5; `iso-conv` 4.67, 6; `own-10` 5.00, 6; `iso-10` 5.33, 7; `ard-10` 5.55,
7; `own-5` 5.75, 7; the others 6.30 and above. `bowls-own-conv` is selected by
the rule. `bowls-iso-conv` is added, before the runs of the full comparison: its
rank is the same, and it is the plainest reading of the article (usual kernel,
expected improvement, one start at a time).

## Outcome of the comparison with BOwLS (`report_full.py bowls`)

960 runs, none missing, against the 2880 recorded runs. Mean rank among the
eight methods and optima of 240, in 10 then 20 variables: `gpfull` 2.23, 189 and
2.11, 152; `bowls-own-conv` 4.44, 77 and 3.95, 57; `bowls-iso-conv` 4.82, 65 and
4.43, 40.

- Question 1. BOwLS does not meet the criterion: better than both random masters
  on 2 to 4 functions, worse than `randomtr` on 4 to 6. It is better than
  `uniform` on 12 and 11 functions, worse on none.
- Question 2, functions significantly better/worse of `gpfull`: 8/0 and 8/0 in
  10 variables, where the criterion is met against both variants; 7/1 and 9/1 in
  20, where it is not, because of `styblinski_tang_rotated`.
- On the three functions not used for tuning: better on `ackley` and
  `rastrigin`, no difference on `griewank`, in both dimensions and against both
  variants. Optima of 60: 60 and 56 for `gpfull`, 19 to 21 for BOwLS.
- `rbfopt`, on the same boxes and with its default settings, against BOwLS: 7/3
  and 8/3 in 10 variables, 8/3 and 8/3 in 20. The three are `griewank` and both
  Styblinski-Tang.
- Limits. BOwLS is our implementation. The variant `own` also differs from
  `gpfull` by its local search, so the comparison is not a pure ablation of the
  boxes. On `rastrigin` (minima near the integers, domain [-4.1, 5.9]), ten
  intervals have a width of exactly 1, the spacing of the minima: every box
  holds one minimum. `rastrigin_shifted` has the same width. This may favour the
  boxes; other numbers of intervals were not run.

## Other numbers of intervals, written before its runs

Purpose: ten intervals have the width of the spacing of the minima on
`rastrigin` and `rastrigin_shifted`. Whether the conclusions hold with 7 and 13
intervals per variable, whose widths are not multiples of this spacing.

- Masters: `gpfull`, `rbfopt`, `randomtr`, `oafull`, unchanged: no setting is
  adapted to the number of intervals. 12 functions, 10 and 20 variables, seeds
  11001 to 11020, same budget and final local optimization: 3840 runs. The first
  boxes remain two covers, so 14 and 26 boxes; RBFOpt receives the next ones up
  to 21 in 20 variables with 7 intervals.
- `uniform` is not run again: it was the weakest. BOwLS has no intervals (only
  its first starts are the centres of the covering boxes): its recorded runs
  serve.
- Tests as above, per number of intervals and dimension.
- Question 1, the boxes against BOwLS: the conclusion is said to hold for a
  number of intervals if, in both dimensions and against both variants, `gpfull`
  is significantly better on at least 7 functions of 12 and worse on at most 1,
  which is the outcome with 10 intervals. Otherwise the paper must state on
  which numbers it holds.
- Question 2, the masters: `gpfull` against `randomtr`, at least 7 better and
  none worse; `gpfull` against `rbfopt`, counts; `oafull` against `randomtr`:
  the outer approximation is said to do better than random boxes of the trust
  region if it is better on at least 7 functions and worse on none.
- Question 3, the sensitivity: each master with 7 and 13 intervals against
  itself with 10, functions significantly better and worse, and the values on
  `rastrigin`, `rastrigin_shifted` and `lunacek` given apart.
- Reported whatever the outcome. No number of intervals is selected afterwards
  per function.

Check before the runs: with 10 intervals, the driver returns the recorded values
of `gpfull` and `rbfopt` (`rastrigin`, 10 variables, seed 11001). Test seed:
10099.

## Computing time in 100 variables, written before its runs

`benchmarks/time_masters.py`. One run of `gpfull` and one of `oafull`, same
settings as above (ten intervals), on `rastrigin` and `ackley`, 100 variables,
seed 101, 50000 equivalent evaluations, the budget of the paper in this
dimension, one core each, stopped after 3 hours. Every call to the master is
recorded. Reported for both masters: time, share of the master and of the fit,
boxes solved, when 2500, 10000 and 50000 evaluations are reached. A budget is
said to be affordable if it is reached within the 3 hours. One run each: the
values of the objective are given, without any claim on the quality.

## Slopes corrected along the differences, written before its runs

`oafull` corrects the cuts by the Hamming term, which lowers a cut by the same
amount for every variable changed, whatever the interval. Until 17 December the
correction was a combination of the differences between the boxes solved, which
bears on each interval. It was never compared with random boxes with ten
intervals in 10 or 20 variables.

- `oalsqfull`: the least squares of the master, unchanged. `oaselfull`: the same
  where it satisfies every inequality, otherwise the equalities on a selection
  of the boxes (`adaptive_correction = "selection"`). Everything else is that of
  `oafull`.
- 12 functions, 10 variables, ten intervals, seeds 11001 to 11010: 240 runs,
  against the recorded runs of `oafull`, `randomtr`, `gpfull` on the same seeds.
  Same tests.
- A version is confirmed with the 20 seeds and in 20 variables if it is at least
  level with `randomtr`: a mean rank, among the five masters, not above that of
  `randomtr`, or at least as many functions significantly better than worse.
  Otherwise the conclusion on the outer approximation holds for the three
  corrections.
- Runs ending before 2300 evaluations are counted: a master without a new box to
  propose stops, whatever the tolerances.
- Test seed, before this text: 10099, `rastrigin`, 0.995 for `oalsqfull` (ended
  at 1701 evaluations) and 2.985 for `oaselfull`. `oafull` returns its recorded
  value (seed 11001).

## Outcome with 7 and 13 intervals (`intervals-report.txt`, `report_intervals.py`)

3840 runs, none failed or missing. Optima of 240 with 7, 10 and 13 intervals:

| Method | 10 variables | 20 variables |
|---|---|---|
| `gpfull` | 152, 189, 126 | 110, 152, 75 |
| `rbfopt` | 140, 150, 77 | 78, 107, 20 |
| `randomtr` | 97, 60, 46 | 34, 19, 27 |
| `oafull` | 83, 44, 33 | 27, 6, 17 |
| BOwLS, best variant | 77 | 57 |

- Question 1, `gpfull` against the two variants of BOwLS, functions
  better/worse. 7 intervals: 6/1, 6/1 in 10 variables, 6/2, 8/2 in 20. 13
  intervals: 7/1, 8/1 and 8/2, 9/2. The conclusion holds as defined with 10
  intervals only: too few functions with 7, one function too many worse in 20
  variables with 13. The functions worse are `griewank` and, in 20 variables,
  `styblinski_tang_rotated`. `gpfull` has the best mean rank of the six methods
  in the six cases.
- Question 2. `gpfull` against `randomtr`: 5/0 and 9/0 with 7 intervals, 10/0
  and 9/0 with 13: met but in 10 variables with 7. Against `rbfopt`: 2/0, 3/1
  with 7; 3/0, 4/0 with 13. `oafull` against `randomtr`: better on no function
  in any of the six cases, worse on 1 and 6 with 7 intervals, 4 and 8 with 10, 1
  and 9 with 13.
- Question 3. Ten intervals were favourable: `gpfull` with 7 is significantly
  worse on 3 and 3 functions, better on 0 and 1; with 13, worse on 2 and 4,
  better on none. On `rastrigin`, 0 optimum of 20 with 7 intervals in both
  dimensions, against 20 with 10. The effect is not general: `ackley_shifted` in
  20 variables goes from 2 to 20 with 7.

## Outcome in 10 variables, 10 seeds (`report_corrections.py`)

240 runs, none failed. Mean rank among the five masters, optima of 120, runs
ending before 2300 evaluations: `oalsqfull` 3.08, 29, 65; `oaselfull` 3.26, 34,
4; `oafull` 3.64, 23, 3; `randomtr` 3.26, 28, 8; `gpfull` 1.77, 94, 0. Functions
better/worse against `randomtr`: `oalsqfull` 0/0, `oaselfull` 1/1, `oafull` 0/3;
against `oafull`: 3/0 and 1/0; against `gpfull`: 0/6 and 0/3. Both versions are
level with `randomtr`: by the rule above, both are run on seeds 11011 to 11020
in 10 variables and on the 20 seeds in 20 variables (720 runs). Criterion, on
the 20 seeds: a version does better than random boxes if it is better than
`randomtr` on at least 7 functions and worse on none; the Hamming correction is
said to have degraded the selection of the boxes if a version is better than
`oafull` on more functions than worse in both dimensions.

## Outcome of the timing in 100 variables (`timing/`)

One run per case, one core, stopped after 3 h. Minutes to reach 2500, 5000,
10000 evaluations: `gpfull` on `rastrigin` 5.5, 17.8, 87.7; on `ackley` 6.3,
18.1, 73.6; `oafull` 11.0, 37.1, 176.6 and 11.3, 38.6, 167.6. No run reached
50000: the surrogate stopped at 13366 and 14394, the outer approximation at
10104 and 10298. By the rule of 3 h, 10000 evaluations are affordable and 50000
are not. More than 98 % of the time is in the master; the fit of the Gaussian
process is 13 to 15 % of the total at 2500 evaluations and 43 to 46 % at 10000.
Gaps reached: `gpfull` 0 on `rastrigin` (before 5000 evaluations) and 7.7 on
`ackley` (no progress after 7500); `oafull` 270 and 19.7. One seed each: these
gaps illustrate, they do not compare.

## Outcome of the confirmation (`corrections-report.txt`)

960 runs in all, 20 seeds, 10 and 20 variables, none failed. Mean rank among the
five masters, optima of 240, runs ending before 2300 evaluations:

| Master | 10 variables | 20 variables |
|---|---|---|
| `gpfull` | 1.70, 189, 0 | 1.36, 152, 0 |
| `oalsqfull` | 3.12, 60, 123 | 3.02, 21, 5 |
| `randomtr` | 3.15, 60, 16 | 2.66, 19, 4 |
| `oaselfull` | 3.28, 65, 8 | 3.82, 12, 2 |
| `oafull` | 3.75, 44, 5 | 4.13, 6, 0 |

- Functions better/worse in 10 then 20 variables. Against `randomtr`:
  `oalsqfull` 0/0, 0/3; `oaselfull` 0/1, 0/8; `oafull` 0/4, 0/8. No version
  meets the criterion, and none is better than random boxes of the trust region
  on any function.
- Against `oafull`: `oalsqfull` 5/0, 6/0; `oaselfull` 2/0, 2/0. By the
  criterion, the Hamming correction degraded the selection of the boxes.
- Against `gpfull`: `oalsqfull` 0/9, 0/10; `oaselfull` 0/8, 0/11.
- Limits: ten intervals only; the slopes of the package, 10 iterations per box.
