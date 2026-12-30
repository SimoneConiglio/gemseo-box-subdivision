<!--
 Copyright 2026 Simone Coniglio

 This work is licensed under the Creative Commons Attribution-ShareAlike 4.0
 International License. To view a copy of this license, visit
 http://creativecommons.org/licenses/by-sa/4.0/ or send a letter to Creative
 Commons, PO Box 1866, Mountain View, CA 94042, USA.
-->

# Release of the bounds: confirmation

Written before the runs of the confirmation.

## Development

Sixteen variants were compared on the seeds 7001 to 7006, on 12 analytic functions in 10
and 20 variables and the 8 beams of `benchmarks/structure` (`development.jsonl`). The
frozen algorithm, `gp,share=.5,dist=.25,ad=1`, was chosen among them because it is good on
both families. It is not the best on each: `dist=.25` without `ad` reaches 74 optima
of 144 against 69, `share=.7` 22 beams of 48 against 19. The choice of the boxes by outer approximation
(`oa`) reaches 23 optima. The number of intervals still counts: 45, 60, 69
and 37 optima with 5, 7, 10 and 15 intervals. The ten intervals of the paper are kept.

## Confirmation

- Seeds 9001 to 9020, never used; the 32 problems above; 2500 equivalent evaluations.
- Frozen algorithm against: `old` (surrogate master of the paper with its final
  optimization), `tr` (the frozen algorithm with random boxes within two changes of the best
  box), `multistart`, `dirmin_paired`, `cmaes`.
- Exact or asymptotic two-sided Wilcoxon signed-rank test paired by seed for each problem;
  differences below 1e-6 are ties; Holm correction over the problems of a family (24
  analytic, 8 beams) for each method; level 5 %.
- The algorithm is as good everywhere if, against each of the other methods and in each
  family, it is significantly better on at least as many problems as it is worse.
- It improves the method of the paper if it is better than `old` on at least 4 beams
  and worse on none, and not worse than `old` on more analytic problems than better.
- Secondary: 5 and 7 intervals, and the number of runs reaching the optimum (1e-4), or
  1 % of the best amplitude known on the beams.

Every outcome is reported. The algorithm and the seeds are not changed afterwards.

## Outcome of the first confirmation

5120 runs, none failed (`confirmation.jsonl`, `confirmation-report.txt`). Problems on which
the frozen algorithm is significantly better / worse:

| Against | Analytic (24) | Beams (8) |
| --- | --- | --- |
| `old` | 1 / 7 | 8 / 0 |
| `tr` | 18 / 0 | 0 / 0 |
| `multistart` | 18 / 1 | 0 / 0 |
| `dirmin_paired` | 10 / 3 | 3 / 1 |
| `cmaes` | 14 / 4 | 8 / 0 |

**Both criteria fail**, because of the analytic functions against `old`: 221 optima of 480
against 336.

The loss is not due to the release, which hardly takes place on the functions lost. It is
an error of the new script. Ten iterations per box are ten points evaluated in the package,
but ten iterations of SLSQP in the script, with the points of their line searches. The script
solves about 50 boxes with the budget, `old` about 135. `pts=10` corrects
it, and `loc=1` solves the boxes in their own units, as the package does.
The development and the confirmation above, the number of intervals and the choice by
outer approximation included, were made with the error.

## Second development

Seeds 7001 to 7006 again, `development2.jsonl`. The confirmation that follows will use
seeds never used, and rules written before.

192 runs per variant; optima of 144 and beams of 48 reached:

| Boxes chosen by | Analytic | Beams |
| --- | --- | --- |
| surrogate, `loc=1`, last 10 n evaluations for a final optimization | 95 | 16 |
| surrogate, `loc=2` (also for the releases) | 98 | 13 |
| surrogate, `loc=1`, last 5 n evaluations | 93 | 16 |
| random, `loc=1`, 10 n | 28 | 17 |
| outer approximation, `loc=1`, 10 n | 28 | 15 |

The poor result of the outer approximation is therefore not due to the error. `multistart`
and `dirmin_paired` reach 29 and 42 optima, 18 and 14 beams, on the same seeds.

## Second confirmation

Written before its runs. Frozen algorithm:
`gp,share=.5,dist=.25,ad=1,pts=10,reserve=10,loc=1`, the best compromise above. Seeds 9101
to 9120, never used, `confirmation2.jsonl`. Same problems, budget, tests, corrections and
criteria as the first confirmation, against `old`, `tr` (same settings), `multistart`,
`dirmin_paired` and `cmaes`. A difference that is not significant does not show that two
methods are equal; the medians and the hits are reported with the tests.

## Outcome of the second confirmation

3840 runs, none missing (`confirmation2.jsonl`, `confirmation2-report.txt`). Problems on which
the frozen algorithm is significantly better / worse:

| Against | Analytic (24) | Beams (8) |
| --- | --- | --- |
| `old` | 1 / 1 | 8 / 0 |
| `tr` | 16 / 0 | 0 / 0 |
| `multistart` | 18 / 0 | 0 / 0 |
| `dirmin_paired` | 13 / 0 | 3 / 0 |
| `cmaes` | 15 / 3 | 8 / 0 |

**Both criteria are met.** Optima reached, of 480 analytic runs: 317, against 336 for `old`,
142 `dirmin_paired`, 108 `cmaes`, 104 `tr` and 98 `multistart`. Beams within 1 % of the best
amplitude known, of 160: 53, against 61 for `multistart`, 49 `tr`, 41 `dirmin_paired`,
8 `old` and 2 `cmaes`.

Limits. This is the second confirmation: the first one, made with the error above, failed.
On the beams, no difference is shown with `multistart` nor with random boxes: the gain comes
from the release, not from the surrogate. The algorithm loses to `old` on Ackley in 10
variables (9 optima of 20 against 20), and reaches fewer optima on Schwefel in 20 variables
(5 against 12, not significant). No method reaches the optimum of the Michalewicz functions, and the rotated Rastrigin
function is solved once in 40 runs.

## Short cantilever

Written before its runs, after one trial (seed 301, 16 000 designs, `cantilever_trial.json`)
that served to check the script. No setting was changed after the trial.

- `benchmarks/cantilever/release_study.py`: the algorithm of the second confirmation, with MMA
  and the volume constraint. 54 variables in ten intervals, 450 iterations of MMA per box,
  1800 per release, 1080 designs for the final MMA, 56 000 distinct designs: the values of
  the runs of `benchmarks/structure/cantilever`.
- Seeds 201 to 208, the initial designs of the 24 runs already made. The outcome of these runs was
  known; none of the settings was chosen from them.
- `gp` (surrogate) is the algorithm; `tr` (random boxes) tells what the surrogate brings.
- `gp` against the surrogate without release, random boxes without release, and
  `multistart`: exact two-sided Wilcoxon test over the 8 pairs, Holm correction over the 3
  comparisons, level 5 %. Secondary: `gp` against `tr`, medians and best runs.
- Every outcome is reported.

## Outcome on the short cantilever

16 runs (`cantilever/`, `cantilever-report.txt`), seeds 201 to 208.

| Method | Median | Best | Worst | `gp` better / worse | p after Holm |
| --- | --- | --- | --- | --- | --- |
| `gp`, released bounds | 82.41 | 81.48 | 83.32 | | |
| `tr`, random boxes, released bounds | 82.36 | 81.61 | 83.32 | 5 / 2, one tie | 0.81 (secondary, not corrected) |
| surrogate, no release | 82.36 | 80.63 | 84.51 | 4 / 4 | 1.00 |
| random boxes, no release | 82.88 | 82.41 | 83.97 | 6 / 2 | 0.23 |
| `multistart` | 82.52 | 81.91 | 82.90 | 4 / 4 | 1.00 |

**No difference is significant**: neither the release nor the surrogate is shown to help on this
problem, whose medians lie within 0.6 %. Eight pairs show only large and regular
differences.

## Exploratory: shorter boxes on the short cantilever

Made while the runs above were in progress, without effect on them (`screening/`).
394 recorded boxes of 450 iterations: the rank correlation between the best value after k
iterations and the final one is 0.2 to 0.6 up to 100 iterations, 0.80 to 0.93 at 150.
From 40 of these boxes (the covering designs of two runs), MMA over the whole design space from the center of the box
and from its best design after 150 iterations: the second is better 14 times and worse 26
(Wilcoxon p = 0.26), so the box does not improve the descent that follows. Its value at 150 iterations
does predict the value of that descent (rank correlation 0.63; 0.14 with the descent
from the center). The gain of this selection about pays for the boxes: with 56 000
designs, multistart and the release of the best quarter of the boxes are expected to give
as many designs below 4.44 (7.7 and 7.6), an estimate from few descents.

## Domes

Written before the runs which count. The problems are the four domes of
`benchmarks/structure` selected with random starts only: 16, 28, 45 and 91 variables.

- `benchmarks/release/dome.py`. All the methods minimize the same exact penalty, the mass
  plus 1000 kg times the largest relative violation of the frequency limits, and share the
  same local solver, SLSQP with the violation as a variable. An analysis gives the mass,
  the frequencies and the gradients, and is the unit of the budget: 5000, 7500, 18 000 and
  31 000 analyses, about 30 descents.
- The algorithm is that of the second confirmation (ten intervals, two covers, distance
  0.25, last 10 n analyses for a final descent) but for the size of a box: ten points per
  box would give thousands of boxes. A box gets at most the budget over 125. This is the
  only setting chosen, on the seeds 7001 to 7004 (`dome-development.jsonl`), among 125,
  250 and 500. Medians of these four runs, in kg:

| Case | `gp`, 125 | `gp`, 250 | `gp`, 500 | `tr`, 250 | `multistart` |
| --- | --- | --- | --- | --- | --- |
| `dome_4` | 161.30 | 161.30 | 161.30 | 161.30 | 167.17 |
| `dome_2m` | 160.25 | 159.91 | 159.91 | 159.91 | 159.91 |
| `dome_2` | 158.21 | 163.20 | 160.63 | 160.67 | 158.93 |
| `dome_1` | 156.45 | 156.45 | 156.45 | 156.64 | 154.69 |

- Frozen: `gp,frac=125`, against `gp,frac=125,share=0` (no release, final descent only: the
  algorithm of the paper), `tr,frac=125` (random boxes), `multistart`, `dirmin_paired`
  and `ipop_cmaes` (restarts until the budget is spent).
- Seeds 9201 to 9220, never used. Two-sided Wilcoxon signed-rank test paired by seed,
  ties below 0.001 kg, Holm over the 4 domes for each method, level 5 %.
- The algorithm is as good as the others if, against each of them, it is significantly
  better on at least as many domes as it is worse. It beats `multistart` if it is better
  on at least two domes and worse on none.
- Secondary: the medians, and the runs within 0.1 % of the lightest design known.
- Every outcome is reported.

### Outcome

480 runs, `dome-confirmation.jsonl`, `dome-report.txt`. **Both criteria fail.**
Domes on which `gp,frac=125` is significantly better/worse:

| Against | Better | Worse | Median difference |
| --- | --- | --- | --- |
| `multistart` | 0 | 0 | none to +0.7 kg |
| `dirmin_paired` | 0 | 2 (`dome_2m`, `dome_1`) | none to +3.1 kg |
| `tr,frac=125` | 1 (`dome_2`) | 0 | -0.8 to 0 kg |
| `ipop_cmaes` | 4 | 0 | -12 to -29 kg |
| `gp,frac=125,share=0` | 4 | 0 | -9 to -42 kg |

- `dirmin_paired` gives one design per dome whatever the seed: its best descent starts from
  a point of its fixed partition. Its 20 seeds are one run, so its p-values say that the
  algorithm rarely does better than this design, not how it would do on other problems.
- Some runs end slightly infeasible, most by less than 0.1 %, at most 0.5 % for the
  gradient methods in the runs inspected: their local search stops early. They were
  scored by the penalized value, as written. `dirmin_paired` is so on all the seeds of
  `dome_2m` (0.05 %). Not planned: with such runs counted as failures
  (`dome_sensitivity.py`), there is still no significant difference with `multistart`; the
  difference with `tr` on `dome_2` disappears and that with `dirmin_paired` on `dome_2m`
  is reversed.
- The lightest feasible design known of `dome_2`, 159.08 kg, is not a good reference:
  runs reach 155.24 kg with a violation of 1e-5. The counts within 0.1 % are generous there.
- The algorithm makes about 20 unrestricted descents, `multistart` about 30: the boxes
  take about 30 % of the budget and do not select starts good enough to make up for it.

### Outer approximation, added after the outcome above and before its runs

At the request of the user. Only the seed 7001 was run, to check the script; no setting was
chosen.

- `oa,frac=125`: the frozen algorithm with the boxes chosen by the outer approximation, as in
  the developments above: cuts with the post-optimal sensitivities of the boxes, Hamming
  correction, master solved exactly within two changes of the best box. The sensitivities
  are those of the Lagrangian, multipliers of the frequency constraints included; they agree
  with finite differences to 1e-4 and the choices are those of `algorithm.py`.
- `oa,frac=125,share=0`: the same without release.
- Same domes, seeds 9201 to 9220, budget, tests and Holm correction. `oa,frac=125` is
  compared with `gp,frac=125`, `tr,frac=125`, `multistart` and `dirmin_paired`; the outer
  approximation is useful if it is better than `tr` on at least two domes and worse on
  none. It beats `multistart` under the same condition. `share=0` is compared with
  `gp,frac=125,share=0`.

### Outcome of the outer approximation

160 runs, none failed (`dome-report-oa.txt`). **Neither criterion is met.**

- `oa,frac=125` against `tr`: better on 0 domes, worse on 0. Against `multistart`: better on
  0, worse on 1 (`dome_1`, medians 157.51 and 156.45 kg). Against `gp`: no difference.
  Against `dirmin_paired`: better on 0, worse on 2.
- Without release: medians 188.6, 199.7, 171.6 and 162.9 kg, no significant difference with
  the surrogate without release, worse than `multistart` on the four domes.

**These runs do not compare the masters.** `oa` and `tr` give the same result on the 20 seeds
of `dome_2m` and `dome_1`. Traced afterwards on 15 runs of `dome_4` and `dome_2m`
(`dome_trace.py`): the 20 initial boxes, the same for all the masters, start most
of the descents: 0 to 3 descents of a run start from a box chosen by `oa` or `tr`, 3 to 5 from one
chosen by `gp`. No box chosen by a master was better than the best design at that time.
Two rules explain it: the
bounds are released on the best boxes first, which leaves the budget to the initial boxes, and a
box near a better one is not released, which excludes most boxes within two changes of the best.
The result of `gp,frac=125` above is thus mostly that of descents from a Latin design of
boxes, not that of the surrogate.
