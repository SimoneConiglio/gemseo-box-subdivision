<!--
 Copyright 2026 Simone Coniglio

 This work is licensed under the Creative Commons Attribution-ShareAlike 4.0
 International License. To view a copy of this license, visit
 http://creativecommons.org/licenses/by-sa/4.0/ or send a letter to Creative
 Commons, PO Box 1866, Mountain View, CA 94042, USA.
-->

# Search for a structural problem with poor local optima

On the short cantilever, the methods differ by about 1 %, hardly more than the
variability of a method. A structural problem is sought in which a gradient-based
solver is trapped in poor local optima.

Rule, written before the screening:

- The candidates are screened by local optimizations from uniformly random
  starting points only. No master solver and no global method is run on them before
  the choice, so that a problem is not chosen because a method performs well on it.
- Criterion: over at least 50 starts (16 for the GGP problems, more expensive), the
  median final objective is at least 5 % above the best one, and at most 10 % of
  the starts end within 0.1 % of the best one.
- Among the candidates which meet it, the one with 10 to 20 variables and the
  cheapest analysis is preferred, so that repetitions are affordable.
- All the candidates screened are reported, retained or not.

Candidates: the short cantilever, the MBB beam and the L-shaped bracket of GGP
with 18 bars, poses drawn at random; the fibre angles of a composite plate in
plane stress, one angle per patch, minimum compliance, 10 and 20 patches, for a
cantilever plate with one tip load, an MBB beam and a cantilever plate with two
load cases.

Added after a first trial of the plate with 10 starts, before the other
candidates:

- The local optima must not come from the bounds of the variables. With angles
  bounded by -90 and 90 degrees, the solver stops at a bound although the angle is
  periodic; without bounds, the problems with 10 patches have one optimum. The
  criterion is therefore applied to the plate without bounds.
- New candidates: a clamped-free and a simply supported beam under a harmonic
  force, 10 and 20 segments whose heights are the variables, total mass fixed,
  minimum dynamic compliance at an excitation frequency of 1.5, 3 and 6 times the
  first natural frequency of the uniform beam. The solver may be trapped on the
  wrong side of a resonance.

Correction: the screening of the L-shaped bracket launched first ignored the void of
the bracket, so that a full square was optimized. Its values are discarded.

Topology optimization with a stress constraint, written before the runs, after one
start of 80 iterations to check the script:

- Question: does a constraint on the von Mises stress make the L-shaped bracket
  more multimodal? The same 16 random poses of the 18 bars are used without the
  constraint, with a limit of 2.5 (the preset of GGP) and with a limit of 1.5.
- Compliance is minimized with a volume fraction of 0.4 and the complete pipeline
  of GGP, 400 iterations of MMA with the settings of the preset. The allowable of
  the aggregated stress is fixed: the adaptive one depends on the history, so that
  the constraint would not be a function of the design.
- Measures: the share of the starts ending feasible, the gaps of the feasible ones
  to the best (median, 90 %), the share within 0.1 %, and the relative change
  over the last half of the iterations, to separate a local optimum from an
  unfinished optimization.
- Answer: more multimodal if the median gap is at least doubled or if at least a
  quarter of the starts end infeasible while all are feasible without the
  constraint. The criterion of the problem search is unchanged.

Amendment, written after the first starts and before the runs which count:

- The limits of 2.5 and 1.5 are inactive: the largest stress of the designs optimized
  without the constraint is between 0.74 and 0.92, and the aggregate underestimates it
  by about a half. These runs are stopped and give no answer.
- The gradient of the stress constraint in GGP is wrong for a domain with a void: the
  implicit term is not cancelled in the void. It is corrected in
  `screen_stress.py`; the corrected gradient agrees with finite differences. The
  gradient of the compliance is correct.
- From random poses, whose structure is not connected to the load, MMA with an active
  limit stays at a disconnected design. The constraint is therefore introduced from
  the designs optimized without it, with the step halved, as in the script of GGP.
- Runs: the 16 random starts, 400 iterations without the constraint; then, from
  each design, 300 iterations without the constraint (control), with an allowable of
  the aggregate of 0.35 and with 0.25. Four trials have been seen: allowable 0.35 for
  the starts 0, 1 and 3, and 0.4 for the start 0.
- The measures and the rule for the answer are unchanged, the control being the
  reference.

Outcome (`screening/`), 16 random starts:

| Problem | Feasible | Best C | Median gap | 90 % | Within 0.1 % |
|---|---|---|---|---|---|
| Short cantilever | 16 | 83.03 | 11.6 % | 19.5 % | 1 |
| MBB beam | 16 | 88.59 | 1.7 % | 2.7 % | 1 |
| Bracket, control | 16 | 78.34 | 3.8 % | 9.0 % | 1 |
| Bracket, allowable 0.35 | 16 | 79.53 | 3.3 % | 8.5 % | 1 |
| Bracket, allowable 0.25 | 0 | - | - | - | - |

- With the allowable of 0.35, the bracket is not more multimodal.
- With 0.25, no start ends feasible, the smallest violation being 10 %. The rule is
  formally met, but no feasible design is known, so that this does not show more
  local optima.
- The constraint is introduced once the layout is formed: the median number of bars
  which move by more than 0.1 is zero. The test does not say what a constraint
  present from the start would give.
- Between two designs, 16 bars of 18 in median are placed elsewhere, for a few
  percent of compliance.
- The short cantilever from random poses and the harmonic beam meet the criterion.

## Comparison of the methods

Written before the runs which count. Only the scripts were checked before: on the
beam `simple`, frequency 3, with the seed 7001, and on the cantilever with 150 designs
and the start 1; these seeds are not used below.

### Harmonic beam

- Problems: every beam of the screening (60 starts) which meets the criterion, whatever
  the methods give on them. 10 segments: `clamped` 1.5 and 6, `simple` 3 and 6. 20
  segments: `clamped` 6, `simple` 1.5, 3 and 6.
- Budget of the analytic problems of the paper: 2500 equivalent evaluations, a
  gradient counting for one. Seeds 8001 to 8020, the same starting point for all the methods.
- Surrogate master: setting of the paper without tuning, ten intervals, four
  probes, two covers, ten iterations per box, 10 n final evaluations
  (`gp_cut_3_2_10_10`). Random boxes: the same first boxes and the same final
  optimization, boxes drawn within the trust region (`random_box_0_2_10_10`).
- Established methods, settings of the paper: `multistart`, `multistart_10`, `mlsl`,
  `dirmin_paired`, `tunneling`, `cmaes`, `ipop_cmaes`, `direct_global`. TuRBO and
  the Bayesian methods are not run. L-BFGS-B is the local solver of the boxes and the
  multistart; the others keep that of the paper.
- Main comparisons: surrogate against random boxes, and surrogate against
  `multistart`. Exact two-sided Wilcoxon signed-rank test paired by seed on the final
  value, differences below 1e-6 being ties, Holm correction over the 8 problems of
  a comparison, level 5 %. The surrogate is better if it is significantly better on
  at least 5 problems of 8 and significantly worse on none.
- Secondary: the other methods, same test; number of runs whose amplitude is within
  1 % of the best value known, i.e. the best of all the runs and of the screening.

### Short cantilever from random designs

- The poses of the 18 bars of the initial design are drawn at random, seeds 201 to 208,
  different from those of the screening. The lengths, thicknesses and densities
  are those of the preset. No method receives the design of the preset.
- Budget: 56000 distinct designs, as in the paper.
- Surrogate master: ten intervals, four probes, 450 iterations per box, 20 first
  boxes by the rule of the method from the box of the initial design, 1080 designs
  for the final MMA. Random boxes: the same with four probes, the first boxes and
  the final MMA being the same; the number of probes is thus the same this time.
- Multistart: MMA from the same initial design, then from other random poses, at most
  1800 iterations each, to the budget. Its first start gives MMA alone.
- Main comparisons: surrogate against random boxes and against multistart, exact
  two-sided Wilcoxon signed-rank test paired by seed, 8 pairs, Holm correction over the
  two, level 5 %. The smallest p-value is 0.0078.
- MMA alone is reported without a test. CMA-ES and the tunneling are not run, for
  the sake of the cost.

The outcomes are reported whatever they are, in the paper too. No seed is added after the
results are known.

### Outcome on the harmonic beam

All the 1600 runs are finished, without failure (`beam/`, `beam-report.txt`). The
criterion is not met.

- Surrogate against random boxes: no significant difference on any of the 8 problems.
- Surrogate against `multistart`: significantly worse on 7 problems, better on none.
- Runs within 1 % of the best value known, of 160: surrogate 7, random boxes 7,
  `multistart` 59, `multistart_10` 60, `dirmin_paired` 44, `tunneling` 35, `mlsl` 14,
  `cmaes` 1, `ipop_cmaes` 1, `direct_global` 0.
- The surrogate is significantly better than `cmaes` and `ipop_cmaes` on 4 problems
  and worse on none; better than `direct_global` on 6 and worse on one.

Measured afterwards, on boxes around local optima: ten iterations rank the boxes as
converged sub-problems do (rank correlation 0.97 to 1.00 on 6 of the beams). The
truncation of the sub-problems does not explain the outcome.

### Outer approximation, added after the outcome on the beam and before its runs

The outer approximation (OA) was not in the comparison. It is added at the request
of the user, on the same 8 beams, seeds and budget. Only the seed 7001 was run before,
to check the scripts.

- Under the conditions of the surrogate master (same 20 first boxes, four probes,
  ten iterations per box, 10 n final evaluations, no early stop): `oafull`, with the
  Hamming correction of the cuts, and `oalsqfull`, with the least-squares correction.
- As in the comparison with the established methods of the paper, without final
  optimization: `swept` (two intervals) and `density_10` (ten intervals).
- Same test as above: each OA against the surrogate, random boxes and `multistart`. An OA
  is better than another method if it is significantly better on at least 5 problems
  of 8 and significantly worse on none.
- Cantilever from random designs: one OA, seeds 201 to 208 and the conditions of the
  surrogate master there. Its correction is the one of `oafull` and `oalsqfull` with
  the lower mean rank between the two over the 160 runs on the beams.

#### Outcome of the outer approximation on the beam

All the 640 runs are finished, without failure. The job was stopped once by its time limit
and resumed.

- With ten intervals, under the conditions of the surrogate master, neither
  correction differs significantly from random boxes on any problem. Against
  `multistart`, `oafull` is worse on 8 problems and `oalsqfull` on 7.
  `oafull` is better than the surrogate on one problem and worse on none.
- With two intervals and no final optimization, `swept` is significantly better
  than random boxes with ten intervals on 4 problems and worse on none, and better
  than the surrogate on 3 and worse on none. It is worse than `multistart` on 4 and
  better on none. The criterion (5 of 8) is not met.
- Runs within 1 % of the best value known, of 160: `swept` 28, `oalsqfull` 14,
  `oafull` 13, `density_10` 1.
- Mean rank between the corrections: `oafull` 1.434, `oalsqfull` 1.566. By the rule
  above, the cantilever is to be run with the Hamming correction.

Measured after the first outcome, before that of `swept` in 20 variables: along a
variable, the beams have 2 basins (median; 4 at most), against 7 for the Schwefel
and 11 for the Rastrigin function. Ten intervals are thus more than the basins.

### Two intervals per variable, written before its runs

Correction: the local solver of the boxes and of the multistart is SLSQP, the default of the
package and of GEMSEO, as in the paper, and not L-BFGS-B as written above. The runs
are the same for all the methods and are not changed. The measurement of the ranks of the
boxes after ten iterations was made with L-BFGS-B; with SLSQP, it is 0.99 to 1.00 on
the 8 beams.

The beams have 2 basins along a variable (median). The number of intervals
is set to this median, two, by this count and not by the outcome of the methods, although
the outcome of `swept` with two intervals was known.

- Same 8 beams, seeds 8001 to 8020, budget of 2500. Three masters: `gpfull`
  (surrogate), `oafull` (OA, Hamming correction), `randomtrfull` (random boxes of the
  trust region). Same first boxes (two covers, thus at most 4 boxes), four probes, 10 n final
  evaluations, no early stop. `oalsqfull` (least squares) is secondary.
- 50 iterations per box: with two intervals, ten iterations rank the boxes badly
  (rank correlation with converged values 0.50 to 0.93 on the 8 beams, 0.90 to 1.00
  with 50), on boxes drawn with another seed and without running any method.
- Main comparisons: surrogate and OA against random boxes, then against
  `multistart`, already run. Same test and Holm correction, same criterion: significantly
  better on at least 5 problems of 8, significantly worse on none.
- Secondary: each master against itself with ten intervals.
- The count of the basins costs evaluations, which are not in the budget: to be said.

#### Outcome with two intervals on the beam

All the 640 runs are finished, without failure (`beam/two-*.jsonl`). The criterion is met
by no master.

- Against random boxes with two intervals: surrogate better on 0 and worse on 0; OA with the
  Hamming correction better on 2 (`clamped` 6 and `simple` 3, 20 segments) and
  worse on 0; with least squares, better on 1 and worse on 0.
- Against `multistart`: surrogate better on 0 and worse on 3; both OA better on 0
  and worse on 2; random boxes better on 0 and worse on 2.
- Two intervals against ten: surrogate better on 5, OA (Hamming) on 4, random boxes on 4,
  none worse. The iterations per box differ too (50 against 10).
- Runs within 1 % of the best value known, of 160: OA 49 (Hamming) and 45 (least
  squares), random boxes 38, surrogate 37, `multistart` 59, `multistart_10` 60.

26 of the 160 runs of random boxes with two intervals ended before 2300 evaluations,
all with 10 segments.

### Checks of the implementation of the surrogate master, after the outcomes

- 12 analytic runs of the paper repeated with the code used on the beams: same
  final value for the 12, same trajectory for 10; 1 to 4 evaluations of
  difference late in the 2 others.
- 20 distinct trajectories for the 20 seeds on every analytic problem.
- Against random boxes of the trust region on the 12 functions, keeping only the random
  runs which spent their budget does not change the outcome.
- Rank correlation between the prediction and the value of unseen boxes, ten intervals
  (`check_learning.py`): anywhere, 0.80 to 1.00 on 6 functions and 0.29 to 0.85 on the 8
  beams; around the best box, 0.59 to 0.98 and 0.65 to 0.94.

### Outcome on the short cantilever from random designs

All the 24 runs are finished (`cantilever/`). The multistart runs 53 to 64 starts.

- Median compliance: surrogate 82.36, random boxes 82.88, `multistart` 82.52; best run:
  80.63 (surrogate, seed 205), 82.41 and 81.91.
- The surrogate is lower than random boxes on 5 pairs of 8 (p = 0.46, 0.92 after Holm)
  and than `multistart` on 5 of 8 (p = 0.84, 0.92 after Holm): no significant
  difference.

## Trusses with frequency constraints

Written after a trial of 10 starts per truss to check the scripts, before the runs which
count. New candidates; the results on the short cantilever are kept.

- `truss_37`: bridge of 37 bars, 14 areas and 5 heights. The model gives the mass
  (359.786 kg) and the frequencies (20.000, 40.000, 60.000 Hz) of a published design.
  Heights between -0.5 and 2.5 m, as in the public model; a variant, `truss_37_positive`,
  between 0.1 and 3 m, removes the flat bridges.
- `truss_52`: dome of 52 bars, 8 areas and 5 coordinates, rebuilt from its descriptions;
  the source tables were not accessible, so that the grouping of the bars is not
  verified. Two readings of the horizontal variable of the second ring are screened.
- Local solver: SLSQP, with a penalized violation as a variable. Seeds 1000 to 1199: 200
  random starts in the scaled box of the variables.
- The criterion above is applied with the infeasible ends counted as failures, and
  reported also over the feasible ends only. The best value is the lowest feasible one.
- No master solver nor global method is run on them before the choice.

### Outcome of the trusses

200 starts each (`screening/truss_*.jsonl`). The gap is that of the median end to the best.

| Case | Feasible | Best (kg) | Median gap, feasible ends | Within 0.1 %, all starts | Retained |
| --- | --- | --- | --- | --- | --- |
| `truss_37` | 23 | 359.778 | 0 % | 11.5 % | no |
| `truss_37_positive` | 200 | 359.778 | 0 % | 100 % | no |
| `truss_52_diagonal` | 170 | 193.134 | 61.9 % | 20 % | no |
| `truss_52_radius` | 160 | 193.134 | 4.5 % | 25 % | no |

The bridge has one optimum; the infeasible ends of `truss_37` disappear when the
heights stay positive. The dome is multimodal, with about ten optima between 193 and 503 kg,
but the best one is reached by a start in four or five: more than the 10 % allowed.

### The dome with less symmetry

Written after one random start per case and one descent from the dome of 13 variables, to
check the scripts, before the runs which count.

- Same bars, supports, masses, bounds and frequency limits; the design has only the
  symmetries of a group (`relaxed_dome`): `dome_4`, quarter turns and mirrors, 16
  variables; `dome_2m`, half turn and mirrors, 28; `dome_2`, half turn, 45; `dome_1`,
  none, 91. They are not the standard problem of the literature.
- Same local solver, 200 starts (seeds 1000 to 1199), same criterion: a median end at
  least 5 % above the best mass and at most 10 % of the starts within 0.1 % of it, the
  infeasible ends being failures; also reported over the feasible ends.
- A design of a more symmetric case is admissible in the others: the best mass of a case is
  the lowest one over its starts, those of the more symmetric cases, and one descent
  from the best design of each.
- The number of analyses of a descent is reported: it tells how many descents a budget
  allows.

### Outcome of the domes with less symmetry

`screening/dome_*.jsonl`, table made by `report_truss.py`. The four domes meet the criterion.
The last columns are the gap expected from the best of 10 descents, drawn among the 200, and
the analyses of a descent.

| Case | Variables | Feasible of 200 | Best (kg) | Median gap, feasible / all | Within 0.1 % | Best of 10 | Analyses |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `dome_4` | 16 | 168 | 161.303 | 7.8 / 16.2 % | 6.5 % | 7.3 % | 170 |
| `dome_2m` | 28 | 157 | 159.908 | 31.7 / 40.7 % | 4.5 % | 0.4 % | 257 |
| `dome_2` | 45 | 145 | 159.908 | 8.7 / 22.9 % | 0.5 % | 3.6 % | 597 |
| `dome_1` | 91 | 159 | 153.040 | 6.6 / 8.3 % | 0.5 % | 4.0 % | 1045 |

The best design of `dome_2` and that of `dome_1` were reached by one start: lighter designs may
exist.
