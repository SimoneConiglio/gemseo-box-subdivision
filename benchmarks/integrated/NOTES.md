# Cuts fitted to every value and gradient: development notes

Aim, set by the user: an outer approximation better than the other methods on the area under
the data profile, the problems solved and the number of calls, on all the problems.

Work in progress, on development seeds (7001 and following) only. Nothing here is a result.

- A cut is linear in the one-hot vector. Its coefficient for an interval of a variable is no
  longer the slope at the solution of the box times the distance, but the change of a
  function of this variable, a spline fitted to all the values and gradients computed in the
  boxes, or a coefficient per interval fitted to the values of the boxes.
- Integrating the gradients alone fails on Rastrigin: they gather at the bottoms of the basins.
- The cuts differ by their smoothness and their locality; the one that predicted the last
  boxes best is used first.
- 10 of the 24 analytic problems are sums of functions of one variable, which
  favours this form of cut. To be said with any result.

## Round 1, seeds 7001 and 7002, 32 problems, 2500 calls

Solved: 1e-4 of the optimum, or 1 % of the best amplitude known for the beams. The area is that
under the data profile, linear in the calls. Runs solved and area, all problems:

| Method | Solved | Area |
| --- | --- | --- |
| cuts, four smoothnesses and five boxes at a time | 54.7 % | 33.4 |
| cuts, finer windows when the search stalls | 56.2 % | 32.0 |
| Gaussian process, frozen | 60.9 % | 34.4 |
| `multistart` | 23.4 % | 16.2 |
| `dirmin_paired` | 28.1 % | 20.9 |
| `cmaes` | 17.2 % | 5.3 |

## Rounds 2 to 5, same seeds and problems

Changes kept: coefficients per interval with the penalty chosen by leave-one-out error; a cut
lowered by its own standard deviation as second probe; bounds released only when the master
stalls; one initial cover (10 boxes); one trust region per cut, in number of variables changed.
High values are weighted down instead of capped, which distorted the fit.

| Variant | Solved | Area |
| --- | --- | --- |
| round 3, no trust region, 10 points per box | 51.6 % | 34.6 |
| round 4, trust region, 10 points | 50.0 % | 34.2 |
| round 4, trust region, 6 points | 53.1 % | 38.7 |
| round 5, 4 points | 50.0 % | 38.0 |
| round 5, 6 points, releases and boxes rewarded equally at the start | 56.2 % | 40.0 |
| round 5, 3 points, second lowered cut (63 runs of 64) | 44.4 % | 36.7 |
| Gaussian process, frozen | 60.9 % | 34.4 |

Never solved by any method: Michalewicz, rotated Rastrigin, rotated Styblinski-Tang 20.

A run of round 5 (Rastrigin 10, seed 7001, 3 points) never ended: the trust region was down to
one variable, every box within it was known, no box was proposed and the radius never changed.
The radius now grows until a new box is found. Rounds 4 and 5 were run before this correction.

Rounds 2 to 5 were compared on two seeds, so differences of a few points are not reliable, and
the settings were chosen on them, so they are optimistic. Round 6 uses three seeds.

## Rounds 6 to 8, seeds 7001 to 7003, after the correction of the endless loop

Common settings: 6 points per box, two lowered cuts, trust region, releases and boxes rewarded
equally at the start. 96 runs per variant.

| Variant | Solved | Area | Analytic area | Beam area |
| --- | --- | --- | --- | --- |
| common settings (round 6) | 55.2 % | 39.6 | 45.4 | 22.2 |
| unreliable cuts skipped (7) | 52.1 % | 38.0 | 44.3 | 19.0 |
| skipped, and finer windows in the second half of the budget (7) | 58.3 % | 38.8 | 45.4 | 19.2 |
| the same, releases by gain per call (8) | 55.2 % | 37.9 | 44.6 | 17.8 |
| the same, distant descents at stalls (8) | 51.0 % | 36.8 | 42.6 | 19.2 |
| the same, both (8) | 52.1 % | 35.4 | 41.2 | 17.9 |
| Gaussian process, frozen | 59.4 % | 32.5 | 37.0 | 18.7 |
| `multistart` | 24.0 % | 16.6 | 14.6 | 22.6 |
| `dirmin_paired` | 29.2 % | 22.5 | 23.5 | 19.5 |

Rejected: the increasing transformation of the objective (tried on 12 cases, no gain), releases
by gain per call, distant descents. The last two were suggested by Griewank and Levy: they
repaired those cases when tried on a few of them, and lowered the results over all the problems.

These mechanisms are not specific to a function in the code, but they were chosen by looking at
the problems that failed. Fresh seeds alone would not test this: other problems are needed.

From here on, nothing is added: see `PROTOCOL.md`.

## Decision

The master stays a mixed-integer linear problem, in `gemseo-bilevel-outer-approximation`; the
fitted coefficients are an option of its cuts (branch `feat/fitted-coefficients`). The local
search of the prototype is kept as a possible separate solver of such masters, to be studied apart.

## Ablation, seeds 7001 to 7003, 96 runs per variant

| One mechanism removed | Solved | Area | Analytic area | Beam area | By the rule |
| --- | --- | --- | --- | --- | --- |
| none (reference) | 55.2 % | 39.6 | 45.4 | 22.2 | |
| trust region | 56.2 % | 40.7 | 44.3 | 30.1 | dropped |
| waiting for a stall before a release | 56.2 % | 38.4 | 42.4 | 26.5 | kept |
| local splines | 53.1 % | 38.9 | 43.3 | 25.6 | kept, by 0.1 point |
| cuts lowered by their deviation | 50.0 % | 37.0 | 42.0 | 22.2 | kept |
| 6 points per box, 10 instead | 52.1 % | 35.5 | 40.2 | 21.5 | kept |
| cuts fitted to the boxes only | 47.9 % | 35.0 | 40.2 | 19.4 | kept |
| splines, all of them | 37.5 % | 22.5 | 22.8 | 21.6 | kept |
| releases | 39.6 % | 16.9 | 22.5 | 0.1 | kept |

Amendment, before any run on the problems of the protocol: the local splines lose 0.7 of area
and two runs of 96, which is 2.1 points where the rule allows 2. They are the only part whose
cuts are not parallel, and so the only one that needs one constraint per box in the master. The
variant without them and without the trust region is therefore run too, on the same seeds, and
retained if it meets the rule against the reference.

Result of the amendment: 46.9 % solved and an area of 35.8 without the trust region and the
local splines, against 55.2 % and 39.6. The rule rejects it: the local splines are kept, and the
trust region is the only part dropped. The retained variant has 56.2 % and 40.7.

## Package version, seeds 7001 to 7003

`adaptive_correction="fitted"` of the package: 56.2 % solved, area 38.8 (analytic 42.7, beams
27.1), against 56.2 % and 40.7 for the script it reproduces, 59.4 % and 32.5 for the Gaussian
process, 24.0 % and 16.6 for the multistart. The master is a mixed-integer linear program solved
by HiGHS instead of the local search of the script. Raw runs: `package.jsonl.gz`.

## Final test (`PROTOCOL.md`), 1249 of 1250 runs

The outer approximation is **not dominant**. BBOB, 23 functions, 10 and 20 variables:

| Method | Runs | Solved | Area | Mean calls | Area, five targets |
| --- | --- | --- | --- | --- | --- |
| outer approximation | 230 | 25.2 % | 21.4 | 1964 | 32.0 |
| Gaussian process | 229 | 29.7 % | 23.4 | 1916 | 35.8 |
| multistart | 230 | 26.5 % | 22.4 | 1939 | 34.7 |
| dirmin_paired | 230 | 30.0 % | 25.8 | 1856 | 43.9 |
| ipop_cmaes | 230 | 11.3 % | 3.6 | 2411 | 16.6 |

Outer approximation minus the other method, 95 % interval over the functions:

| Method | Area | Solved |
| --- | --- | --- |
| Gaussian process | -1.8 [-4.6, +0.5] | -4.3 [-9.1, -0.4] |
| multistart | -1.0 [-3.6, +1.5] | -1.3 [-4.8, +2.6] |
| dirmin_paired | -4.3 [-11.5, +0.6] | -4.8 [-13.9, +1.7] |
| ipop_cmaes | +17.9 [+7.1, +29.2] | +13.9 [+3.9, +25.7] |

Unseen beams, 20 runs: solved 60 % and area 40.8, against 75 % and 50.7 for the Gaussian
process, 75 % and 60.1 for the multistart, 30 % and 22.2 for dirmin_paired, 0 for ipop_cmaes.

No method solves a run of 13 of the 23 functions. The missing run is the Gaussian process on
function 12, instance 5, 10 variables: it exceeded the limit of 1500 s twice. The test was
stopped once by the time limit of the machine and resumed from the file, nothing changed.

## After the test: a defect, and the corrected figures (post hoc, not a verdict)

40 of the 250 runs of the outer approximation, all those of functions 2, 10, 11 and 12, stopped
after 20 to 71 calls: with values above about 1e7 the solver declared the master infeasible. The
cuts are now scaled (branch `fix/scaled-master`); the scores on the development problems are the
same. These 40 runs were redone (`test_rerun.jsonl.gz`); the 210 others are those of the test.

SLSQP also stops after two calls where the first gradient is very large. Scaling the objective by
its first gradient (`scaled_slsqp.py`) changes each method differently: it is reported for the
multistart (`test_scaled_multistart.jsonl.gz`), the only one run on the whole test with it.

| BBOB, 230 runs | Solved | Area | Outer approximation minus it: area | solved |
| --- | --- | --- | --- | --- |
| outer approximation, corrected | 29.6 % | 24.8 | | |
| multistart, scaled SLSQP | 32.6 % | 26.0 | -1.2 [-8.9, +5.9] | -3.0 [-13.5, +6.5] |
| dirmin_paired | 30.0 % | 25.8 | -1.0 [-3.5, +1.6] | -0.4 [-3.9, +3.5] |
| Gaussian process (229 runs) | 29.7 % | 23.4 | +1.5 [-3.0, +7.9] | +0.0 [-5.2, +7.0] |
| multistart, as tested | 26.5 % | 22.4 | +2.3 [-3.1, +10.4] | +3.0 [-4.3, +13.9] |
| ipop_cmaes | 11.3 % | 3.6 | +21.2 [+9.7, +33.7] | +18.3 [+6.5, +32.2] |

The outer approximation ties with every method but CMA-ES, and is still not dominant. The beams
were not concerned by the defect.

## Why the outer approximation is behind on the unseen beams

The four beams differ: by beam, runs solved of 5 for the outer approximation, the Gaussian
process and the multistart of the test are 5, 5, 5 (`clamped_3`, 10), 4, 4, 4 (`clamped_3`, 20),
3, 4, 3 (`simple_1.5`, 10) and 0, 2, 3 (`clamped_1.5`, 20). The gap comes mostly from the last.

Where the calls go, on seven traced runs of the beams (`trace_diag.py`, `trace_desc.py`):

- The models of the cuts predict little. The rank correlation of the value predicted for a box
  with the value found is between -0.50 and 0.45, against 0.88 to 0.97 for the best model
  on Rastrigin and Styblinski-Tang and 0.80 on Levy. These are the boxes the master chose, so the
  correlation over all boxes may be higher; the contrast between problems remains.
- 28 to 52 % of the calls still go to boxes. They bring little when the models predict nothing.
- A descent costs about 200 to 600 calls, much as in the multistart, and ends at similar
  values. The outer approximation runs 2 to 6 complete ones, the multistart 7 to 10. It has
  fewer trials at the same chance of success.

This explains the ranking on seven runs; no variant has tested it yet. The rule sharing the calls between boxes and descents counts improvements;
it does not look at whether the models predict.
