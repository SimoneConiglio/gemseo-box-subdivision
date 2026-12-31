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

## Second test (`PROTOCOL2.md`), 1440 of 1440 runs

- **Class A, superiority: holds**, against every method, for the area and the runs solved.
- **Class B, non-inferiority: not shown** against the multistart, -4.8 [-13.6, +5.5] of area for
  a margin of -5: inconclusive. It holds against the Gaussian process, DIRMIN and CMA-ES.
- **The claim asks both: as written, it is not established.** Its first half is.

Limits: every method spent its budget, but for the Gaussian process, which stops between 2302 and
2500 calls. No method compared searches one variable at a time, though class A is made of sums
of functions of one variable: such a baseline is missing. With a coupling carrying 10 % of the
variance 3 runs of 10 are solved, and none with a rotation of 15 degrees in 10 variables.

```text
runs, and those which stopped before 2400 calls
  dirmin_paired:always   180  early   0  []
  dirmin_paired:raw      180  early   0  []
  gp:always              180  early  79  [('shubert', 20, 9401, 2351), ('cosine', 20, 9401, 2310), ('gramacy', 20, 9401, 2310), ('forrester', 20, 9401, 2311)]
  gp:raw                 180  early  63  [('cosine', 20, 9401, 2305), ('gramacy', 20, 9401, 2307), ('forrester', 20, 9401, 2306), ('cosine_rotated', 20, 9401, 2305)]
  ipop_cmaes:raw         180  early   0  []
  multistart:always      180  early   0  []
  multistart:raw         180  early   0  []
  oa:raw                 180  early   0  []

CLASS A: area, solved, calls | 10 variables | 20 variables
  dirmin_paired:always     4.2    8.3    2395 |    8.4   16.7 |    0.0    0.0
  dirmin_paired:raw        3.1    8.3    2421 |    6.3   16.7 |    0.0    0.0
  gp:always               13.8   38.3    2154 |   20.9   50.0 |    6.7   26.7
  gp:raw                  11.3   31.7    2218 |   19.1   50.0 |    3.5   13.3
  ipop_cmaes:raw           3.7    6.7    2408 |    7.3   13.3 |    0.0    0.0
  multistart:always        0.0    0.0    2500 |    0.0    0.0 |    0.0    0.0
  multistart:raw           1.0    1.7    2476 |    1.9    3.3 |    0.0    0.0
  oa:raw                  64.2   88.3     894 |   70.6   90.0 |   57.8   86.7
  outer approximation minus the best version of each method
  gp:always             area +50.4 [+31.3, +62.1]  solved +50.0 [+18.3, +81.7]  calls -1260.2 [-1552.9, -781.8]  better
  multistart:raw        area +63.3 [+39.4, +83.8]  solved +86.7 [+63.3, +100.0]  calls -1581.7 [-2094.7, -984.6]  better
  dirmin_paired:always  area +60.0 [+37.9, +78.4]  solved +80.0 [+56.7, +100.0]  calls -1500.6 [-1959.5, -946.3]  better
  ipop_cmaes:raw        area +60.6 [+37.2, +80.2]  solved +81.7 [+58.3, +100.0]  calls -1514.3 [-2004.9, -930.9]  better

CLASS B: area, solved, calls | 10 variables | 20 variables
  dirmin_paired:always    18.6   22.0    2034 |   26.9   32.0 |   10.3   12.0
  dirmin_paired:raw       21.7   32.0    1957 |   28.5   42.0 |   15.0   22.0
  gp:always               31.8   48.0    1705 |   39.0   54.0 |   24.7   42.0
  gp:raw                  30.1   48.0    1746 |   38.1   56.0 |   22.2   40.0
  ipop_cmaes:raw           2.7    8.0    2432 |    4.9   14.0 |    0.5    2.0
  multistart:always       32.3   48.0    1693 |   39.3   54.0 |   25.3   42.0
  multistart:raw          36.7   50.0    1584 |   43.5   58.0 |   29.8   42.0
  oa:raw                  31.8   45.0    1704 |   44.4   58.0 |   19.2   32.0
  outer approximation minus the best version of each method
  gp:always             area +0.0 [-3.8, +4.3]  solved -3.0 [-9.0, +4.0]  calls -0.3 [-107.4, +95.7]  not inferior
  multistart:raw        area -4.8 [-13.6, +5.5]  solved -5.0 [-22.0, +13.0]  calls +120.8 [-136.3, +338.8]  NOT SHOWN
  dirmin_paired:raw     area +10.1 [-0.2, +21.9]  solved +13.0 [+1.0, +27.0]  calls -252.2 [-547.9, +4.1]  not inferior
  ipop_cmaes:raw        area +29.1 [+12.3, +46.8]  solved +37.0 [+15.0, +59.0]  calls -728.0 [-1170.0, -308.4]  not inferior

runs solved, of 5              dirmin_paired dirmin_paired     gp:always        gp:raw ipop_cmaes:ra multistart:al multistart:ra        oa:raw
  shubert                 10               0             0             0             0             0             0             0             5
  shubert                 20               0             0             0             0             0             0             0             5
  cosine                  10               0             0             4             5             4             0             1             5
  cosine                  20               0             0             3             1             0             0             0             5
  gramacy                 10               0             0             0             0             0             0             0             5
  gramacy                 20               0             0             0             0             0             0             0             5
  forrester               10               5             5             5             5             0             0             0             5
  forrester               20               0             0             5             3             0             0             0             5
  fourier                 10               0             0             4             3             0             0             0             5
  fourier                 20               0             0             0             0             0             0             0             5
  fourier_coupled         10               0             0             2             2             0             0             0             2
  fourier_coupled         20               0             0             0             0             0             0             0             1
  shubert_rotated         10               0             0             0             0             0             0             0             0
  shubert_rotated         20               0             0             0             0             0             0             0             0
  cosine_rotated          10               0             5             5             5             2             1             2             5
  cosine_rotated          20               0             0             1             2             1             0             0             3
  gramacy_rotated         10               0             0             0             0             0             0             0             0
  gramacy_rotated         20               0             0             0             0             0             0             0             0
  fourier_rotated         10               0             0             0             0             0             0             0             0
  fourier_rotated         20               0             0             0             0             0             0             0             0
  peaks                   10               0             0             2             3             0             5             5             4
  peaks                   20               0             0             3             4             0             5             5             0
  cluster                  9               5             5             5             5             2             5             5             5
  cluster                 18               0             5             5             5             0             5             5             4
  beam_simple_2.2         10               5             5             5             5             1             5             5             5
  beam_simple_2.2         20               5             5             5             4             0             4             5             5
  beam_simple_4.5         10               0             0             0             0             1             1             2             0
  beam_simple_4.5         20               0             0             0             0             0             1             0             0
  beam_clamped_2.2        10               1             1             5             5             0             5             5             5
  beam_clamped_2.2        20               0             0             4             3             0             2             2             2
  beam_clamped_4.5        10               5             5             5             5             1             5             5             5
  beam_clamped_4.5        20               1             1             3             2             0             4             4             2
  fourier_turned_0        10               0             0             4             3             0             0             0             5
  fourier_turned_5        10               0             0             3             3             0             0             0             4
  fourier_turned_15       10               0             0             0             0             0             0             0             0
  fourier_turned_45       10               0             0             0             0             0             0             0             0
```

## Second test, with the search one variable at a time (1080 runs)

**The superiority on class A is not maintained.** Against `coordinate20:raw`, the best version:
area -3.7 [-15.2, +6.8], solved +1.7 [+0.0, +5.0], calls +92 [-169, +380]. On class B the outer
approximation is ahead of its best version, area +12.1 [+2.6, +22.0].

Mean calls on class A, outer approximation then `coordinate20:raw`, in 10 and 20 variables:
cosine 175, 302 and 275, 551; Forrester 112, 108 and 276, 558; Fourier 386, 650 and 415, 792;
Gramacy and Lee 838, 1384 and 506, 938; Shubert 857, 1432 and 290, 581. The outer approximation
is ahead where a variable has few minima, and behind where it has many for its 10 intervals.

Seen after the results, hence a hypothesis: no other method is close to the best one on both
classes. Area on A and B: outer approximation 64.2 and 31.8, `coordinate20:raw` 67.9 and 15.9,
multistart 1.0 and 36.7, Gaussian process 13.8 and 31.8.

```text
runs, and those which stopped before 2400 calls
  coordinate10:always    180  early   0  []
  coordinate10:raw       180  early   0  []
  coordinate20:always    180  early   0  []
  coordinate20:raw       180  early   0  []
  coordinate40:always    180  early   0  []
  coordinate40:raw       180  early   0  []
  dirmin_paired:always   180  early   0  []
  dirmin_paired:raw      180  early   0  []
  gp:always              180  early  79  [('shubert', 20, 9401, 2351), ('cosine', 20, 9401, 2310), ('gramacy', 20, 9401, 2310), ('forrester', 20, 9401, 2311)]
  gp:raw                 180  early  63  [('cosine', 20, 9401, 2305), ('gramacy', 20, 9401, 2307), ('forrester', 20, 9401, 2306), ('cosine_rotated', 20, 9401, 2305)]
  ipop_cmaes:raw         180  early   0  []
  multistart:always      180  early   0  []
  multistart:raw         180  early   0  []
  oa:raw                 180  early   0  []

CLASS A: area, solved, calls | 10 variables | 20 variables
  coordinate10:always     50.6   68.3    1235 |   61.8   80.0 |   39.4   56.7
  coordinate10:raw        50.9   68.3    1227 |   62.2   80.0 |   39.6   56.7
  coordinate20:always     67.8   86.7     805 |   75.2   90.0 |   60.4   83.3
  coordinate20:raw        67.9   86.7     802 |   75.3   90.0 |   60.5   83.3
  coordinate40:always     60.3   86.7     992 |   69.5   90.0 |   51.1   83.3
  coordinate40:raw        60.3   86.7     992 |   69.6   90.0 |   51.1   83.3
  dirmin_paired:always     4.2    8.3    2395 |    8.4   16.7 |    0.0    0.0
  dirmin_paired:raw        3.1    8.3    2421 |    6.3   16.7 |    0.0    0.0
  gp:always               13.8   38.3    2154 |   20.9   50.0 |    6.7   26.7
  gp:raw                  11.3   31.7    2218 |   19.1   50.0 |    3.5   13.3
  ipop_cmaes:raw           3.7    6.7    2408 |    7.3   13.3 |    0.0    0.0
  multistart:always        0.0    0.0    2500 |    0.0    0.0 |    0.0    0.0
  multistart:raw           1.0    1.7    2476 |    1.9    3.3 |    0.0    0.0
  oa:raw                  64.2   88.3     894 |   70.6   90.0 |   57.8   86.7
  outer approximation minus the best version of each method
  coordinate20:raw      area -3.7 [-15.2, +6.8]  solved +1.7 [+0.0, +5.0]  calls +91.8 [-169.1, +379.7]  NOT SHOWN
  gp:always             area +50.4 [+31.3, +62.1]  solved +50.0 [+18.3, +81.7]  calls -1260.2 [-1552.9, -781.8]  better
  multistart:raw        area +63.3 [+39.4, +83.8]  solved +86.7 [+63.3, +100.0]  calls -1581.7 [-2094.7, -984.6]  better
  dirmin_paired:always  area +60.0 [+37.9, +78.4]  solved +80.0 [+56.7, +100.0]  calls -1500.6 [-1959.5, -946.3]  better
  ipop_cmaes:raw        area +60.6 [+37.2, +80.2]  solved +81.7 [+58.3, +100.0]  calls -1514.3 [-2004.9, -930.9]  better

CLASS B: area, solved, calls | 10 variables | 20 variables
  coordinate10:always     19.8   31.0    2006 |   26.3   38.0 |   13.2   24.0
  coordinate10:raw        19.3   30.0    2018 |   26.7   36.0 |   11.9   24.0
  coordinate20:always     13.4   20.0    2166 |   21.4   32.0 |    5.4    8.0
  coordinate20:raw        15.9   22.0    2102 |   24.8   34.0 |    7.0   10.0
  coordinate40:always     10.1   20.0    2248 |   16.7   30.0 |    3.5   10.0
  coordinate40:raw        10.3   18.0    2244 |   16.7   28.0 |    3.8    8.0
  dirmin_paired:always    18.6   22.0    2034 |   26.9   32.0 |   10.3   12.0
  dirmin_paired:raw       21.7   32.0    1957 |   28.5   42.0 |   15.0   22.0
  gp:always               31.8   48.0    1705 |   39.0   54.0 |   24.7   42.0
  gp:raw                  30.1   48.0    1746 |   38.1   56.0 |   22.2   40.0
  ipop_cmaes:raw           2.7    8.0    2432 |    4.9   14.0 |    0.5    2.0
  multistart:always       32.3   48.0    1693 |   39.3   54.0 |   25.3   42.0
  multistart:raw          36.7   50.0    1584 |   43.5   58.0 |   29.8   42.0
  oa:raw                  31.8   45.0    1704 |   44.4   58.0 |   19.2   32.0
  outer approximation minus the best version of each method
  coordinate10:always   area +12.1 [+2.6, +22.0]  solved +14.0 [+1.0, +32.0]  calls -301.6 [-550.5, -64.6]  not inferior
  gp:always             area +0.0 [-3.8, +4.3]  solved -3.0 [-9.0, +4.0]  calls -0.3 [-107.4, +95.7]  not inferior
  multistart:raw        area -4.8 [-13.6, +5.5]  solved -5.0 [-22.0, +13.0]  calls +120.8 [-136.3, +338.8]  NOT SHOWN
  dirmin_paired:raw     area +10.1 [-0.2, +21.9]  solved +13.0 [+1.0, +27.0]  calls -252.2 [-547.9, +4.1]  not inferior
  ipop_cmaes:raw        area +29.1 [+12.3, +46.8]  solved +37.0 [+15.0, +59.0]  calls -728.0 [-1170.0, -308.4]  not inferior

runs solved, of 5              coordinate10: coordinate10: coordinate20: coordinate20: coordinate40: coordinate40: dirmin_paired dirmin_paired     gp:always        gp:raw ipop_cmaes:ra multistart:al multistart:ra        oa:raw
  shubert                 10               0             0             5             5             5             5             0             0             0             0             0             0             0             5
  shubert                 20               0             0             5             5             5             5             0             0             0             0             0             0             0             5
  cosine                  10               5             5             5             5             5             5             0             0             4             5             4             0             1             5
  cosine                  20               5             5             5             5             5             5             0             0             3             1             0             0             0             5
  gramacy                 10               5             5             5             5             5             5             0             0             0             0             0             0             0             5
  gramacy                 20               2             2             5             5             5             5             0             0             0             0             0             0             0             5
  forrester               10               5             5             5             5             5             5             5             5             5             5             0             0             0             5
  forrester               20               5             5             5             5             5             5             0             0             5             3             0             0             0             5
  fourier                 10               5             5             5             5             5             5             0             0             4             3             0             0             0             5
  fourier                 20               5             5             5             5             5             5             0             0             0             0             0             0             0             5
  fourier_coupled         10               4             4             2             2             2             2             0             0             2             2             0             0             0             2
  fourier_coupled         20               0             0             0             0             0             0             0             0             0             0             0             0             0             1
  shubert_rotated         10               0             0             0             0             0             0             0             0             0             0             0             0             0             0
  shubert_rotated         20               0             0             0             0             0             0             0             0             0             0             0             0             0             0
  cosine_rotated          10               0             0             0             0             0             0             0             5             5             5             2             1             2             5
  cosine_rotated          20               0             0             0             0             0             0             0             0             1             2             1             0             0             3
  gramacy_rotated         10               0             0             0             0             0             0             0             0             0             0             0             0             0             0
  gramacy_rotated         20               0             0             0             0             0             0             0             0             0             0             0             0             0             0
  fourier_rotated         10               0             0             0             0             0             0             0             0             0             0             0             0             0             0
  fourier_rotated         20               0             0             0             0             0             0             0             0             0             0             0             0             0             0
  peaks                   10               0             0             0             0             0             0             0             0             2             3             0             5             5             4
  peaks                   20               0             0             0             0             0             0             0             0             3             4             0             5             5             0
  cluster                  9               5             5             5             5             5             5             5             5             5             5             2             5             5             5
  cluster                 18               5             5             4             4             4             3             0             5             5             5             0             5             5             4
  beam_simple_2.2         10               5             5             4             5             4             3             5             5             5             5             1             5             5             5
  beam_simple_2.2         20               3             3             0             1             1             1             5             5             5             4             0             4             5             5
  beam_simple_4.5         10               0             0             0             0             0             0             0             0             0             0             1             1             2             0
  beam_simple_4.5         20               0             0             0             0             0             0             0             0             0             0             0             1             0             0
  beam_clamped_2.2        10               4             3             3             3             3             3             1             1             5             5             0             5             5             5
  beam_clamped_2.2        20               2             2             0             0             0             0             0             0             4             3             0             2             2             2
  beam_clamped_4.5        10               5             5             4             4             3             3             5             5             5             5             1             5             5             5
  beam_clamped_4.5        20               2             2             0             0             0             0             1             1             3             2             0             4             4             2
  fourier_turned_0        10               5             5             5             5             5             5             0             0             4             3             0             0             0             5
  fourier_turned_5        10               0             0             1             1             0             0             0             0             3             3             0             0             0             4
  fourier_turned_15       10               0             0             0             0             0             0             0             0             0             0             0             0             0             0
  fourier_turned_45       10               0             0             0             0             0             0             0             0             0             0             0             0             0             0
```
