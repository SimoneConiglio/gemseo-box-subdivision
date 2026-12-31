# Test of the fitted cuts on problems never used

Written before the ablation was read and before any method was run on these problems.

## 1. Simplification, on the development problems

Seeds 7001 to 7003, 32 problems. The reference is the variant of the common settings of round 6.
One mechanism is removed at a time. It is dropped from the method if, without it, the area
over all the problems loses less than 1 point and the runs solved lose at most 2 points.
Mechanisms dropped one by one are then dropped together, and the result is compared with the
reference by the same rule; if it fails, the most useful one is put back, and so on.
No mechanism is added after this step, and no setting is changed after the first run of step 2.

## 2. Problems

- BBOB: 23 functions of COCO (all but the step ellipsoid, whose gradient is null), 10 and 20
  variables, instances 1 to 5. An instance changes the shift, the rotation and the optimal
  value. One seed per instance: 9301 to 9305. 230 runs per method.
- Beams not used so far: `simple_1.5` and `clamped_3` in 10 variables, `clamped_1.5` and
  `clamped_3` in 20, seeds 9301 to 9305. 20 runs per method. They had been left out by the
  screening, so they may be easy; they are reported apart.

The gradients of BBOB are central differences, charged as one call, for every method. The
functions 16 and 23 are nearly fractal: their gradient carries little information.

## 3. Methods

The simplified outer approximation; the Gaussian process with releases, frozen; `multistart`;
`dirmin_paired`; `ipop_cmaes`. 2500 calls, one for a value and one for a gradient.

## 4. Criteria

A BBOB run is solved within 1e-4 of the optimal value; a beam run within 1 % of the best
amplitude found by any method.

1. Area under the data profile, linear in the calls (main criterion).
2. Share of runs solved.
3. Mean number of calls, 2500 for a run not solved. The median over the runs solved is given
   but not used, since each method solves other runs.
4. The area averaged over the targets 1e1, 1, 1e-1, 1e-2 and 1e-4, as a check.

The outer approximation is said better than another method on a criterion if the 95 %
interval of the difference, by a bootstrap over the functions (not over the runs), excludes 0.
It dominates only if this holds for criteria 1 and 2 against every other method.
Every result is reported, by group of COCO functions too, whatever the outcome.

## 5. Amendments, before any run on the problems of section 2

- The simplification of section 1 drops the trust region only (`NOTES.md`).
- The outer approximation tested is the one of the package, not the script of the study:
  branch `feat/fitted-coefficients`, commit `321ea27`, `adaptive_correction="fitted"`, 4 probes,
  6 iterations per sub-problem, 10 intervals per variable. On the development problems it solves
  56.2 % of the runs with an area of 38.8, against 56.2 % and 40.7 for the script.
- The driver is `run_test.py` and the analysis `analyse_test.py`, committed with this amendment.
- Differences are paired by run, and the bootstrap draws the functions, the two dimensions of a
  function together. The beams are given apart, without an interval: they are four.
