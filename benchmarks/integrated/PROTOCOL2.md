# Test of a narrower claim on new problems

Written before any run on the problems of section 3 and before the variant of section 2 exists.

## 1. Claim

Where the objective is a sum of functions of one variable with many minima, possibly with a weak
coupling, the outer approximation with fitted cuts needs fewer calls than the other methods
(superiority, class A). Elsewhere it does not lose to them (non-inferiority, class B).

## 2. One change, decided on the development problems

The calls are shared between boxes and descents by what the models predict:

- skill: the rank correlation of predicted and found values over the last 20 boxes solved, for
  the best model, clipped to [0, 1]; 1 until 10 boxes are solved after the initial design;
- the descents get a share 1 - skill of the calls, in place of their share of improvements.

Run on the 32 development problems, seeds 7001 to 7003. The change is kept if the area over the
analytic problems loses less than 1 point and the area over the beams gains at least 3 points
against the corrected version (42.7 and 27.1). Otherwise the corrected version is tested as it
is. There is one trial: no other value is tried for the 20 boxes, the 10 boxes or the share.

## 3. Problems, none used before

10 and 20 variables. Shifts, scales and rotations are drawn from a seed fixed here (20270101),
so that no optimum is at the center of the domain.

Class A, by the formula: sums of functions of one variable, each variable with its own shift.

1. Shubert's sum of five sines, on [-10, 10].
2. Cosine mixture.
3. Gramacy and Lee's function of one variable, summed.
4. Forrester's function, summed.
5. Random Fourier series of five terms, another one for each variable.
6. The same as 5, plus a coupling x_i x_{i+1} that carries 10 % of the variance.

Class B, everything else:

1. to 4. Problems 1, 2, 3 and 5 of class A in rotated variables.
5. Maximum of 50 Gaussian peaks (one global), with random axes.
6. Lennard-Jones clusters, 5 atoms (9 variables) and 8 atoms (18 variables), in a box.
7. to 10. Beams `simple` and `clamped` at the frequencies 2.2 and 4.5.

Seeds 9401 to 9405: 60 runs of class A and 100 of class B per method. The optimal values are
computed for class A 1 to 5 (one variable at a time), known for B 1 to 6 or, where the rotation
moves the optimum out of the domain, avoided by drawing the shift again. For A 6 and the beams
the reference is the best value found by any method, all runs included.

A problem is discarded before the test only if its gradient fails a check by finite differences
or its optimal value is wrong. Results of a method are never a reason to discard one.

Apart, without a verdict: problem A 5 in 10 variables rotated by 0, 5, 15 and 45 degrees in
consecutive pairs of variables, to show where the advantage ends.

## 4. Methods

- the outer approximation of section 2, with one version of SLSQP: the one, plain or scaled by
  the first gradient, with the larger area on the development problems with the retained code;
- the Gaussian process, the multistart, DIRMIN from the common start (`dirmin_paired`), each
  with both versions of SLSQP. The version with the larger area **on the test** is compared,
  class by class, which favours the competitors;
- `ipop_cmaes`.

2500 calls, one for a value and one for a gradient.

## 5. Criteria

A run is solved within 1e-4 max(1, |f*|) of the optimal value, or within 1 % of the best
amplitude for a beam. Area under the data profile and share of runs solved, differences paired by
run, 95 % interval by a bootstrap over the problems, the two dimensions of one together.

- **Class A, superiority**: the interval excludes 0 in favour of the outer approximation for the
  area and for the runs solved, against every method.
- **Class B, non-inferiority**: the lower end of the interval is above -5 points for the area
  against every method.

The claim holds only if both hold. If one fails, it is reported as failed; "inconclusive" is
said of class B when the interval contains both -5 and 0. With 6 and 10 problems the intervals
will be wide, and an inconclusive class B is a likely outcome.

## 6. Safeguards, from the defects found in the first test

- Every run must spend its budget. The number of calls of each run is checked before any
  score is read; a run that stops early is examined, reported, and counted as it is.
- If a defect is found after the scores are read, the scores with the defect stay the verdict and
  the corrected ones are given apart.
- Runs over 1500 s are repeated once, then counted as not solved.
- The code, the problems and the analysis are committed before the first run of section 3.

## 7. Implementation, before the first run of section 3

- Section 2: branch `feat/skill-share`, commit `c4a92ac`. The best model is the one with the
  least median error over the last 20 boxes, as for the first probe of the master.
- Problems: `unseen.py`; driver: `run_test2.py`; analysis: `analyse_test2.py`, tried on
  synthetic rows only. Gradients agree with finite differences to 7e-5 or better, and the
  optimal values are attained at the points where the optimum is placed. The two clusters
  reach their published energies by local searches.
- The functions of Gramacy and Lee and of Forrester are extended by their tangents outside
  their interval, so that shifts and rotations keep the optimal value. A shift draws the place
  of the optimum in the middle 80 % of the domain; no scale is drawn.
- The problem of the series at 0 degree is that of class A 5 in 10 variables.

## 8. Outcome of section 2, before the first run of section 3

| 96 development runs | Analytic area | Beam area | Area | Solved |
| --- | --- | --- | --- | --- |
| corrected version, plain SLSQP | 42.7 | 27.1 | 38.8 | 56.2 % |
| corrected version, scaled SLSQP | 42.7 | 24.7 | 38.2 | 57.3 % |
| share by skill, plain SLSQP | 42.1 | 27.4 | 38.4 | 55.2 % |
| share by skill, scaled SLSQP | 42.0 | 23.7 | 37.4 | 54.2 % |

The change gains 0.3 point on the beams where the rule asks 3: it is rejected. The version tested
is the corrected one, branch `fix/scaled-master`, commit `fccecd3`, with plain SLSQP.

## 9. A rival added after the results were read

Class A was won by a wide margin, but no method compared searches one variable at a time, which
may be enough for a sum of functions of one variable. `coordinate.py` is added, with 10, 20 and
40 samples per variable and both versions of SLSQP. As for the others, the version with the
larger area on the test is compared, class by class, with the same criteria. Its settings are
written before its first run on these problems and are not changed; it is checked before on the
separable development problems only. Superiority on class A is maintained only if it holds
against this rival too.
