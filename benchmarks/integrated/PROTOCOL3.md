# Test of the oriented cuts on new problems, by families

**Status: agreed by the author on 2027-01-01, as written**, before any code or run of these
problems. The proposals of section 9 stand: margin of 5 points, the change of section 3 tried,
`gpseq` on 5 instances, no problem added. Changes since then are in section 10.

## 1. Claims

The method turns the cuts along directions found in a few Hessians, places them at the barriers of
fitted profiles, and lets the outer approximation choose the region (`axes/NOTES.md`).

- **H1, superiority, class A.** Where the objective is a sum of functions of one variable along
  unknown orthogonal directions, the method needs fewer calls than the methods which do not know these
  directions.
- **H2, superiority, class A.** There, the regions and the cuts bring something *beyond the
  directions and the profiles*: the method beats two simpler ones given the same directions.
- **H3, non-inferiority, class B.** Where there is no such structure, it does not lose to the
  original algorithm, whose cuts follow the axes.

Each claim is judged and reported alone. H1 without H2 means that the directions are the
contribution and not the outer approximation; it would be written so.

No claim is made on sums with a coupling (class C): on the used problems the method lost there.

## 2. What is known already, all on used problems

Area / runs solved (%), seeds 9401 to 9405. These numbers suggested the claims and prove none.

| | rotated sums | beams |
|---|---|---|
| the method | 80.8 / 100 | 42.0 / 60 |
| one direction at a time, same directions | 53.5 / 90 | |
| profiles alone, same directions | 69.4 / 85 | |
| original algorithm, along the axes | 7.0 / 15 | 46.8 / 65 |

The method was written while looking at these rotated sums. On the beams its loss to the original is
-4.9 points, interval [-12.6, +0.4]: as it stands, H3 would probably not be shown.

## 3. The method, and one change decided before the test

The method is `fitted:seq:wells+shape+probe+gibbs+finish`, commit `ac3cc8e`, no setting changed.

One change is tried, for a cause already found: without structure, the Hessians and the gradients
at random points cost 94 to 134 calls for a negative answer.

- After two Hessians, the directions of the first are measured on the second. "Coupling" is
  the share of the squared Hessian out of its diagonal.
- If the coupling is above 1e-3 and not below half of that along the axes, the original algorithm
  (the stored `fitted`) runs along the axes with the calls left. Otherwise nothing changes.

It is tried once, on the 150 used runs (rotated sums, sums along the axes except A 6, peaks and
clusters, beams). It is kept if the area loses less than 1 point on the rotated sums and on the
sums along the axes, and gains at least 2 points on the beams, peaks and clusters together.
Otherwise the method is tested as it is. No other threshold is tried.

## 4. Problems, none used before

10 and 20 variables (9 and 18 for the clusters). An *instance* draws the rotation, the shifts and the
coefficients. Instances 1 to 10, generator seed 20280115, which are also the seeds 9501 to 9510 of the
methods. All methods receive the same instance and the same first point.

### Class A: sums along orthogonal directions, drawn at random

Each function of one variable below is used along every direction, with another shift for each.
Out of its interval it is extended smoothly and never goes below its optimum. The optimum of the sum is
placed in the middle 80 % of the domain.

A1, many minima along every direction:

1. `sines`: sin t + sin(10 t / 3), on [2.7, 7.5].
2. `growing`: t sin t + t cos 2t, on [0, 10].
3. `damped`: exp(-t) sin(2 pi t), on [0, 4].
4. `bump`: -(t + sin t) exp(-t^2), on [-10, 10]. Flat nearly everywhere: an unfavourable case, where
   the Hessians may vanish.
5. `chirp`: cos(t^2) + t / 10, on [0, 6]. Wells of unequal width.
6. `wells`: minus a sum of six Gaussians, places, widths and depths drawn for each direction.

A2, half of the directions, drawn at random, being convex quadratics with curvatures drawn:

7. `ramp`: -(1.4 - 3t) sin 18t, on [0, 1.2].
8. `slow`: sin t + sin(2 t / 3), on [3.1, 20.4].
9. `cubes`: sin^3 t + cos^3 t, on [0, 2 pi].
10. `sextic`: a polynomial of degree 6 whose derivative has five roots drawn in the interval.

### Class B: no such structure

B1, structure that the method cannot represent: sums along directions which are *not* orthogonal (the
matrix of the directions has singular values between 1 and 3).

1. to 3. `sines`, `chirp` and `wells` along such directions.

B2, not additive:

4. `bowls`: smoothed minimum of 30 quadratics of different widths and axes.
5. `network`: the weights of a small network of tanh units fitted to data made by another one.
6. `morse`: clusters of 5 and 8 atoms, Morse potential of range 6.

B3, from engineering, analytic gradients:

7. `coating`: the thicknesses of the layers of an optical coating, mean reflectance over a band.
8. `array`: the places of the elements of a linear antenna, smoothed maximum of the side lobes.
9. `tones`: frequencies and amplitudes of 5 and 10 sinusoids fitted to a signal.

### Class C: coupled sums, no verdict

`wells` and `damped` along orthogonal directions, plus products of neighbouring rotated variables which carry
5, 20 and 50 % of the variance. They show where the advantage ends. Expected from
A 6: the method solves few of them and `coordinate` more.

### Checks, before any method is run

A problem is discarded only if its gradient disagrees with finite differences by more than 1e-4,
relative, or if its optimal value is wrong. Results are never a reason, nor is being easy: a problem
solved by the multistart at once is kept and said to be easy.

Optimal values: for A, one variable at a time on a fine grid; for the non-orthogonal sums, by
placing all the minimizers at one point; for `bowls`, by descents from each center; zero for
`network` and `tones`, whose data are exact; for `morse`, the published energies, reached by local
searches. For `coating`, `array` and class C, the best value found by any method or by a multistart of 100 000 calls
made *after* all the runs. No global optimum is claimed for these.

## 5. Methods

2500 calls, one for a value and one for a gradient, those which find the directions included.

| method | directions | compared for |
|---|---|---|
| the method of section 3 | found | |
| `fitted`, the original algorithm (branch `fix/scaled-master`, `fccecd3`) | axes | H1, H3 |
| `multistart`, `dirmin_paired`, each with plain and scaled SLSQP | none | H1 |
| `ipop_cmaes` | none | H1 |
| `gpseq`, instances 1 to 5 only, for its cost | axes | H1 |
| `coordinate`, 10, 20 and 40 samples per side | found, the same | H2 |
| `profile`, no region nor cut | found, the same | H2 |

For a rival with several versions, the one with the largest area **on the test**, class by class,
is compared: this favours the rivals. All the methods run on classes A, B and C.

Information: the method, `fitted` and `profile` use every value and every gradient they paid for;
`gpseq` learns from one value per region. A win over `gpseq` is thus a win of the whole method and not
of the cuts. The rivals of H2 do not have this handicap, which is why H2 is a claim of its own.

Explained without a verdict, on class A: the method with the *exact* directions given for free, to
separate what is lost in finding them.

## 6. Criteria

A run is solved within 1e-4 max(1, |f*|) of the optimal value; within 1 % of the best value known for
`coating`, and 0.1 dB for `array`. The main measure is the area under the data profile, linear in the calls
(`analyse_test2.measure`); the second one is the share of runs solved.

Differences are paired by instance. The interval comes from a bootstrap over the *functions* (10 in A, 9
in B), their dimensions and instances together. Three claims are made, so the intervals are at
98.3 %. Within a claim every condition must hold against every rival, which needs no further
correction. With so few functions a bootstrap is optimistic, hence the count of functions below.

- **H1** holds if, against each rival, the interval of the area and that of the runs solved
  exclude 0 in favour of the method, and the area is larger on at least 8 functions of 10.
- **H2** holds if, against `coordinate` and against `profile`, the interval of the area excludes 0, the
  area is larger on at least 8 functions of 10, and the lower end for the runs solved is above -5 points.
- **H3** holds if the lower end of the interval of the area against `fitted` is above -5 points.

A claim is *refuted* if an interval lies wholly on the wrong side (of 0 for H1 and H2, of -5 for H3),
and *inconclusive* otherwise. Inconclusive is not a success and is not written as one.

Expected, to be compared with the outcome: H1 holds; H2 is open, `profile` having been close; H3
is likely to be inconclusive with 9 functions, even if the change of section 3 is kept.

Always reported: a table by function and dimension for every method, the classes B1, B2 and B3 apart,
how often the directions were kept in each class and how far they were from the true ones, the calls
they cost, the computing times.

## 7. Safeguards

- The code, the problems, the analysis and the checks of section 4 are committed before the first
  run. The analysis is tried on invented rows only.
- Every run spends its budget or reaches a known optimum; this is checked before any score is read. A
  run that stops early is counted as it is, and reported.
- A run over 1800 s is repeated once, then counted as not solved. A crash is counted as not solved.
- Runs are written to a file and resumed from it, one thread each, on a frozen copy of the code.
- No score is read before all the runs are done. If a defect is found afterwards, the verdict stays
  that of the first scores, and the corrected ones are given apart.
- The limits of time inside a master depend on the machine: all the methods run on the same one, and
  the number of masters stopped by their limit is reported.

## 8. Cost, and what the test will not say

About 500 runs per method: 200 in A, 180 in B, 120 in C. From the times already measured (20 s
for the method, 30 s for `fitted`, 250 s for `gpseq`, on 4 cores), about 1 h for the method, 1 h for `fitted`,
4 to 5 h for `gpseq`, and 2 to 3 h for all the others: 8 to 10 h. Without `gpseq`, 4 to 5 h. The
times of `coating` and `array` are not known.

- Class A has, by construction, the structure the method looks for. H1 says what is gained when
  it is there, not how often it is there. Class B3 is too small to say it.
- No statement is made beyond 20 variables, nor for topology optimization.
- No statement of novelty follows from it. To be read before one is made: LA-MCTS and partitions by
  oblique trees; adaptive coordinate descent; additive Gaussian processes with learnt projections;
  projection pursuit; active subspaces; multi-level single linkage. This list is from memory and has
  not been checked.

## 9. For the author to decide, before the protocol binds

1. The margin of 5 points for H3, the same as in `PROTOCOL2.md`.
2. The change of section 3: tried as written, or the method tested as it is.
3. `gpseq`: on 5 instances, or left out.
4. Problems to add to B3, closer to the author's applications.

## 10. Amendments

2027-01-01, before any method was run on the problems of section 4:

- Files: `families.py` (problems), `check_families.py` (checks), `run_test3.py` (runs).
- "The original algorithm" is the pilot `fitted` of `pilots.py`, whose stored results are in section 2;
  the branch named in section 5 is that of the package, which these runs do not use.
- `coordinate` in section 2 had 20 samples per side, whatever its name `coordinate:seq:10` says.
- If the change of section 3 finds no structure, the rivals of H2 run along the axes too, with the
  calls left: they get the same directions as the method.
- An instance of `morse` changes the seed of the methods only: there is nothing to draw.
- The box of the variables is the interval of the function in every direction, as in `unseen.py`. Where a
  function goes down out of its interval, its extension is curved to stop halfway above its minimum.
- Checks of section 4 passed by every problem: gradients within 1e-8 of finite differences, optima
  attained and nothing lower found. The energies of `morse`, -9.044930 and -19.327420, are those of Doye
  and Wales (arXiv:cond-mat/9709201, structures 5A and 8B), and are reached by local searches.

2027-01-01, outcome of section 3, before any run of the test:

| 150 used runs, area / solved | as it is | with the change | difference |
| --- | --- | --- | --- |
| rotated sums | 80.8 / 100 | 78.6 / 95 | -2.2 |
| sums along the axes | 90.8 / 100 | 90.8 / 100 | 0.0 |
| beams, peaks, clusters | 48.5 / 68 | 49.4 / 68 | +1.0 |

The rule asks for no loss above 1 point and a gain of 2: **the change is rejected** and the method is
tested as it is (`oriented-full` in `run_test3.py`; its rivals of H2 are `profile-full` and
`coordinate-*-full`). The loss comes from two runs on rotated sums stopped wrongly: one Hessian does
not always tell the directions apart. Decision: `trial3.py`; runs: `trial3.jsonl.gz`.

The analysis is `analyse_test3.py`, tried on invented rows. The methods were started once on an instance
which is not in the test (number 11), to see that they run; no score was read.
`reference3.py` makes the long multistarts after the runs. `cma` is version 4.6.0.

2027-01-01, 15:50 CET, during the runs (1603 of about 5800 rows written), no score read:

- **Defect of the method, left as it is.** Some runs of `oriented-full` never end. The stack of four of
  them, all on `damped_coupled_*`, shows the same place: `Search.unsolved` in `axes/oriented.py` draws
  points until one falls in a region not explored yet, with no stop when none is left. The first
  ones were two runs of `sextic` (class A), one of `wells_coupled_50` and one of `damped_coupled_5`.
  It follows the rule of section 7: run twice, then counted as not solved, even if the optimum had been
  reached before the loop, since the history is lost. The verdict stays that of these runs. The runs that
  did not end are made again with a stop in this loop after the verdict, and given apart.
- `test3.jsonl.gz` is a copy of the unfinished runs, saved in case the machine is lost.

2027-01-01, 18:10 CET, at the author's request, still before any score is read. This replaces the
amendment of 15:50:

- **The loop without end is fixed.** When the planes leave few regions, all of them end up solved. After
  20 000 draws without a new region (the number already used by the design), `Search.explore` now makes a
  descent from a random point of the domain, so that every step spends calls. Nothing changes while a
  region is left. The same loop was in `Search.other`, which the test does not use.
- Checks, on the calls used and the times only: the 11 runs which did not end now end in less than
  60 s; three runs which ended before give the same history, value by value.
- The test was stopped and started again with the fixed code. **All** the runs of `oriented-full` are made
  again, so that they come from one code; the runs of the other methods, which do not reach this
  loop, are kept. Three runs stopped by hand were removed from the file and are made again.
- The verdict is that of the fixed method. What the verdict would be with the 11 runs counted as not
  solved is given apart. The runs before the fix are in `test3_before_fix.jsonl.gz`.
- It was known, when fixing, which runs did not end (`sextic` 4, `sines_skewed` 1, coupled sums 6), not
  what any method scored.

2027-01-01, 20:00 CET, 5487 of 5500 rows of the main methods written, no score read:

- **One crash, a second defect, not fixed during the test.** `oriented-full` on `damped_coupled_5`,
  10 variables, seed 9508 (class C, no verdict). `Search.plan` changes the grid of the splines, then
  returns early when the planes stay at the same places, without computing again which points of the grid
  are in which interval (`Cuts.cell`). The two no longer have the same size. The run is counted as not
  solved. The same mismatch may also, without a crash, give wrong starting points in other runs of
  the method, also in classes A and B: how many is not known. Unlike the loop, a fix could change runs which
  end, so it is tried after the verdict and given apart, as section 7 says.
