# One separable spline model per constraint: exploratory notes

Written before any run. Exploratory: no claim, no confirmation. It changes neither the package nor
the article, whatever the outcome.

## Idea

The fitted cuts merge the constraints in one violation per box, fitted with one coefficient per
interval. Here each constraint has its own model, g_i(u) ~ c_i + sum_j psi_ij(u_j), fitted to the
values and Jacobians the sub-problems already compute, like the objective.

- **Same matrix.** The splines, points and weights are common to all outputs: one factorization,
  several right-hand sides. Common weights: those of the objective (distance to the centre of the
  fit, high objective values weighted down), times the same decreasing function applied to the
  largest excess of a constraint above its own median. The second factor also applies to the
  gradients. It is close to 1 unless a constraint has extreme values.
- **Same point.** The minima of phi_j and psi_ij over an interval are at different points. The
  master chooses points t_jc, a few per interval, which serve the objective and all constraints.
- **Variant A**, `points`: min eta, eta >= each cut at the points chosen, one point per variable,
  c_i + sum psi_ij(t_jc) z_jc <= 0. The boxes already solved are excluded when proposed, as now.
  If no predicted point is feasible, the largest scaled violation is minimized instead.
  The points chosen start the sub-problem. The model of the values of the boxes (probes 2 and 3)
  has no points: it keeps its coefficient per interval, plus the shape of the global spline
  inside the interval. The rest is the code of the package at fccecd3, unchanged.
- **Variant B**, only if A is clearly too slow.

To be chosen on the tuning problems only, once: the number of points per interval (6 or 10); the
fit used for the constraints (global or local); the constant c_i (of the fit, or such that the
model is exact at the best box).

## Problems

Unit cube, objective and constraints scaled to a standard deviation of 1 over it. Objectives of
`benchmarks/problems.py`: `styb` (Styblinski-Tang, 1 constraint), `schw` (Schwefel, 3) and `rast`
(shifted Rastrigin, 5). A constraint is a sum over the variables of a line plus a sine, with
random coefficients; its level is 0.5 standard deviation below its value at the minimizer of the
objective alone, which is thus infeasible.

- `a` separable; `b` the same plus products of neighbouring variables; `c` the same functions of
  rotated variables.
- 10 variables for the three objectives, 20 for `styb` and `rast`: 15 problems.
- `truss_10`: the 10-bar truss of minimum mass, stress and displacement limits, 10 areas on a
  logarithmic scale. Nearly unimodal, kept as a structural check.
- `dome_4`: 16 variables, 5 frequency limits.

Tuning problems: `styb` and `rast` in 10 variables, seeds 7001 and 7002.

## Budget

One per value and one per gradient, the constraints counted with the objective: 250 n. `dome_4`
keeps its count, one analysis with its gradients, 5000. Starting points: same seeds.

## Step 3, prediction before optimization

Training data: the first 50, 100 and 200 boxes of a run of the current method with the constraints
in the sub-problems only, which favours neither model. Test boxes, solved apart: 100 at one to
three changes of interval from the best box, where the master searches.

- Violation model: the function of the package, on the boxes; its prediction is its cut.
- Splines: the least largest violation reachable by one choice of points in the box (a linear
  problem).
- Measures: rank correlation of the prediction with the computed violation of the box; balanced
  share of boxes correctly predicted feasible or not. Also the rank correlation of each g_i at the
  solution of the box, for the splines.
- Added after a trial on four runs, before the others: the area under the ROC curve of the feasible
  boxes, free of any threshold; and the violation model repaired. Its function caps the values
  from their median, so that where more than half of the boxes are feasible all violations become
  zero and its cut is a positive constant. `uncapped` removes the cap. The criterion is unchanged,
  and a constant prediction has a rank correlation of 0.
- **Stop criterion**: if, averaged over the problems `a`, the splines are not better on both
  measures, stop and report.

## Step 4, comparison

`oa_main`, `oa_elastic`, `points`, `multistart` (same constrained SLSQP), `coordinate` (one
variable at a time on the exact penalty, with the same constrained SLSQP). 5 seeds, 8001 to 8005;
8006 to 8010 added if `points` is within 5 points of share solved of the best other method.
Penalty of `oa_elastic` and `coordinate`: 10, as for the domes; it must exceed the sum of the
multipliers at the best design, to be checked.

- Solved: feasible to 1e-6 and within 1e-4 relative of the best known.
- Area under the data profile: mean over the runs of the share of the budget left when solved.
- Median of the best feasible value, and time per run.
- Best known: the best of all the runs and of a long multistart, and for `a` of a mixed-integer
  problem on a fine grid, which is nearly exact.

"Works" would mean: more runs solved than `oa_main`, `oa_elastic` and `multistart` on `a` and `b`,
and not fewer on `c` and on the structures. `coordinate` is reported beside it in all cases.

# Results

## Step 3: the splines predict better, the trial goes on

34 runs, seeds 7001 and 7002, 100 test boxes at each of three sizes (`prediction.jsonl`,
`prediction-report.txt`). Means over the sizes and runs; global splines; "repaired" is the
uncapped violation model with its mean constant.

| Problems | Rank correlation: splines, violation, repaired | Balanced share correct: splines, violation, repaired |
| --- | --- | --- |
| `a` | 0.71, 0.35, 0.40 | 0.88, 0.50, 0.61 |
| `b` | 0.56, 0.30, 0.31 | 0.73, 0.50, 0.60 |
| `c` | 0.39, 0.22, 0.24 | 0.60, 0.50, 0.54 |
| `truss_10` | 0.64, 0.51, 0.48 | 0.60, 0.52, 0.65 |
| `dome_4` | 0.20, 0.15, 0.10 | 0.57, 0.49, 0.49 |

- The criterion is met on `a`. The advantage shrinks with the coupling, and is small on the dome,
  where nothing predicts the constraints: the rank correlation of each of them is 0.1.
- The violation model of the package calls almost no box feasible (none on `a`, `b` and `c`,
  where 45 % are): its cut passes above all the boxes, and is constant where most are feasible.
- The splines are optimistic: on `c` and the dome they call about 75 % of the boxes feasible,
  for 45 % and 7 %.
- The constant exact at the best box changes nothing: the constant of the fit is kept.
  Local fits are as good as global ones, better on the truss: both are tried in the tuning.

## Tuning, before the comparison

`styb` and `rast` in 10 variables, seeds 7001 and 7002, 12 runs each (`tuning.jsonl`). These six
problems are therefore tuning problems in the comparison too.

| Points per interval, fit of the constraints | Solved | Area | Time |
| --- | --- | --- | --- |
| 6, global | 75.0 % | 57.7 | 102 s |
| 6, local (length 0.15) | 91.7 % | 65.6 | 100 s |
| 10, global | 75.0 % | 60.5 | 148 s |

Retained: 6 points and the local fit, `points,con=0.15`. The differences are of one or two runs.
A mixed-integer problem is stopped at a relative gap of 1 % or after 2 s, which happens for more
than half of them with 5 constraints: these runs depend on the speed of the machine.

## A faster master, added during the comparison

Asked for while the comparison was running, with its partial results known: this is a
variant after the fact, `points,con=0.15,solver=local`. Only the solver of the master
changes. HiGHS is replaced by an annealing of 64 copies of the point, moved one variable
at a time, each copy with its own weight of the violation (1 to 100); the best feasible
point met is returned.

Settings chosen on masters recorded on `rast_a_10`, `rast_c_10` and `schw_b_10`, seed
7001 (9 per problem): mean loss against HiGHS stopped at 5 s of -0.002, 0.009 and 0.019,
in units of the largest term of a cut, for 0.12 to 0.17 s per master. Tried and dropped:
one weight for all the copies (no feasible point, or a loss up to 0.5), and moves of two
variables (twice to three times the time, for little).

Fixed before its runs: same 17 problems and seeds 8001-8005, after the end of the other
runs. It does the same work if its share solved is at most 5 points below that of
`points,con=0.15`. Its time is reported as it is.

Making HiGHS itself faster was tried too, on 24 recorded masters (`rast_a_10`,
`rast_c_10`, `schw_b_10`, `truss_10`): the local search gives a bound, and the points
whose reduced cost in the linear relaxation exceeds the gap are removed, which loses no
better solution. Two thirds or more of the points go in most cases, yet the time of HiGHS
only falls from 42.4 s to 39.5 s in all, plus 3.7 s of search: no gain. The relaxation is
too weak. The time is spent closing the gap, not finding a solution. Not kept. These
times are processor times, limited to 5 s per master, on a loaded machine.
