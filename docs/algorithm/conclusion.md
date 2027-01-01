<!--
 Copyright 2026 Simone Coniglio

 This work is licensed under the Creative Commons Attribution-ShareAlike 4.0
 International License. To view a copy of this license, visit
 http://creativecommons.org/licenses/by-sa/4.0/ or send a letter to Creative
 Commons, PO Box 1866, Mountain View, CA 94042, USA.
-->

# Conclusion

Box subdivision separates the exploration of the design space from local
optimization. A Cartesian subdivision turns the choice of a region into a
categorical variable; a mixed-integer master selects a box from the results of
the boxes already solved, and a local solver solves the problem within the
selected box.

## Summary of the results

**Which master selects the best boxes?** With ten intervals per variable and
twelve functions, the surrogate of the values of the boxes reaches the global
minimum in $189$ runs of $240$ in ten dimensions and $152$ in twenty, against
$60$ and $19$ for a random box of the trust region, and is significantly worse
than this random choice on no function. The classic outer approximation is
better than it on none, whether its cuts are corrected by least squares, by
selective equalities or by the Hamming distance. See the [comparison of the
masters](benchmark.md#comparison-of-the-masters).

**What do the fitted cuts bring?** They give the outer approximation
coefficients fitted to every value and gradient computed. On 32 new problems they
solve $64$ % of the runs, against $50$ % for the surrogate, $33$ % for DIRMIN and
$24$ % for a multistart. The gain is on separable objectives, all solved, and on
slightly coupled ones, where a search one variable at a time does as well. In
rotated variables they solve $20$ % of the runs only, and on problems without this
structure no advantage is shown over a multistart or a random choice of the boxes.
They are the default master, being better than the surrogate on average and on the
first two families, without a loss shown on the two others. See [Fitted
cuts](benchmark.md#fitted-cuts).

**On which problems is the global minimum reached more often?** With the
surrogate, on functions with many regularly distributed minima. Established
methods are preferable when a global trend can be followed or when many local
searches suffice. The results depend strongly on the number of intervals, for
which no rule is available.

**What is gained on the short cantilever?** The surrogate obtains the lowest
compliance, $81.43$, but random boxes give $81.97$ and $82.36$: with a single run
per setting, no advantage can be claimed.

## Results of the outer approximation

These results concern the classic outer approximation, without the fitted cuts.
The [results of the outer
approximation](benchmark.md#results-of-the-outer-approximation) answer three
questions.

**Does the master problem select better boxes?** It contributes when the boxes
are many with respect to the sub-problems allowed by the budget. In two
dimensions, with $100$ boxes, a random choice of the boxes within the trust
region is as effective; in five, ten and twenty dimensions it decreases the area
under the data profile by $0.05$, $0.02$ and $0.02$, without changing the
success significantly. The slopes of the cuts contribute in five dimensions
only; in higher dimensions, the ranking of the boxes rests on the observed
values, through the repair of the cuts. Against the enumeration of the $100$
boxes of the Rastrigin function in two dimensions, the outer approximation
reaches the optimum from all twenty starting points at a median cost of a third
of that of the enumeration.

**On which problems does it reach the global minimum?** More often than the
baselines on problems whose basins the subdivision separates with fewer binary
variables than the sub-problems the budget allows: the Styblinski-Tang function
in ten and twenty dimensions and the Lunacek function in ten with two intervals
per variable, significantly against every baseline, and the Rastrigin and
Michalewicz functions in five dimensions with ten intervals, a difference
significant before the correction for multiple comparisons only. This advantage
requires a density chosen with a knowledge of the basins. On problems that local
searches or CMA-ES solve, such as the Ackley function and, in high dimension,
the Levy and Griewank functions, the baselines are better, since each box is
solved once from its centre. No method solves the rotated Rastrigin function in
ten or twenty dimensions.

**What does the swept convexity change?** It removes the only parameter of the
method expressed in the units of the objective: it solved the Rastrigin function
in two dimensions multiplied by $10^3$ from twenty starting points, and in five
from eight, whereas a margin calibrated on the unscaled function solved it from
eight and four. It is not invariant to the scale of the objective, and the
subdivision density still has to be chosen by the user.

On the short cantilever of the GGP package, a constrained problem with $108$
variables and adjoint gradients, the method obtained a compliance of $82.07$,
$2\%$ below the $84.03$ of MMA from the initial design, close to the $82.38$ of
a multistart of MMA and the $82.92$ of the classic tunneling method, most of
this decrease being obtained by its first sub-problem. On a single run of each
method and with an unknown global optimum, no advantage can be claimed.

The settings of the method were selected on four of the analytic functions,
which favours it on them; no convergence guarantee holds for the configurations
used; the analytic problems are bound constrained and cheap, the cost of the
master problems, most of the wall-clock time of these runs, not being counted in
the budget.

## Findings of the earlier studies

The following findings come from the
[earlier studies](benchmark.md#earlier-studies), made with version 0.4.0 on four
problems in two and five dimensions; their figures are superseded by those of
the paper. In particular, with the current version and $10\,000$ evaluations,
the flat subdivision reaches the optimum of Ackley in five variables from
nineteen starting points of twenty and the deep hierarchy from five, which
reverses the last of these findings:

- compared with the exhaustive enumeration of the boxes, the outer approximation
  reaches the same optimum after solving 20 to 36% of the boxes, at between a
  quarter and a third of the cost;
- the starting point of the sub-problems and the safeguard against
  non-convexity both determine the outcome, and both fail without warning when
  set incorrectly;
- when the subdivision separates the basins, the method requires fewer
  evaluations than multistart, CMA-ES and DIRECT, without a supplied convexity
  value: the swept configuration performs as well as the calibrated one on all
  rows of that comparison and is more reliable on two;
- a subdivision fine enough to separate the basins remains tractable, the master
  growing with the binaries and not with the boxes: the optimum of Rastrigin in
  five dimensions, not reached by any baseline, is reached with $100\,000$
  boxes;
- subdividing only the variables in which the objective is multimodal solves a
  problem that a coarse subdivision of all variables does not, and degrades the
  results when the multimodality concerns all variables;
- the density can be proposed by counting the basins along jittered axial scans.
  On Rastrigin and Styblinski-Tang the proposal, ten and two subdivisions per
  variable, reaches the optimum from fifteen and sixteen starting points of
  twenty, and on the problem with unimodal components from all of them, against
  none with two subdivisions of every variable. The error of the estimate is
  one-sided by construction, so that a count that does not converge indicates an
  unreliable proposal; on Ackley this indicator identifies the proposal to
  discard;
- the trust region must be measured in components changed and remain small: in
  five variables, a radius of two reaches the optimum of Rastrigin from fifteen
  starting points of twenty, significantly more often than a radius of one, and
  the median distance on Ackley increases with the radius;
- the ordinal proximity between neighbouring boxes brings no improvement: an
  implementation based on it is as reliable as counting components and more
  expensive, the multimodality behaving as a categorical rather than an
  ordinal choice;
- the multi-resolution encoding reaches a given resolution with fewer binaries,
  sixteen subdivisions per component with forty binaries instead of eighty, but
  gives similar results on Rastrigin and worse results on Ackley and
  Styblinski-Tang than the flat encoding at that resolution. Its cut model is
  additive over the levels, so that fewer and coarser levels perform better;
- a hierarchy of subdivisions performs worse than the flat method whenever a flat
  subdivision separates the basins, and better when a basin is too broad for any
  affordable density: on Ackley in five variables the deep hierarchy reaches the
  optimum from twelve starting points of twenty against four for the flat
  method, both terminating on their own criteria.

The following points are not established:

- Results beyond the budget of each comparison. A run whose cost equals its
  budget was stopped, and the comparison of two such runs ranks the progress made
  within the budget. On Ackley in five variables, a larger budget changed the
  result from one starting point of twenty reaching the optimum to four, and
  then no longer: both configurations terminate at the same evaluation with
  budgets of $5000$ and $10\,000$, being limited by their own stopping rules.
  The other truncated results remain subject to the same restriction.
- Generalization. The number of subdivisions, the trust-region radius and the
  headroom of the unbounded sweep were chosen on the problems on which they are
  reported. The convexity margin is no longer among these settings, but a claim
  on the general performance of the method requires a separate set of test
  problems or a protocol fixed in advance.
- A rule for the number of subdivisions. The density must follow the spacing of
  the basins rather than the dimension, and this spacing is not known in advance.
  The experiments give an upper limit, the number of binaries the budget can
  identify, and a lower limit, the spacing of the basins, but no single value is
  suitable for the four problems: ten subdivisions per variable is the best
  density for three of them and the worst for the fourth.
- Convergence of the convexified method. Runs terminate on the trust region or on
  the stall counter, never on the optimality test, so that the theoretical
  guarantee is not attained for any constant; removing both limits to recover it
  would require the sub-problems the method is designed to avoid.
- Behaviour with constraints. The analytic problems are bound-constrained only;
  the short cantilever is the only constrained problem, with a single volume
  constraint.
- Expensive objectives. The method is intended for sub-problems costing minutes,
  whereas the analytic problems cost microseconds per evaluation. At a budget of
  $500$ evaluations in five variables, this method reaches the optimum of
  Styblinski-Tang significantly less often than DIRECT and EGO and ends
  significantly further from that of Ackley than CMA-ES, DIRECT, EGO and
  tunneling, while no method reaches that of Rastrigin; EGO takes about a
  hundred times the computation time of the method, a cost that becomes
  negligible only for expensive objectives. A comparison on such an objective is
  required to conclude.

## Further work

Eight directions follow from the results.

**Coupled variables in the fitted cuts.** A cut is linear in the one-hot vector
and so represents a sum of functions of one variable. Representing interactions
requires products of binaries, which enlarge the master, or a change of
variables, which the boxes do not follow.

**Boxes without feasible design.** The surrogate assumes a value for every box. A
model of the constraint violation in the master would extend it to problems in
which some boxes contain no feasible design.

**Use of the sensitivities, and larger dimensions.** The surrogate does not use
the post-optimal sensitivities, which could be added to its data at the price of
a larger covariance matrix. Less frequent updates of its hyperparameters and
incremental predictions would reduce its cost.

**Subdivision guided by the constraints.** Counting basins along axial scans
proposes the density and indicates which variables to subdivide, but it is based
on the objective only. For an objective such as the mass under a non-convex
constraint, the count returns one subdivision per component and reports itself
as converged, the objective having a single basin. A constraint-aware count, the
minima of $f$ restricted to each maximal feasible interval, treats disconnected
feasible sets and active-set corners with a single rule. Three difficulties
remain for stress-constrained problems: a density field is neither subdivided by
this method nor affordable to scan, which calls for a reduced parameterization;
a stress-feasible region is rarely bounded by planes normal to the design
variables, so that axial scans across an oblique boundary may overcount it or
miss it; and a singular optimum lies in a degenerate part of the feasible set of
zero volume, which no sampling of feasibility reaches.

**Convexity without calibration.** The margin and the constant are absolute
quantities in the units of the objective. The sweep removes them, and reaches
the optimum from as many starting points as the calibrated margin, within two,
on the unscaled functions. Three points remain: the headroom of the unbounded
form was chosen on the two problems of annex C and requires validation on other
problems; the pure convexification has not been swept, only the adaptive repair;
and the sweep is driven from this package because the released master does not
implement it, a workaround to be removed when `MASTER_SWEEPS_CONVEXITY`
indicates that it does.

**A master that keeps its cuts when the boxes change.** The hierarchies restart a
master at each node, which explains their poor performance. A master over a
growing set of leaves, adding binaries when a box is split and keeping all cuts,
would implement a lazy branch-and-bound. It cannot be built on a catalogue
design space fixed at construction, and requires a dedicated master problem.

**A meaningful lower bound.** Runs terminate on the trust region or on the stall
counter because the convexification degrades the lower bound by its constant.
Reporting the bound without a term that vanishes at every integer point would
give a meaningful gap, and allow a run to terminate on an optimality certificate
rather than on its budget.

**Expensive constrained problems.** The method is designed for sub-problems that
cost minutes and provide adjoint gradients, and for constraints that make some
boxes infeasible. The short cantilever is a first case of this kind; at small
budgets, Bayesian optimization remains the reference on the hardest analytic
landscapes, and a comparison on an objective whose cost makes the surrogate
overhead negligible is needed to decide between the two approaches.
