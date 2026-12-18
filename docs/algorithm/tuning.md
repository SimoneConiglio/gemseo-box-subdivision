<!--
 Copyright 2026 Simone Coniglio

 This work is licensed under the Creative Commons Attribution-ShareAlike 4.0
 International License. To view a copy of this license, visit
 http://creativecommons.org/licenses/by-sa/4.0/ or send a letter to Creative
 Commons, PO Box 1866, Mountain View, CA 94042, USA.
-->

# Annex C: tuning the master

The [results](benchmark.md) were obtained with tuned settings. This annex
describes how they were determined and the effect of each setting: the two
mechanisms that keep the cuts valid, the sweep that avoids choosing between their
values, the trust region that limits the region searched by the master, the two
limits that terminate a run, and the dependence of these settings on the size of
the boxes.

:::{note}
This annex reports the tuning made with version 0.4.0 of the package, before the
correction of the cuts of the adaptive repair and the stalls of six and twenty
iterations. Tables C.1, C.2b, C.3 and C.6 were run again for the paper with the
current version; their values follow. With four probes, the adaptive repair now
reaches the optimum of Rastrigin in two variables from all twenty starting
points for every margin from $30$ to $300$; in five variables, a trust-region
radius of one or two reaches that of Rastrigin from seventeen and thirteen
starting points, and a radius of five from five.

**Table C.1 with the current version.**

| probes | $\delta = 1$ | 10 | 30 | 100 | 300 |
|---|---|---|---|---|---|
| 1 | 6/20 | 14/20 | 13/20 | 15/20 (541) | 12/20 |
| 4 | 12/20 | 15/20 (654) | 20/20 (754) | 20/20 (735) | 20/20 (758) |
| 8 | 17/20 (1000) | 20/20 (1000) | 20/20 (1000) | 18/20 (1000) | 20/20 (1000) |

*Adaptive repair on Rastrigin, $n=2$: starting points reaching the optimum
(median cost, when at least fifteen) against the number of parallel probes and
the margin $\delta$.*

**Table C.2b with the current version.**

| $\delta$ | fraction of the range | distance | cost | reached |
|---|---|---|---|---|
| 100 | 448% | 4.945 | 2500 | 4/20 |
| 30 | 135% | 7.076 | 2500 | 5/20 |
| 10 | 45% | 6.689 | 2500 | 5/20 |
| 3 | 13% | 7.076 | 2500 | 2/20 |
| 1 | 4% | 7.076 | 2500 | 1/20 |

*Effect of the margin $\delta$ on Ackley, $n = 5$, $m = 10$ (range of the
objective $22.3$): median distance, median cost and starting points reaching the
optimum.*

**Table C.3 with the current version.**

|  | $\kappa = 10$ | 30 | 50 | 100 | 200 |
|---|---|---|---|---|---|
| $n=2$ | 11.44 $\cdot$ 0/20 | 0.00 $\cdot$ 18/20 | 0.00 $\cdot$ 14/20 | 0.00 $\cdot$ 15/20 | 0.00 $\cdot$ 12/20 |
| $n=5$ | 34.61 $\cdot$ 0/20 | 19.19 $\cdot$ 1/20 | 1.99 $\cdot$ 5/20 | 1.99 $\cdot$ 2/20 | 2.98 $\cdot$ 2/20 |

*Convexification constant $\kappa$ on Rastrigin, one probe, adaptive repair
disabled: median distance $\cdot$ starting points reaching the optimum.*

**Table C.6 with the current version.**

| radius | Rastrigin | Ackley | Styblinski–Tang | Griewank |
|---|---|---|---|---|
| 1 | 0.000 $\cdot$ 2500 $\cdot$ 17/20 | 4.94 | 0.000 $\cdot$ 1450 $\cdot$ 19/20 | 0.052 |
| 2 | 0.000 $\cdot$ 2500 $\cdot$ 13/20 | 4.94 | 0.000 $\cdot$ 1378 $\cdot$ 19/20 | 0.069 |
| 3 | 0.000 $\cdot$ 2500 $\cdot$ 13/20 | 9.06 | 0.000 $\cdot$ 1412 $\cdot$ 19/20 | 0.084 |
| 5 | 0.995 $\cdot$ 2500 $\cdot$ 5/20 | 10.05 | 0.000 $\cdot$ 1678 $\cdot$ 19/20 | 0.093 |

*Trust-region radius, $n = 5$: median distance $\cdot$ median cost $\cdot$
starting points reaching the optimum (Ackley and Griewank: median distance only,
many runs being stopped by the budget).*
:::

All experiments use the problems of [annex A](problems.md); the conclusions
apply to these landscapes and are not general rules. Tables C.1, C.2b, C.3 and
C.6, which appeared in an earlier version of the paper, were run from the twenty
starting points of the
[comparison with the baselines](benchmark.md#comparison-with-the-baselines)
(`benchmarks/paper_tables.py`). The other tables of this annex come from an
earlier study with eight starting points in two dimensions and three, five or
six in five, as stated in their captions; with so few starting points, a
difference of one or two starting points is not significant. A difference
between two configurations run from the twenty starting points is called
significant below when the exact McNemar test gives a $p$-value below $0.05$.

## The two convexity mechanisms

Outer-approximation cuts are supporting hyperplanes only if the value function is
convex. On a multimodal problem it is not, and the master provides two distinct
mechanisms to keep its cuts usable. They rely on different arguments and are
evaluated separately.

```{image} ../_static/figures/cuts.svg
:class: only-light
:alt: A cut that overestimates the value at the next box
```

```{image} ../_static/figures/cuts-dark.svg
:class: only-dark
:alt: A cut that overestimates the value at the next box
```

*Figure C.1. A cut that overestimates the value at the next box.*

`convexification`
: adds to the objective a convex term that vanishes at the integer points. Once
  its constant dominates the concavity of the relaxed problem, the relaxation is
  convex and the outer approximation converges. Controlled by
  `convexification_constant`, with `adapt` disabled.

`adaptive`
: corrects the slope of each cut by least squares using the pairs of points
  already evaluated, so that no cut overestimates an observed value. Controlled by
  `adapt` and the convexity margin `min_dfk`, without convexification constant.

### Adaptive repair

Table C.1 reports the results on Rastrigin with ten subdivisions per variable and
no convexification constant, in two variables, from twenty starting points, with
a budget of $1000$: number of starting points from which the optimum is reached
and, when at least fifteen, median cost.

| parallel points | `min_dfk` = 1 | 10 | 30 | 100 | 300 |
|-----------------|---------------|----|----|-----|-----|
| 1 | 0/20 | 0/20 | 5/20 | 11/20 | 12/20 |
| 4 | 2/20 | 10/20 | 19/20 (360) | 19/20 (541) | 20/20 (550) |
| 8 | 4/20 | 6/20 | 20/20 (905) | 20/20 (1000) | 19/20 (1000) |

*Table C.1. Adaptive repair on Rastrigin, $n = 2$.*

Two settings matter.

Number of parallel points. The master probes one trust-region radius per point,
over `geomspace(step / 2, step)`, so that a feasible master problem remains
available. With a margin of $100$, four points reach the optimum from nineteen
starting points of twenty, significantly more often than a single point, from
eleven; eight points reach it from all starting points but at nearly twice the
cost, the budget being spent on probes rather than boxes. The choice of four is
therefore a matter of cost rather than feasibility. With the earlier trust region
based on the catalogue values, a single point stopped a run after two or three
boxes; this was due to the metric, not to the probing.

Convexity margin. `min_dfk` is subtracted from a difference of objective values,
so that it is an absolute quantity in the units of the objective. Its effect
increases up to a threshold and then saturates: for an objective with a range of
about eighty and four points, the optimum is reached from two starting points of
twenty with a margin of $1$, ten with $10$, and nineteen or twenty from $30$
upwards. Table C.2, from three starting points, shows the same behaviour on
Rastrigin in five variables.

| `min_dfk` | 1 | 10 | 30 | 100 | 300 |
|-----------|---|----|----|-----|-----|
| Rastrigin, $n=5$ | $17.91$ · 0/3 | $5.11$ · 0/3 | $0.00$ · 2/3 | $0.00$ · 3/3 | $0.00$ · 3/3 |
| Ackley, $n=5$ | $8.99$ · 0/3 | $4.95$ · 1/3 | $4.95$ · 0/3 | $6.30$ · 0/3 | $7.23$ · 1/3 |

*Table C.2. Median distance and number of starting points reaching the optimum
against the convexity margin, $n = 5$, earlier study, three starting points.*

| `min_dfk` | 1 | 3 | 10 | 30 | 100 |
|-----------|---|---|----|----|-----|
| Ackley, $n=5$ | $13.32$ · 0/20 | $7.08$ · 6/20 | $4.95$ · 5/20 | $4.95$ · 5/20 | $6.30$ · 1/20 |

*Table C.2b. Median distance and number of starting points reaching the optimum
against the convexity margin, Ackley, $n = 5$, twenty starting points.*

An overestimated margin costs sub-problems rather than quality on Rastrigin, so
that the default is set to the first saturating value. On Ackley in five
variables, whose objective has a range of $14.5$ instead of eighty, the margin of
$100$ reaches the optimum from one starting point of twenty, the margins from
$3$ to $30$ from five or six and the margin of $1$ from none (Table C.2b); only
the difference between $3$ and $1$ is significant. The margin depends on the
units of the objective.

### Pure convexification

The constant must dominate the non-convexity of the relaxed problem, but not much
more: beyond that, every unexplored box ranks before the incumbent regardless of
the cuts, the ranking of the boxes becomes uninformative, and the method tends
towards the enumeration. Unlike the convexity margin, the constant therefore has
a useful range bounded on both sides.

Table C.3 gives the results on Rastrigin with the same protocol, `adapt`
disabled and one parallel point.

| constant | 10 | 30 | 50 | 100 | 200 |
|----------|----|----|----|-----|-----|
| $n=2$, budget $1000$ | $11.44$ · 0/20 | $0.00$ · 18/20 | $0.00$ · 14/20 | $0.00$ · 15/20 | $0.00$ · 12/20 |
| $n=5$, budget $2500$ | $34.61$ · 0/20 | $19.19$ · 1/20 | $1.99$ · 5/20 | $1.99$ · 2/20 | $2.99$ · 2/20 |

*Table C.3. Pure convexification on Rastrigin, twenty starting points: median
distance and number of starting points reaching the optimum.*

The useful range narrows as the dimension increases. In two variables the
constants from $30$ to $200$ reach the optimum from twelve to eighteen starting
points of twenty, and $10$ from none. In five variables no constant reaches it
from more than five starting points, the smaller values leaving the cuts invalid
and the larger ones making the ranking uninformative.

With one point, the adaptive repair with a margin of $100$ reaches the optimum
of Rastrigin in two variables from eleven starting points of twenty
(Table C.1), against eighteen with the constant $30$, a difference which is not
significant. With four points, it reaches it from nineteen in two variables and
fifteen in five ([Table 3](benchmark.md#density-of-the-subdivision)), against at
most five with the constant in five variables. The pure convexification is
retained because it corresponds to the theoretical argument of the outer
approximation and requires no observed pairs, but it is not the default.

The useful constants are of the order of the variation of the objective over the
design space, as is the convexity margin of the adaptive repair: both mechanisms
are calibrated against the non-convexity they must dominate, and neither is
dimensionless.

The cost does not increase with the constant: an excessive constant brings no
improvement at about the same cost, because the run terminates on one of the two
limits described below rather than on its optimality test. A large constant is
therefore not a safe default.

### Termination of the runs

Instrumenting the master problem shows why the constant cannot be increased to
the range where its guarantee applies.

The constant degrades the lower bound. The optimum $\eta$ of the master is $-996$
for a constant of $1000$ and $-9991$ for $10^4$, i.e. $\eta \approx -\kappa$. The
convexification tilts each cut by $\pm\kappa / n_{\text{comp}}$ per component, and
the relaxed master exploits this tilt. The gap
$\mathrm{ub} - \mathrm{lb} \approx \mathrm{ub} + \kappa$ therefore never closes,
and the convergence test on `ub_tol` is never satisfied. The guarantee is valid
but not attained, the algorithm never obtaining the certificate that would allow
it to stop on optimality.

The run therefore terminates on a heuristic limit: either the trust region
shrinks until the master becomes infeasible, as described in the next section,
or, when the trust region is inactive, the stall counter is reached:

```text
MILP : Stalling iterations: 10/10.
The Upper bound stopped changing for 10 iterations.
```

`upper_bound_stall` defaults to ten in the master, which these runs used: the
master stops after ten iterations without improvement of the incumbent, whatever
its lower bound. The scenario now passes `stall_before_stop`, twenty by default.
With one box solved per
iteration, this limits a run to a few dozen boxes out of a hundred, as observed in
the
[comparison with the enumeration](benchmark.md#comparison-with-the-enumeration-of-the-boxes):
between twenty and thirty-six boxes are solved, whatever the constant.

Increasing the constant thus no longer increases the exploration: since the run
terminates on one of these limits and never on the optimality test, the
exploration is determined by the limits, and the constant only determines how
well the cuts rank the boxes visited before. Removing the limits to recover the
guarantee would require solving the sub-problems that the outer approximation is
designed to avoid, as in the enumeration.

Two implementation changes would follow, neither of which is made here: restoring
the step towards `max_step` and retrying before stopping on an infeasible master,
and reporting the lower bound without the convexification term, which vanishes at
the integer points and would make the gap meaningful.

### Swept convexity

The convexity margin and the convexification constant are absolute quantities in
the units of the objective, and the suitable value is of the order of the
variation of the objective over the design space, which is unknown to the user. A
margin of $100$ reaches the optimum from nineteen starting points of twenty on
Rastrigin in two variables, whose range is about eighty, and from one on Ackley
in five variables, whose range is $14.5$ (Tables C.1 and C.2b).

The master already avoids choosing its trust-region radius: it probes one radius
per parallel point over `geomspace(step / 2, step)`, so that the parallel points
form a sweep. The same probes can carry a ladder of convexity values:

- probe $k$ of an iteration solves the master with rung $k$ of a ladder
  $\kappa_1 < \dots < \kappa_N$, geometric over two decades below its upper bound.
  The two ladders are paired, the small trust region with the raw cuts and the
  large one with the dominated cuts, so that an iteration returns both an
  exploitative and an exploratory box;
- a probe whose rung proposes a box already solved is moved to the next rung,
  until it proposes a new box or the ladder is exhausted. A higher rung changes the
  cuts, which moves the master to another region, whereas the existing elimination
  constraint only selects the next best box under the same cuts. Each step costs
  one mixed-integer solution and no objective evaluation;
- the exhaustion of the ladder by all probes is the stopping criterion: no value
  up to $\kappa_{\max}$ proposes an unsolved box.

The user then supplies only an upper bound: the number of rungs $N$ equals the
number of parallel points, since probe $k$ takes rung $k$. An overestimated bound
is less harmful than an overestimated single margin, because the low rungs remain
in the ladder.

:::{note}
The sweep is implemented in the master, in `gemseo-bilevel-outer-approximation`,
through the settings `convexity_sweep_points` and `convexity_sweep_max`. This
package provides [`SweptBoxSubdivisionSettings`](usage.md#swept-convexity), which
is translated into these two settings, and a driver that performs the sweep from
outside for master versions that do not implement it, so that the measurements
below can be reproduced with both.
:::

#### Results

Table C.4 reports the results on Rastrigin and Ackley in two dimensions with ten
subdivisions, a budget of $1000$, six starting points of the earlier study and
the adaptive repair:
median distance, median cost and number of starting points from which the optimum
is reached. The first three rows correspond to a manual calibration of the margin;
the swept rows use no margin.

| convexity | Rastrigin, range $\approx 80$ | Ackley, range $\approx 22$ |
|-----------|-------------------------------|----------------------------|
| fixed, margin $1$ | $2.487$ · 91 · 1/6 | $10.415$ · 188 · 1/6 |
| fixed, margin $10$ | $0.000$ · 226 · 4/6 | $10.415$ · 208 · 1/6 |
| fixed, margin $100$ | $0.000$ · 543 · 6/6 | $0.000$ · 428 · 4/6 |
| sweep, $\kappa_{\max} = 100$ | $0.000$ · 491 · 6/6 | $0.000$ · 517 · 6/6 |
| sweep, $\kappa_{\max} = 1000$ | $0.000$ · 532 · 6/6 | $0.000$ · 534 · 4/6 |
| sweep, observed spread | $0.000$ · 361 · 6/6 | $3.814$ · 315 · 3/6 |
| sweep, observed spread $\times 10$ | $0.000$ · 489 · 6/6 | $0.000$ · 601 · 6/6 |

*Table C.4. Fixed and swept convexity, $n = 2$, earlier study, six starting
points. [Table 5](benchmark.md#swept-convexity) gives four of these rows from
twenty starting points.*

In this earlier study, no fixed margin reaches the optimum of both problems from
all starting points. The best fixed margin, $100$, reaches Ackley from four
starting points of six, and the sweep with the same bound from six; from twenty
starting points, these counts become seventeen and nineteen, a difference which
is not significant, and the only significant difference of Table 5 is the lower
success of the margin of $10$. The sweep is also less sensitive to its bound:
a bound ten times too large costs $532$ evaluations against $491$ on Rastrigin
without changing the number of starting points reaching the optimum, whereas a
margin ten times too small reaches it from one of six. On Ackley the overestimated
bound does lose two starting points, $4/6$ against $6/6$.

#### Bound derived from the objective

The last two rows require no value from the user. Both mechanisms are calibrated
against the non-convexity they must dominate, of the order of the variation of the
objective over the design space, which the master observes as it solves boxes.
The upper bound $\kappa_{\max}$ can thus be taken as the spread of the objective
over the boxes already solved.

Used directly, this estimate reaches the optimum of Rastrigin from all starting
points for $361$ evaluations, the lowest cost of Table C.4, but gives a distance
of $3.814$ on Ackley, from three starting points of six. The spread over the boxes
already solved underestimates the spread over the design space, particularly in
the first iterations, when few boxes have been solved. On a landscape whose first
boxes are similar, such as the broad basin of Ackley, the estimate is too small to
produce the exploration that would correct it.

A headroom factor of ten on the observed spread corrects this without penalty on
the other problem: Ackley is solved from six starting points of six, and
Rastrigin from six of six for $489$ evaluations, against $543$ with the calibrated
margin. This factor is dimensionless and therefore transfers between problems,
unlike an absolute margin.

:::{warning}
The factor of ten was chosen on these two problems and is subject to the same
restriction as the other defaults of this annex. Table C.4 establishes the bounded
sweep over bounds spanning a factor of ten, and shows that the unbounded sweep
works on both problems with this headroom; two problems in two dimensions do not
establish the value of the factor.
:::

:::{note}
Table C.4 was obtained with the sweep performed by the master. When the sweep is
driven by this package around a master that does not implement it, all Rastrigin
rows are identical and three Ackley rows differ by one or two starting points:
$5/6$ instead of $6/6$ with $\kappa_{\max} = 100$, $5/6$ instead of $4/6$ with
$\kappa_{\max} = 1000$, and $1/6$ instead of $3/6$ without headroom. The external
driver cannot act on the solutions the master computes outside its probing loop,
which explains the difference. The conclusions are unchanged.
:::

#### Limitations of the sweep

The sweep does not restore the optimality test. A probe at a high rung returns a
lower bound degraded by its convexification, and the master retains the smallest
bound among the probes, so that the gap $\mathrm{ub} - \mathrm{lb}$ does not close:
the run still terminates on the trust region or on the stall counter. The sweep
replaces the calibration, not the certificate.

The sweep does not allow the two mechanisms to be combined either: it varies
`min_dfk` with `adapt` enabled, or `convexification_constant` with `adapt`
disabled, never both.

The sweep requires more than one parallel point; Table C.4 uses the adaptive
repair with four. With a single probe there is no ladder, and the highest rung is
used, the conservative end. This matters for the pure convexification, which is
configured here with a single point: swept with one probe it gives the same result
as the calibrated constant, $0.995$ for $335$ evaluations against $0.995$ for
$304$, and swept with four probes it reaches the optimum for $553$ evaluations
where the calibrated constant requires $937$. This is a single starting point and
does not constitute a measurement; since the constant has a bounded useful range,
the ladder may behave differently in that case. Table C.4 establishes the sweep of
the adaptive repair only.

## Trust region and metric

The master restricts each iteration to a neighbourhood of the incumbent box,
determined by the metric, set by the catalogue weights of the design space, and
by the radius `max_step`. The metric was incorrect during most of the development
of this package, and all experiments of this annex were repeated after its
correction.

### Constraint

The trust region is the linear constraint

$$
\sum_{j \,:\, \alpha'_j = \alpha_j} w_j(\alpha) \ \ge\ \sum_j w_j(\alpha) - \texttt{max\_step},
$$

so that a candidate is charged $w_j(\alpha)$ for each changed component, where
$w_j(\alpha)$ is the weight of the incumbent. The interval reached does not appear
in the expression.

`CatalogueDesignSpace` sets the weights of a numeric catalogue to the catalogue
values, and the catalogue of a subdivided variable is the range of its interval
indices, so that the design spaces of this package initially used

```text
x_box weights = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9]
```

This does not define an ordinal proximity. Leaving the first interval of a
component costs nothing and leaving the last one costs $m_j - 1$, wherever the
candidate moves. The region is asymmetric rather than local: from the incumbent
$(0,0)$ of a $10\times10$ subdivision with `max_step` $3$, all $100$ boxes are
admitted; from $(7,6)$, only the incumbent itself, already removed by the
elimination constraints, so that the master becomes infeasible and the run stops
for reasons unrelated to the problem. This has been reported upstream.

```{image} ../_static/figures/trust_region.svg
:class: only-light
:alt: The same radius from a low incumbent and from a high one, under either metric
```

```{image} ../_static/figures/trust_region-dark.svg
:class: only-dark
:alt: The same radius from a low incumbent and from a high one, under either metric
```

*Figure C.2. Trust region of the same radius from two incumbents, with index
weights and with unit weights.*

The design spaces of this package now set all weights to one, so that the distance
is the number of components changed by a candidate.

### Comparison of the metrics

Table C.5 compares four metrics in two variables with ten subdivisions, a budget
of $1000$ and eight starting points of the earlier study. `indexes` is the
former default based on the catalogue values, `unit` the Hamming distance now
used, `none` sets all weights to zero so that the constraint is inactive, and
`proximity` replaces the constraint by
$|v^\top\alpha' - v^\top\alpha| \le \texttt{max\_step}$ on the catalogue values
$v$, implemented in the master by the stub of `benchmarks/trust_region.py`.

| metric | Rastrigin | Ackley | Griewank |
|--------|-----------|--------|----------|
| `indexes`, step 18 | $0.000$ · 798 · 8/8 | $0.000$ · 450 · 6/8 | $0.027$ · 1000 · 0/8 |
| `indexes`, step 10 | $0.000$ · 530 · 8/8 | $0.000$ · 450 · 6/8 | $0.027$ · 1000 · 0/8 |
| `unit`, step 2 | $0.000$ · 543 · 8/8 | $0.000$ · 560 · 6/8 | $0.007$ · 618 · 0/8 |
| `unit`, step 1 | $0.000$ · 452 · 8/8 | $0.000$ · 496 · 8/8 | $0.007$ · 526 · 0/8 |
| `none` | $0.000$ · 810 · 8/8 | $0.000$ · 450 · 6/8 | $0.027$ · 1000 · 0/8 |
| `proximity`, step 9 | $0.000$ · 822 · 8/8 | $0.000$ · 487 · 7/8 | $0.007$ · 1000 · 0/8 |
| `proximity`, step 3 | $0.000$ · 990 · 8/8 | $0.000$ · 753 · 8/8 | $0.007$ · 1000 · 0/8 |

*Table C.5. Comparison of the trust-region metrics, $n = 2$, earlier study,
eight starting points.*

| metric | Rastrigin | Ackley | Griewank |
|--------|-----------|--------|----------|
| `unit`, step 2 | $0.000$ · 541 · 19/20 | $0.000$ · 528 · 17/20 | $0.007$ · 743 · 0/20 |
| `unit`, step 1 | $0.000$ · 458 · 20/20 | $0.000$ · 454 · 20/20 | $0.007$ · 530 · 0/20 |
| `none` | $0.000$ · 845 · 20/20 | $0.000$ · 591 · 15/20 | $0.007$ · 1000 · 0/20 |
| `proximity`, step 3 | $0.000$ · 1000 · 20/20 | $0.000$ · 644 · 20/20 | $0.007$ · 1000 · 0/20 |

*Table C.5b. Four rows of Table C.5 from twenty starting points.*

The unit metric with a radius of one reaches the optimum of Rastrigin and Ackley
from all twenty starting points at the lowest cost of Table C.5b, and is among
the closest on Griewank, which no configuration solves.

The ordinal proximity, described in the upstream documentation, also reaches
Rastrigin and Ackley from all twenty starting points when its radius is small,
but for $1000$ and $644$ evaluations against $458$ and $454$. The
reliability is therefore due to a small neighbourhood, which is expressed at
lowest cost by counting components. The ordinal interpretation of the interval
indices brings no improvement on a multimodal landscape, where a neighbouring box
is no more similar than a distant one: the multimodality behaves as a categorical
rather than an ordinal choice.

### Radius of the trust region

Table C.6 gives the results in five variables with ten subdivisions, a budget of
$2500$ and twenty starting points: median distance, median cost and number of
starting points reaching the optimum.

| radius | Rastrigin | Ackley | Styblinski-Tang | Griewank |
|--------|-----------|--------|-----------------|----------|
| 1 | $0.995$ · 1232 · 7/20 | $6.01$ · 2386 · 3/20 | $0.000$ · 395 · 16/20 | $0.027$ · 2408 |
| 2 | $0.000$ · 1757 · 15/20 | $6.30$ · 2500 · 1/20 | $0.000$ · 582 · 15/20 | $0.052$ · 2500 |
| 3 | $0.000$ · 2049 · 15/20 | $7.08$ · 2500 · 1/20 | $0.000$ · 773 · 20/20 | $0.036$ · 2500 |
| 5 | $0.000$ · 2500 · 15/20 | $9.06$ · 2500 · 0/20 | $0.000$ · 860 · 20/20 | $0.067$ · 2500 |

*Table C.6. Effect of the trust-region radius, $n = 5$, twenty starting points.*

A radius of one reaches the optimum of Rastrigin from seven starting points,
significantly less often than a radius of two, from fifteen; larger radii reach
it as often, at a higher cost. The median distance on Ackley increases with the
radius. The default radius is two (`TRUST_REGION_RADIUS`).

:::{warning}
On Styblinski-Tang, a radius of two reaches the optimum from fifteen starting
points, against twenty with radii of three and five, a difference which is not
significant. The default radius is a compromise over these problems and not a
general rule; when the runs of a problem stop early, the neighbouring radii
should be tested first.
:::

Disabling the shrinking of the trust region, by setting
`step_decreasing_activation` above the number of iterations, does not help: the
run then terminates on the stall counter, reaching the optimum from six starting
points of eight of the earlier study for $\kappa = 100$, with identical results
for index and unit weights, which indicates that the trust region is inactive in
both cases. The two limits replace each other, so that neither the constant nor
the radius alone recovers the guarantee.

### Euclidean trust region

The Hamming region admits any interval along the components it changes, so that a
radius of two lets a step cross the whole design space along two axes. The
alternative is to bound the Euclidean distance between the centre of the
incumbent box and the centre of the candidate box. With $c_{j,k}$ the centre of
interval $k$ of component $j$ and $\bar c_j$ that of the incumbent interval,

$$
d^2(\alpha) = \sum_j \sum_k \alpha_{j,k} \, (c_{j,k} - \bar c_j)^2 \ \le\ R^2,
$$

which is linear in $\alpha$, since exactly one $\alpha_{j,k}$ is one per
component, and remains a single constraint of the mixed-integer master. It is
implemented by patching the master in `benchmarks/euclidean_trust_region.py`,
with the catalogue weights at zero so that the built-in constraint is inactive;
the elimination of the boxes already solved and the relaxed problem solved when
the master is infeasible are those of the master, the ball being added to both.

The centres are expressed in the design space scaled to $[0, 1]^n$, and the radii
in units of the coarsest interval width, $1 / \min_j m_j$. A geometric ball then
covers the same fraction of every component whatever its density, and a step to
the face neighbour of the coarsest component costs one. With the equal densities
used here this coincides with counting intervals per component. The schedule is
that of the master expressed in these units: a floor of one width, so that the
face neighbours remain admissible, a shrink by $0.7$ after three stalled
iterations, a growth by $1.2$ up to the initial radius when a step lands within
one width of the border, and parallel probes over
`geomspace(max(R / 2, 1), R)`.

The initial radius sets the reach. From an interior box of a $10^5$ subdivision,
the Hamming radii one and two admit $46$ and $856$ boxes, the Euclidean radii
$1.5$, $2$ and $3$ admit $51$, $221$ and $1343$; in two variables, $19$ and $100$
against $9$, $13$ and $29$. The Euclidean radii $2$ to $3$ are therefore the
counterpart of the default Hamming radius, $1.5$ that of a Hamming radius of one,
and $5$ is a wide region. The Euclidean tables below come from the earlier
study: their rows `hamming` reproduce Table C.5 and the earlier versions of
Table C.6 and of Table 6, with the same seeds and budgets.

| trust region | Rastrigin | Ackley | Griewank |
|--------------|-----------|--------|----------|
| `hamming`, radius 2 | $0.000$ · 543 · 8/8 | $0.000$ · 560 · 6/8 | $0.007$ · 618 · 0/8 |
| `hamming`, radius 1 | $0.000$ · 452 · 8/8 | $0.000$ · 496 · 8/8 | $0.007$ · 526 · 0/8 |
| Euclidean, radius 1.5 | $0.000$ · 326 · 8/8 | $0.000$ · 356 · 8/8 | $0.007$ · 500 · 0/8 |
| Euclidean, radius 2 | $0.000$ · 444 · 8/8 | $0.000$ · 345 · 8/8 | $0.007$ · 530 · 0/8 |
| Euclidean, radius 3 | $0.000$ · 547 · 8/8 | $0.000$ · 494 · 8/8 | $0.007$ · 596 · 0/8 |
| Euclidean, radius 5 | $0.000$ · 812 · 8/8 | $0.000$ · 513 · 8/8 | $0.007$ · 964 · 0/8 |

*Table C.11. Hamming and Euclidean trust regions, $n = 2$, budget $1000$, eight
starting points.*

In two variables, every Euclidean radius reaches Ackley from all eight starting
points, against six for the default Hamming radius, and the radii $1.5$ and $2$
are the least expensive configurations on all three problems, $326$ evaluations
on Rastrigin against $452$ for the best Hamming radius. The cost grows with the
radius, as with the Hamming metric.

| trust region | Rastrigin | Ackley | Styblinski-Tang | Griewank |
|--------------|-----------|--------|-----------------|----------|
| `hamming`, radius 2 | $0.000$ · 2103 · 3/3 | $6.302$ · 2500 · 0/3 | $14.137$ · 598 · 1/3 | $0.027$ · 2500 · 0/3 |
| Euclidean, radius 1.5 | $0.000$ · 1468 · 3/3 | $0.000$ · 2500 · 3/3 | $28.273$ · 609 · 0/3 | $0.022$ · 2388 · 0/3 |
| Euclidean, radius 2 | $0.000$ · 1588 · 2/3 | $4.945$ · 1830 · 1/3 | $28.273$ · 706 · 0/3 | $0.025$ · 2051 · 0/3 |
| Euclidean, radius 3 | $0.000$ · 2459 · 3/3 | $4.945$ · 2500 · 0/3 | $28.273$ · 1052 · 0/3 | $0.074$ · 2500 · 0/3 |
| Euclidean, radius 5 | $0.000$ · 2500 · 3/3 | $7.228$ · 2500 · 0/3 | $14.137$ · 951 · 0/3 | $0.094$ · 2500 · 0/3 |

*Table C.12. Hamming and Euclidean trust regions, $n = 5$, ten subdivisions,
budget $2500$, three starting points, convexity margin $100$.*

In five variables the result depends on the problem. The radius $1.5$ reaches
Ackley from all three starting points, which no radius achieved in the earlier
version of Table C.6,
although within the budget only, and Rastrigin from all
three for $1468$ evaluations against $2103$; Griewank is marginally closer. On
Styblinski-Tang every Euclidean radius fails from every starting point, with a
distance of $28.27$, two components left in the wrong basin, against one
starting point of three for the Hamming region. The two basins of each component
lie five intervals apart: the Hamming region moves a component from one basin to
the other in a single step, a ball of radius below five cannot, and the cuts give
no reason to cross the intervals between them. The Euclidean region is local in
the sense of the landscape, which helps on the regular lattices of Rastrigin and
Ackley and prevents the long axial moves that Styblinski-Tang requires. The
radius again has to be small: from $1.5$ to $5$, the results degrade on every
problem except Styblinski-Tang.

The same comparison with the convexity swept, in the setting of Table 6 of the
results, five starting points and four probes, gives the same pattern.

| trust region | Rastrigin | Ackley | Styblinski-Tang | Griewank |
|--------------|-----------|--------|-----------------|----------|
| `hamming`, radius 2 | $0.995$ · 1650 · 2/5 | $0.000$ · 2500 · 3/5 | $0.000$ · 789 · 4/5 | $0.027$ · 2118 · 0/5 |
| Euclidean, radius 1.5 | $0.000$ · 1375 · 4/5 | $0.000$ · 2500 · 5/5 | $28.273$ · 759 · 0/5 | $0.025$ · 2214 · 0/5 |
| Euclidean, radius 2 | $0.000$ · 1450 · 4/5 | $0.000$ · 1912 · 5/5 | $28.273$ · 665 · 0/5 | $0.025$ · 2033 · 0/5 |

*Table C.13. Hamming and Euclidean trust regions with swept convexity, $n = 5$,
ten subdivisions, budget $2500$, five starting points.*

The `hamming` row is that of Table 6; one Styblinski-Tang run ends at a distance
of $2  imes 10^{-4}$, counted as reached by the relative tolerance of the data
profiles and not by the absolute tolerance of $10^{-4}$ used here. Both Euclidean
radii reach Rastrigin from four starting points of five and Ackley from all five,
against two and three, and lose Styblinski-Tang entirely.

The Euclidean region is therefore better on the problems whose basins are
regularly spaced at the scale of the subdivision, Rastrigin and Ackley, at equal
or lower cost, comparable on Griewank, and worse on a problem whose basins are
far apart in interval index. It does not replace the Hamming region as the
default: the failure on Styblinski-Tang is systematic rather than a matter of
radius, and the density study shows that this problem already suffers from a
fine subdivision. A region admitting both the ball and the long axial moves,
the union of a Euclidean ball and a Hamming region of radius one, is a natural
next step; a union is not a single linear constraint and needs one more binary
variable in the master, and it was not evaluated.

### Euclidean trust region spanning the design space

A second schedule starts the ball at the diameter of the subdivision and lets
the probes rather than the radius provide the locality:

- the initial and maximum radius are the distance between the centres of two
  opposite corner boxes, $\sqrt{\sum_j (m_j - 1)^2 s_j^2}$ in reference widths,
  $9\sqrt{n}$ with ten subdivisions. This is the smallest radius admitting every
  box from every incumbent; the diameter $\sqrt{n}$ of $[0, 1]^n$, $10\sqrt{n}$
  widths, admits no further box;
- with current radius $R$, the probes are spread over
  `geomspace(max(R / (2 sqrt(n)), 1), R)`, every probe radius, and $R$ after a
  shrink, being floored at one width. With equal densities the lowest probe at
  the diameter is $(m - 1)/2$, $4.5$ widths whatever $n$;
- the shrink by $0.7$ and the growth by $1.2$ are kept.

The master identifies a probe by the position of its radius in its own spread;
it is therefore given a negligible floor, so that this spread never collapses,
and each probe is solved at the radius of the same position in the spread above,
where the floor of one width applies (`schedule="diameter"` in
`benchmarks/euclidean_trust_region.py`). Probes at the floor still propose
distinct boxes, since the boxes proposed earlier in the iteration are eliminated.

The radius no longer terminates a run. Over the $24$ runs of Table C.14, the
diameter schedule ends $10$ runs on the bound test of the master, the cut model
over the ball exceeding the best value, $10$ on the budget and $4$ when no probe
proposes a new box; none ends on the stall counter or on an infeasible master.
With the default radius of two, the Hamming region ends $23$ runs of $24$ on the
bound test. The shrink does conflict with the schedule: it applies after three
stalled iterations and the run stops after ten, so that the radius decreases at
most three times between two improvements, to $0.34$ of the diameter, and in
practice stays close to it; the locality is that of the lowest probe.

| trust region | Rastrigin | Ackley | Griewank |
|--------------|-----------|--------|----------|
| `hamming`, radius 2 | $0.000$ · 543 · 8/8 | $0.000$ · 560 · 6/8 | $0.007$ · 618 · 0/8 |
| Euclidean, radius 1.5 | $0.000$ · 326 · 8/8 | $0.000$ · 356 · 8/8 | $0.007$ · 500 · 0/8 |
| Euclidean, radius 2 | $0.000$ · 444 · 8/8 | $0.000$ · 345 · 8/8 | $0.007$ · 530 · 0/8 |
| Euclidean, diameter | $0.000$ · 920 · 8/8 | $0.000$ · 580 · 7/8 | $0.007$ · 1000 · 0/8 |

*Table C.14. Diameter schedule against the rows of Table C.11, $n = 2$.*

| trust region | Rastrigin | Ackley | Styblinski-Tang | Griewank |
|--------------|-----------|--------|-----------------|----------|
| `hamming`, radius 2 | $0.000$ · 2103 · 3/3 | $6.302$ · 2500 · 0/3 | $14.137$ · 598 · 1/3 | $0.027$ · 2500 · 0/3 |
| Euclidean, radius 1.5 | $0.000$ · 1468 · 3/3 | $0.000$ · 2500 · 3/3 | $28.273$ · 609 · 0/3 | $0.022$ · 2388 · 0/3 |
| Euclidean, diameter | $0.995$ · 2500 · 1/3 | $15.974$ · 2500 · 0/3 | $0.000$ · 868 · 2/3 | $0.175$ · 2500 · 0/3 |

*Table C.15. Diameter schedule against the rows of Table C.12, $n = 5$,
convexity margin $100$.*

| trust region | Rastrigin | Ackley | Styblinski-Tang | Griewank |
|--------------|-----------|--------|-----------------|----------|
| `hamming`, radius 2 | $0.995$ · 1650 · 2/5 | $0.000$ · 2500 · 3/5 | $0.000$ · 789 · 4/5 | $0.027$ · 2118 · 0/5 |
| Euclidean, radius 2 | $0.000$ · 1450 · 4/5 | $0.000$ · 1912 · 5/5 | $28.273$ · 665 · 0/5 | $0.025$ · 2033 · 0/5 |
| Euclidean, diameter | $0.000$ · 2500 · 4/5 | $0.000$ · 2500 · 3/5 | $0.000$ · 1462 · 4/5 | $0.044$ · 2500 · 0/5 |

*Table C.16. Diameter schedule against the rows of Table C.13, swept convexity,
$n = 5$, five starting points. As in Table C.13, a Styblinski-Tang run ending
$2.16 \cdot 10^{-4}$ from the optimum is not counted as reaching it.*

| problem | density | `hamming`, radius 2 | Euclidean, diameter |
|---------|---------|---------------------|---------------------|
| Styblinski-Tang | $2^{\times 5}$ | $0.000$ · 601 · 3/3 | $0.000$ · 603 · 3/3 |
| `partly_multimodal` | 10, 10, 1, 1, 1 | $0.000$ · 729 · 3/3 | $0.000$ · 730 · 3/3 |
| Ackley | $10^{\times 5}$ | $0.000$ · 2622 · 2/3 | $0.000$ · 4023 · 2/3 |
| Griewank | 19, 13, 11, 7, 9 | $0.007$ · 3083 · 2/3 | $0.007$ · 5170 · 3/3 |
| Rastrigin | $10^{\times 5}$ | $0.995$ · 1547 · 0/3 | $0.000$ · 3086 · 3/3 |

*Table C.17. Diameter schedule with swept convexity at the estimated densities of
the earlier rows of Table D.12, three starting points, a distance below
$10^{-2}$ counting as reaching the optimum.*

With swept convexity, the diameter schedule reaches the optimum at least as
often as the Hamming region on every problem of Tables C.16 and C.17, and more
often on Rastrigin, from four starting points of five against two and from three
of three against none, and on Griewank at the estimated density. It does so at a
higher cost, the runs going to the budget in Table C.16 and costing up to twice
as much in Table C.17, and with the calibrated margin of Table C.15 it is worse
than the Hamming region on Rastrigin and Ackley. The Hamming region of radius
two therefore remains the default; the diameter schedule is the Euclidean
variant worth considering together with the swept convexity, when the budget
allows runs to the end.

| $n$ | trust region | area | at a tenth | at a quarter | at a half | at the budget |
|-----|--------------|------|------------|--------------|-----------|---------------|
| 2 | `hamming`, radius 2 | $0.87$ | 43% | 90% | 96% | 99% |
| 2 | Euclidean, diameter | $0.88$ | 68% | 88% | 94% | 99% |
| 5 | `hamming`, radius 2 | $0.64$ | 30% | 62% | 73% | 84% |
| 5 | Euclidean, diameter | $0.61$ | 40% | 51% | 68% | 84% |

*Table C.20. Data profiles of the swept configuration, four probes and ten
subdivisions per variable, with either trust region, against the targets of
Table 7 of the results; five starting points, budget $500n$. The Hamming rows
reproduce the published areas.*

Measured by the area under the data profile, the diameter schedule is level with
the Hamming region in two variables and slightly behind in five (Table C.20):
it starts faster, but its gains on Rastrigin come late in the budget, and both
end at the same fraction of the targets. It reaches the optimum more often, not
sooner.

### Euclidean trust region around the evaluated boxes

A third variant measures the distance of a candidate from the nearest evaluated
box rather than from the incumbent: a box is admitted when it lies within the
radius of at least one box already solved, feasible or not. The region is then
the union of the balls centred on the evaluated boxes, which is not a single
linear constraint. It is written with one binary $z_i$ per evaluated box $i$,

$$
d_i^2(\alpha) + (M_i - R^2)\, z_i \le M_i, \qquad \sum_i z_i \ge 1,
$$

$M_i$ being the largest squared distance from box $i$, so that the master
remains a mixed-integer linear problem with one more binary per evaluated box
(`anchor="nearest"` in `benchmarks/euclidean_trust_region.py`). The radius
schedule is the fixed one of Tables C.11 to C.13.

| trust region | Rastrigin | Ackley | Griewank |
|--------------|-----------|--------|----------|
| `hamming`, radius 1 | $0.000$ · 452 · 8/8 | $0.000$ · 496 · 8/8 | $0.007$ · 526 · 0/8 |
| Euclidean, radius 1.5 | $0.000$ · 326 · 8/8 | $0.000$ · 356 · 8/8 | $0.007$ · 500 · 0/8 |
| nearest box, radius 1.5 | $0.000$ · 1000 · 8/8 | $0.000$ · 585 · 8/8 | $0.007$ · 1000 · 0/8 |
| nearest box, radius 2 | $0.000$ · 993 · 8/8 | $0.000$ · 725 · 5/8 | $0.007$ · 1000 · 0/8 |

*Table C.18. Trust region around the nearest evaluated box, $n = 2$, budget
$1000$, eight starting points.*

| trust region | Rastrigin | Ackley | Styblinski-Tang | Griewank |
|--------------|-----------|--------|-----------------|----------|
| swept, `hamming`, radius 2 | $0.995$ · 1650 · 2/5 | $0.000$ · 2500 · 3/5 | $0.000$ · 789 · 4/5 | $0.027$ · 2118 · 0/5 |
| swept, nearest box, radius 1.5 | $0.000$ · 2500 · 5/5 | $12.350$ · 2500 · 2/5 | $14.140$ · 1138 · 0/5 | $0.025$ · 2500 · 0/5 |
| swept, nearest box, radius 2 | $0.995$ · 2500 · 2/5 | $7.076$ · 2500 · 2/5 | $14.140$ · 1526 · 0/5 | $0.027$ · 2500 · 0/5 |
| margin 100, `hamming`, radius 2 | $0.000$ · 2103 · 3/3 | $6.302$ · 2500 · 0/3 | $14.137$ · 598 · 1/3 | $0.027$ · 2500 · 0/3 |
| margin 100, nearest box, radius 1.5 | $1.920$ · 2500 · 1/3 | $17.770$ · 2500 · 0/3 | $28.270$ · 1283 · 0/3 | $0.256$ · 2500 · 0/3 |

*Table C.19. Trust region around the nearest evaluated box, $n = 5$, ten
subdivisions, budget $2500$: the swept rows in the setting of Table C.13, five
starting points, and the calibrated rows in that of Table C.12, three starting
points.*

The union of balls reaches the optimum as often as the other regions in two
variables, but almost every run spends the whole budget: the region grows with
every evaluated box and never shrinks, so that the run no longer terminates on
its own. In five variables, it is the only configuration reaching the optimum
of Rastrigin from the five starting points of the swept setting, with a radius
of 1.5, but it loses on Ackley and never reaches the optimum of Styblinski-Tang,
and with the calibrated margin it is the worst region on all four problems. It
is not retained.

## Settings in five variables

The mechanisms were tuned in two dimensions, and the results do not transfer
unchanged. In five variables the most influential setting is the density of the
subdivision, studied in [the results](benchmark.md#density-of-the-subdivision);
the mechanism comes second, and the two interact.

The density can also be estimated from the landscape: counting the basins along
jittered axial scans proposes a density, which on all problems whose count
converged coincides with the better of the two densities compared in this annex,
see [the proposed density](benchmark.md#proposed-density). The proposal fixes the
density but not the mechanism, whose effect at each density is given below.

### Mechanism at the two densities

Table C.7 compares the two mechanisms with a budget of $2500$, three starting
points and the default trust-region radius of two.

| problem | $m$ | adaptive | pure convexification |
|---------|-----|----------|----------------------|
| Rastrigin | 2 | $4.98$ · 823 | $4.98$ · 504 |
| Rastrigin | 10 | $0.00$ · 2103 · 3/3 | $1.92$ · 1407 |
| Ackley | 2 | $14.43$ · 892 | $14.43$ · 335 |
| Ackley | 10 | $6.30$ · 2500 | $4.95$ · 2500 · 1/3 |
| Styblinski-Tang | 2 | $0.00$ · 458 · 2/3 | $0.00$ · 294 · 3/3 |
| Styblinski-Tang | 10 | $14.14$ · 598 · 1/3 | $14.14$ · 421 |
| Griewank | 2 | $0.06$ · 1016 | $0.06$ · 568 |
| Griewank | 10 | $0.03$ · 2500 | $0.13$ · 1477 |

*Table C.7. Adaptive repair and pure convexification at two densities, $n = 5$.*

The pure convexification is consistently less expensive and usually not worse:
when both mechanisms reach the same result, it requires between a third and two
thirds of the cost, and on Styblinski-Tang with the coarse subdivision it is
better, reaching the optimum from three starting points of three against two, for
$294$ evaluations against $458$.

The mechanisms differ on the case the method is intended for: on Rastrigin with
ten subdivisions, the adaptive repair reaches the optimum from all starting points
and the convexification does not reach it. This justifies the higher cost of the
adaptive repair, $2103$ evaluations against $1407$, and its choice as default.

### Interaction between density and mechanism

Refining improves Rastrigin and degrades Styblinski-Tang. From two to ten
subdivisions, Rastrigin goes from a distance of $4.98$, with no starting point
reaching the optimum, to $0.00$ from all starting points, and Styblinski-Tang from
$0.00$ and two of three to $14.14$ and one of three, with both mechanisms. This is
therefore a property of the subdivision rather than of the master: Styblinski-Tang
has two basins per variable, ten subdivisions divide each basin into five boxes,
and a box without its own minimum provides a value and a sensitivity that carry no
information on the location of the minimum. Refining beyond the basins degrades
the ranking of the boxes.

Ackley improves with refinement under both mechanisms, from $14.43$ to $6.30$ and
from $14.43$ to $4.95$, but its optimum is reached at most once out of three. Its
single broad basin over a range of sixty is not resolved by any density of this
study; the deep hierarchy of [annex D](extensions.md#hierarchies) is the only
configuration that resolves it.

### Hierarchies and refinement rules

Instead of a single fine subdivision of the whole space, a hierarchy subdivides
coarsely, ranks the boxes and refines the most promising ones, applying the method
again within the bounds of one box. The product of the subdivisions gives the
resolution, so that two levels of two and five give the resolution of a flat
subdivision into ten, and the budget is concentrated instead of being spread over
$10^5$ boxes.

The results depend on the rule selecting the box to refine. Three rules were
evaluated in `benchmarks/hierarchy.py`:

`value`
: refines the boxes whose sub-problem returned the best value. It can only select
  boxes already solved, a few dozen, whose score is a single local solution
  started at the centre of the box.

`cuts`
: refines the boxes with the lowest score according to the cut model of the
  master,
  $\hat u(\alpha) = \max_i u(\alpha^{(i)}) + s^{(i)\top}(\alpha - \alpha^{(i)})$,
  which is defined at every box, including the unsolved ones. Being optimistic, it
  extrapolates downwards far from the solved boxes, and therefore ranks distant
  unexplored boxes first.

`mixed`
: one box from each ranking alternately.

Table C.8 gives the results in five variables, with a budget of $2500$ shared
between the levels and six starting points: median distance to the optimum and
number of runs reaching it.

| method | Rastrigin | Ackley | Styblinski-Tang |
|--------|-----------|--------|-----------------|
| flat $m=2$ | $4.98$ | $14.43$ | $0.00$, 5/6, 486 |
| flat $m=10$ | $0.00$, 6/6, 1920 | $6.30$† | $0.00$, 1/6, 532 |
| 2 then 5, `value` | $4.98$ | $6.30$ | $0.00$, 5/6, 872 |
| 2 then 5, `cuts` | $2.45$ | $8.11$ | $0.00$, 5/6, 987 |
| deep, 4 levels of 2, `value` | $4.98$ | $0.00$, 4/6, 2387 | $0.00$, 5/6, 1494 |
| frontier, 10 expansions, optimistic | $6.70$† | $9.71$† | $0.00$, 6/6, 2500† |
| frontier, 10 expansions, greedy | $25.87$† | $9.71$† | $0.00$, 6/6, 2500† |
| frontier, 20 expansions, optimistic | $8.43$† | $9.71$† | $0.00$, 6/6, 2500† |

*Table C.8. Hierarchies of subdivisions, $n = 5$. † stopped by the budget; the
distance is an upper bound. The frontier expands boxes until the budget is spent
and is therefore always stopped by the budget.*

The deep hierarchy, dividing each variable in two at each of four levels and
refining the best box by its value, reaches the optimum of Ackley in five
dimensions from four starting points of six, with a median distance of zero,
whereas the flat subdivision at its best density reaches it from two even with
four times the budget. It also terminates on its own criterion, after $2387$
evaluations, unlike the flat run with $m=10$.

On the other problems it performs worse: on Rastrigin it gives $4.98$, whereas the
flat subdivision reaches the optimum from all starting points, and on
Styblinski-Tang it reaches the optimum as often as the coarse flat subdivision for
three times the cost.

A descending hierarchy cannot backtrack: the box refined at one level is the only
region seen by the next level, so that the errors of an unreliable score
accumulate. Consequently:

- `cuts` improves the results where the observed values are unreliable
  (Rastrigin, from $4.98$ to $2.45$) and degrades them where they are informative
  (Ackley, from $6.30$ to $8.11$): an optimistic model favours exploration, which
  is detrimental when the ranking already designates the correct region;
- the frontier, the only shape able to return to a box previously passed over,
  performs worst on Rastrigin, $6.70$ optimistic and $25.87$ greedy, and more
  expansions degrade it further, $8.43$ with twenty. Backtracking does not
  compensate for the loss of the model: each node restarts a master with few cuts,
  and this shape creates the largest number of nodes.

The poor performance of the frontier is significant because it is the natural
next step: a best-first search over the boxes of all levels, scored by the cut
model, corresponds to the spatial branch-and-bound suggested by these shapes. A
hierarchy does not lack the ability to revise a choice, but a model on which to
base it, and each additional node makes this model weaker. The construction that
keeps a single model over all levels is the
[multi-resolution encoding](extensions.md#multi-resolution-encoding).

The hierarchy is therefore not a default, but it is the only construction of this
study that reaches the optimum of Ackley in five variables from more than two
starting points.

:::{note}
The two-level hierarchy was motivated by the statistics of the cut model but does
not improve them: its fine level has $n \times m$ coefficients for the twenty or
so cuts a budget allows, as in the flat case. Only the deep hierarchy improves this
ratio, with $2n$ coefficients per level, and it gives the result above.
:::

### Subdivision of a subset of the variables

Since the number of boxes is the product of the subdivisions, subdividing only the
variables that require it keeps the master small, the other variables remaining
continuous variables of the sub-problem:

```python
subdivision = BoxSubdivision.from_design_space(design_space, 10, ["x_split"])
```

On the test problems, which are multimodal in all variables, this degrades the
results, as shown in Table C.9.

| problem | 5 split, $m=2$ (32 boxes) | 3 split, $m=4$ (64) | 2 split, $m=10$ (100) | 1 split, $m=10$ (10) |
|---------|---------------------------|---------------------|-----------------------|----------------------|
| Rastrigin | $4.98$ · 823 | $9.95$ · 831 | $9.95$ · 1765 | $18.90$ · 557 |
| Styblinski-Tang | $0.00$, 2/3 · 458 | $14.14$, 1/3 · 853 | $28.27$ · 652 | $28.27$ · 466 |
| Partly multimodal | $1.99$ · 540 | $0.00$, 3/3 · 773 | $0.00$, 3/3 · 858 | $3.98$ · 419 |

*Table C.9. Subdivision of a subset of the variables, $n = 5$.*

A variable that is not subdivided keeps all its basins within every box, and the
local solution returns the basin of its starting point. Styblinski-Tang has two
basins per variable, so that leaving three of the five variables undivided leaves
eight basins in every box: a configuration reaching the optimum from two starting
points of three with thirty-two boxes reaches it from none with a hundred.

On an objective whose multimodality is concentrated, the partly multimodal
function (Rastrigin in two variables and a paraboloid in the other three), the
partial subdivision performs better, as shown in Table C.10.

| subdivision | boxes | distance | cost | reached |
|-------------|-------|----------|------|---------|
| 5 split, $m=2$ | 32 | $1.99$ | 540 | 0/3 |
| 3 split, $m=4$ | 64 | $0.00$ | 773 | 3/3 |
| 2 split, $m=10$ | 100 | $0.00$ | 858 | 3/3 |
| 2 split, $m=5$ | 25 | $1.99$ | 620 | 0/3 |
| 2 split, $m=3$ | 9 | $1.99$ | 383 | 0/3 |
| 1 split, $m=10$ | 10 | $3.98$ | 419 | 0/3 |

*Table C.10. Partial subdivision of the partly multimodal function, $n = 5$.*

A coarse subdivision of all variables fails from all starting points, whereas a
fine subdivision of the multimodal variables succeeds from all of them. The
subdivision must separate the basins: the minima of Rastrigin are one unit apart
over a range of ten, so that a fine subdivision of these variables succeeds and
$m=5$ or $m=3$ fail.

The least expensive successful configuration does not subdivide the fewest
variables: dividing three variables into four, $773$ evaluations, is less
expensive than dividing two into ten, $858$, although the latter matches the
multimodality of the problem. Sixty-four boxes over three variables give the
master a smaller model than a hundred over two, $12$ binaries against $20$, and
subdividing the third variable costs nothing since a paraboloid is unimodal in
every box. The choice is therefore governed by the number of binaries rather than
by the number of multimodal variables.

The variables in which the objective is multimodal should thus be subdivided as
finely as their basins require, and the others left to the sub-problem. The
method does not identify these variables by itself.
