<!--
 Copyright 2026 Simone Coniglio

 This work is licensed under the Creative Commons Attribution-ShareAlike 4.0
 International License. To view a copy of this license, visit
 http://creativecommons.org/licenses/by-sa/4.0/ or send a letter to Creative
 Commons, PO Box 1866, Mountain View, CA 94042, USA.
-->

# Response to the second review

Manuscript: "Box-subdivision outer approximation: a bi-level mixed-integer
method for multimodal design optimization", revision 2.

The comments of the reviewers are summarized in italics, followed by the changes
made. Section, table and figure numbers refer to the revised manuscript; those
prefixed with S refer to Online Resource 1.

## Changes common to both reviews

### Organization of the manuscript

The manuscript is organized around three questions stated in the
introduction: whether the master problem selects the boxes better than a random
choice (Q1, Section 4.1), on which problems the method reaches the global
minimum more often than the baselines (Q2, Section 4.2), and whether the swept
convexity removes the calibration of the safeguard (Q3, Section 4.3). The
topology optimization problem follows in Section 4.4, and Section 5 answers the
three questions and lists the limitations. The method section no longer
contains results. The tuning of the master problem, the settings and variants
of the method, the density study, the comparison with the baselines in two and
five dimensions, the stopping of the runs, the small budget, the trend with the
dimension and the per-problem tables are moved to Online Resource 1. The main
text has 27 pages instead of 50.

### Classes of test problems

The four functions of the first submission make the statistics depend on two of
them, the Ackley and Griewank functions, which local searches solve in high
dimension. Six problems were added (Appendix B): the Schwefel, Michalewicz,
Levy and Lunacek functions, and the Rastrigin and Styblinski–Tang functions
rotated by a fixed random orthogonal matrix. The method and the baselines were
run on the ten problems in five, ten and twenty dimensions with a budget of 2500
evaluations (`benchmarks/run_problems.py`). A single SLSQP run from each
starting point identifies the problems that a local search solves, and the
areas are reported for separable and non-separable problems (Tables 3 and 4,
Online Resource 1, Section S10). One run of the Bayesian optimization baseline
in five dimensions, on the rotated Rastrigin function, exceeded two hours and
was counted as a failure.

The method reaches the global minimum more often than every baseline on the
separable problems whose basins the subdivision separates (Rastrigin, Schwefel
and Michalewicz in five dimensions with ten intervals per variable,
Styblinski–Tang in ten dimensions with two), the difference with the baselines
being significant after Holm correction. It has no advantage on the rotated
problems, and the baselines are better on the problems that local searches or
CMA-ES solve (Levy, Ackley and, in ten and twenty dimensions, Griewank). The
abstract and the conclusions state these classes instead of aggregate counts.

## Reviewer 1

### R1.1 Response letter and cantilever campaign

*The first response cites results on the NumPy port that are no longer in the
manuscript.*

In revision 1, the cantilever campaign was replaced, and the first response
letter was not updated accordingly. The earlier campaign mixed two
implementations: the box subdivision and the multistart ran on the GGP package
(82.1 and 83.0), and the classic tunneling and the later runs of the box
subdivision on a NumPy port of `GGP_main.m` (82.8, 82.3 and 82.5). Every method
was run again on the Python implementation of the GGP package, with its preset
`short_cantilever_mna`, the same initial design, the same MMA settings and the
same budget of 56 000 designs, so that the comparison uses a single
implementation. This answers M9(b) of the first round by removing the second
implementation. The results of the earlier campaign are kept in the
documentation of the package, as its earlier campaign, and are no longer cited
in the article. The answers to M8 and M9 are replaced as follows.

- **M8 (boxes explored).** The trust region of radius two restricts every box
  to at most two changed components out of 54, which the text states
  (Section 4.4). The per-box analysis of the port run (one to three components,
  seven changes of incumbent) was not repeated on the new run.
- **M9(a) (repetitions).** Not run. Each run of the method takes 4.5 hours in
  one process. The abstract no longer ranks the methods by their compliance; it
  states that single runs of the three global methods are within 1 % of one
  another (see R1.5).
- **M9(c) (box-constrained solutions).** The polishing without box bounds was
  made on the port and is not repeated on the new run; it is no longer cited.
- **M9(e), (f).** Unchanged: the initialization of the multistart is stated,
  and the mesh sensitivity is listed in limitation (iv).

The answer to M2 of the first round is also corrected: three ablations are
reported in Table 2, the third replacing the slopes by random vectors of the
same norm.

### R1.2 Starting points not independent

*Three of the four initial boxes are shared by all starting points.*

The master problem draws its initial design with the default seed of GEMSEO.
The configuration compared with the baselines was run again from the twenty
starting points with the initial design drawn with the seed of each starting
point (`benchmarks/run_round2.py`). The results are reported in
Online Resource 1, Section S6 and stated in the protocol.

Results (20 starting points, budget and targets of Table S8):

| | Rastrigin | Ackley | Styblinski–Tang | Griewank | area |
|---|---|---|---|---|---|
| 2-D, fixed seed | 20 | 20 | 20 | 0 | 0.85 |
| 2-D, seed of the start | 19 | 20 | 20 | 0 | 0.83 |
| 5-D, fixed seed | 11 | 13 | 18 | 0 | 0.61 |
| 5-D, seed of the start | 18 | 9 | 19 | 0 | 0.54 |

In two dimensions, no difference is significant (area difference −0.02
[−0.04, +0.00]). In five dimensions, no McNemar test is significant after Holm
(raw p = 0.039 for Rastrigin), but the area decreases by 0.07 [0.03, 0.11].
Against the baselines in five dimensions, Rastrigin is still reached
significantly more often than by every baseline (18 against 0), Ackley is now
reached significantly less often than by CMA-ES and IPOP-CMA-ES (9 against 19),
and the area becomes smaller than those of CMA-ES, IPOP-CMA-ES, both DIRECT
variants and tunneling. The reviewer's concern is therefore confirmed: the
five-dimensional results depend on the initial design. This is stated in
Online Resource 1, Section S6 (new paragraph "Initial design seeded by the
starting point"), in
the protocol and in the answer to Q2 of Section 5, which now say that the
tables report the method for one initial design.

### R1.3 Algorithm 1

Algorithm 1 now draws the initial boxes by the Latin hypercube design, solves
the master problems of the probes one after the other with the boxes of the
previous probes excluded, takes the radii from max(Δ/2, 1) to Δ, and climbs the
ladder of the convexity values, with a no-good constraint once it is exhausted,
when a probe proposes a box already solved.

### R1.4 Abstract and conclusions

- **(a) Styblinski–Tang.** "Alone" is removed. The conclusions give the counts:
  nineteen and ten starting points in ten and twenty dimensions, against at most
  two for the baselines.
- **(b) Rastrigin in 10-D.** The conclusions state that the difference is not
  significant after the Holm correction. The abstract no longer mentions it.
- **(c) Ablations.** The conclusions list five, ten and twenty dimensions; the
  abstract says "worse in five to twenty".
- **(d) Rastrigin in 100-D.** The sentence is corrected: the smaller distances
  in one hundred dimensions are not explained by a separation of the basins,
  which two intervals per variable do not provide.
- **(e) Enumeration.** The abstract and Section 4.1 now compare with a random
  enumeration: a quarter to two thirds of its cost.

### R1.5 Cantilever: first sub-problem and single runs

Section 4.4 and Section 5, with its limitation (iv), now state
that the first sub-problem, a restart of MMA at the centre of the box containing
the initial design, reaches C = 82.60, i.e. most of the decrease from 84.03, and
that the 71 other sub-problems decrease the compliance by a further 0.36 %. The
runs were not repeated. The abstract no longer ranks the compliances; it states
that single runs of the method, the multistart approach and tunneling are within
1 % of one another, the first sub-problem providing most of the gain.

### R1.6 CMA-ES on the cantilever

The run is kept, and now described as a check that the evolution strategy, with
the settings of the analytic problems and without tuning, does not apply to this
problem, not as a tuned competitor (Section 4.4 and the conclusions). A
constraint-handling variant with an adapted step size was not run.

### Minor comments

- **R1.7 Replication.** The declarations cite version 0.4.0 of the package and
  the LaTeX comment is removed. The studies added in this revision are in the
  following version, which the declarations say. No archived DOI was created.
- **R1.8 Abstract.** Shortened to 249 words.
- **R1.9 Proposition 1.** S is now defined before the run, as
  max_j sup |∂f/∂x_j| · max(|L_j|, |U_j|), which bounds every slope of
  Eq. (8) without constraints.
- **R1.10 High-dimension configuration.** The caption of Table S13 and
  Online Resource 1, Section S9 state that the five screening starting points
  are among the twenty.
  On the fifteen others, the configuration reaches the Styblinski–Tang optimum
  from thirteen, against six for the Hamming trust region and none for the
  baselines (raw p = 2.4·10⁻⁴, significant after Holm). The areas could not be
  recomputed on the fifteen starting points, since the histories of the 20-D
  baselines were not kept.
- **R1.11 Solvers.** Online Resource 1, Section S9 states that the box returned
  at the node limit
  is feasible but not necessarily optimal for the master problem, so that the
  100-D method differs from the others, that the number of solves stopped at the
  limit was not recorded, and that the coefficient threshold was checked on one
  master problem only.
- **R1.12 Time of the master problem.** Not recorded on the cantilever. The text
  gives the total time of the run, 4.5 hours in one process for 56 000 analyses
  and the master problems, and states that the parallel times exclude the master
  problems; limitation (iv) lists it.
- **R1.13 Aborted runs.** The caption of Table S12 states that the ten runs
  aborted by CBC count as failures, and that in Table S13 they were made again
  with SCIP.
- **R1.14 Illustrated starting point.** Seed 12, used in revision 1, is not one
  of the twenty starting points, contrary to the text. Fig. 6 is now drawn for
  the first of the twenty, seed 11, chosen by this rule, and its description is
  rewritten: the box of the global optimum is selected by the second probe at
  the second iteration, as the sixth box solved.

## Reviewer 2

### R2.1 Local search over the boxes

The ablation "random box in the trust region" is a stochastic local search over
the boxes: the incumbent is the best box found, each iteration draws boxes
within Hamming distance one or two of it, and an improving box becomes the
incumbent. Since it provides no lower bound, its runs stop on the stall, on
repeated values or on the budget, never on the lower bound. Section 4.1 now says
so. It differs from basin hopping by its acceptance rule and by the exclusion of
the boxes already solved; a basin hopping with a Metropolis acceptance was not
run.

### R2.2 Swept convexity on problems not used for its tuning

The Rastrigin function multiplied by 10⁻³ and by 10³ was solved by the swept
configuration and by the calibrated margin δ = 100, from the twenty starting
points in two and five dimensions (Section 4.3).

Results (number of starting points reaching the optimum, out of 20):

| | ×10⁻³ | ×1 | ×10³ |
|---|---|---|---|
| 2-D, swept | 20 | 20 | 20 |
| 2-D, δ = 100 | 20 | 19 | 2 |
| 5-D, swept | 13 | 11 | 15 |
| 5-D, δ = 100 | 10 | 15 | 0 |

The swept configuration is not degraded by either factor, whereas the
calibrated margin fails when it falls far below the range of the function. The
results of the swept configuration are not identical across factors because the
tolerance of the lower-bound criterion and the least-squares repair are not
scale invariant; this is stated in Section 4.3 and in Section 5.

### R2.3 Density bound

The contribution now reads "a heuristic argument ... with an empirical
illustration of both bounds on the Rastrigin and Styblinski–Tang functions in
five dimensions", and Online Resource 1, Section S5 states that these two
functions are the only
evidence for the bounds.

### Minor comments

- **R2.4** The sentence now reads "as long as at most Σ(m_j − 1) boxes have been
  solved".
- **R2.5** "It" is replaced by "The headroom factor", with a reference to the
  scaled functions.
- **R2.6** The caption of Table S6 explains the dash: two subdivisions per
  variable give four boxes in two dimensions, all solved by the initial design.
- **R2.7** The filled contours of Fig. S2 are rasterized and the figures are
  saved at 300 dpi: the file takes 0.2 MB instead of 11.6 MB.
- **R2.8** Online Resource 1, Section S7 now gives the count: in five
  dimensions, nineteen runs
  on the Rastrigin function end on the lower bound, and at least eight of them
  without having reached the optimum.
- **R2.9** No change.
