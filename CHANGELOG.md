<!--
Copyright 2026 Simone Coniglio

This work is licensed under the Creative Commons Attribution-ShareAlike 4.0
International License. To view a copy of this license, visit
http://creativecommons.org/licenses/by-sa/4.0/ or send a letter to Creative
Commons, PO Box 1866, Mountain View, CA 94042, USA.
-->

<!--
Changelog titles are:
- Added: for new features.
- Changed: for changes in existing functionality.
- Deprecated: for soon-to-be removed features.
- Removed: for now removed features.
- Fixed: for any bug fixes.
- Security: in case of vulnerabilities.
-->

# Changelog

All notable changes of this project will be documented here.

The format is based on
[Keep a Changelog](https://keepachangelog.com/en/1.0.0)
and this project adheres to
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## 2.0.0 (2027-01-01)

Two masters are added, and the default one changes.

- The outer approximation with **fitted cuts**,
  `BoxSubdivisionSettings(adaptive_correction="fitted")`: the coefficients of the
  cuts come from models fitted to every value and gradient computed in the
  sub-problems, instead of the post-optimal sensitivities. It is the new default.
- The **surrogate** of the values of the boxes, `SurrogateBoxSubdivisionSettings`.

The outer approximation of version 1.1.0 remains available. With its default
correction, it was not better than a random choice of the boxes within the trust
region on any of twelve functions in ten and twenty dimensions, so that it is no
longer the default. A scenario given no settings therefore does not return the
results of version 1.1.0; `settings=BoxSubdivisionSettings()` selects the previous
default. See "Selection of the master" in the usage page for the choice between
them.

### Added

- `adaptive_correction="fitted"`: the slopes of the cuts of the outer approximation
  come from models fitted to every value and gradient computed in the
  sub-problems, and descents without the bounds of a box refine the best results,
  with the constraints of the sub-problems. The convexity margin and the trust
  region are not used. It supports the constraints declared with
  `main_level=True`, but neither several levels, nor the constraint formulation,
  nor weights, nor the mechanism `"convexification"`, which are refused.
- `SurrogateBoxSubdivisionSettings`: the master minimizes a Gaussian process
  fitted to the values of the boxes over their interval indices. It needs neither
  a convexity margin nor a trust region, and uses no random number.
- `BoxSubdivisionScenario.get_best_design`, the best design in the variables of
  the original problem, to start a final local optimization.
- The comparison of the masters with solvers of the literature, of the numbers of
  intervals and of the corrections of the cuts: protocols, runs and reports in
  `benchmarks/shards/masters`, `benchmarks/shards/surrogate` and
  `benchmarks/shards/shifted`, and `benchmarks/shards/masters/paper_tables.py`,
  which writes the tables of the paper.
- `docs/video_short.py`, a square video of the method in under three minutes,
  with captions, for social networks.
- The ablations of the master problem with ten intervals per variable in ten
  and twenty dimensions (`benchmarks/run_ablations_density_10.py`), and the
  table of the ablations of the paper with the median distances to the optimum
  (`benchmarks/ablation_table.py`).

### Changed

- The outer approximation with fitted cuts is the master of a
  `BoxSubdivisionScenario` given no settings. By default, the classic outer
  approximation is used with several levels or with weights, and the surrogate with
  the constraint formulation, unless a constraint is declared with
  `main_level=True`.
- `sub_problem_max_iter` is 6 by default with the fitted cuts, which was better than
  40 on the 32 problems of the comparison. It remains 40 with the other
  corrections.
- The documentation presents the three masters, how to select each of them and when
  to choose which, and gives the results of the surrogate and of the outer
  approximation of version 1.x separately.
- `read_solved_boxes` raises an error where the sensitivities of the boxes were
  not computed, instead of returning no box.

### Fixed

- The runs of the outer approximation no longer stop where the last boxes solved
  have close values, a criterion of the driver meant for continuous optimization.
  A run with unchanged settings may therefore solve more boxes than with version
  1.1.0; `master_algo_settings={"stop_crit_n_x": 3}` restores the criterion. The
  published results of version 1.x were obtained with it.
- With several levels, `BoxSubdivisionScenario` starts from the box of the
  initial design, as with the flat encoding. It started from the box at the
  center of the design space whatever the initial design, so that the runs of
  the variant `multi_resolution` of the benchmarks did not start from the point
  of their seed; their results are to be computed again.
- With several levels, the variables that are not subdivided are kept in the
  design space of the sub-problems, as with the flat encoding. They were
  dropped, and so left at the default values of the disciplines.
- The narrated video: each figure appears as the sentence on it starts, the
  points of the Gaussian process stay where they are between iterations, the
  markers of the bounds of the outer approximation stay on their boxes and the
  box indicated is the one solved next, and the extensions are presented as
  directions for future work.
- The animation of the cantilever run: the boxes of a round, read from the
  cache of a serial run, advance together, as the probes of a parallel run,
  instead of one after the other.

## 1.1.0 (2026-12-21)

Three additional baselines from the literature review---DIRMIN, TuRBO-1 and
gradient-enhanced EGO (SMT GEKPLS-EGO)---have been implemented, benchmarked
across the twenty paired starting points on the ten analytic problems, and
analysed against the published targets of `round4.json`.

### Added

- `benchmarks/additional_baselines.py` and runners `dirmin`, `dirmin_paired`,
  `turbo` and `gekpls` in `benchmarks/baselines.py`:
  - **DIRMIN** (Liuzzi, Lucidi and Piccialli, 2010), coupling DIRECT
    hyper-rectangle partitioning with SLSQP local minimizations, plus the
    paired-start diagnostic variant `dirmin_paired` (skipping local search at
    the domain centre) to isolate centre-point bias.
  - **TuRBO-1** (Eriksson et al., 2019), trust-region Bayesian optimization with
    restarts (`botorch`/`gpytorch`), run for $2500$ evaluations in five, ten and
    twenty dimensions.
  - **GEKPLS-EGO** (Bouhlel et al., 2019; Saves et al., 2024), gradient-enhanced
    Bayesian optimization using SMT's `GEKPLS` surrogate with scalar outputs and
    analytic derivatives ($200$ equivalent adjoint evaluations in five and ten
    dimensions).
- `benchmarks/run_additional_baselines.py`: resumable parallel runner writing
  compact JSONL shards to `benchmarks/shards/problems/` (110 new shard files)
  and producing `docs/_static/additional_baselines.json` with exact paired
  McNemar/Holm tests, paired bootstrap data-profile area intervals and the
  DIRMIN domain-centre sensitivity diagnostic (shifted bounds and mirrored
  Lunacek bounds).
- `benchmarks/test_additional_baselines.py`: unit tests verifying budget
  enforcement and numerical validity for all added baselines.
- Optional dependency group `benchmark-extra` (`botorch`, `smt`) in
  `pyproject.toml`.

### Removed

- The manuscript, moved to its own repository,
  [gemseo-box-subdivision-paper](https://github.com/SimoneConiglio/gemseo-box-subdivision-paper),
  with its history. The scripts of `REPLICATION.md` still write its tables and
  figures to `paper/`, where it can be cloned.
- The material of the talk, moved to its own repository,
  [gemseo-box-subdivision-talk](https://github.com/SimoneConiglio/gemseo-box-subdivision-talk),
  with its history; `docs/video.py`, the source of the video, stays here.

## 1.0.0 (2026-12-18)

The cuts of the adaptive repair no longer pass above a visited box: they are
corrected by the least multiple of their box that satisfies every condition,
and the trust region of the master waits six iterations without improvement
before shrinking. Every result of the paper was obtained again with these
corrections, on ten problems in up to twenty dimensions and on the short
cantilever, and the documentation, the video and the talk report them.

### Added

- The material of a talk in `talk/`: a 14-slide deck, the method on a single
  slide as HTML and PowerPoint, and the narrated video; `docs/video.py`, the
  Manim source of the video and of the animations.
- The setting `adaptive_correction` of `BoxSubdivisionSettings`: the cuts of
  the adaptive repair missing a visited box by the margin are corrected either
  by the least multiple of their box that satisfies every condition
  (`"hamming"`, the default), which lowers the cut in proportion to the number
  of components changed and never raises it, or by the least-squares equalities
  of the master imposed on a selection of the visited boxes, the most violated
  first (`"selection"`), with a least-distance problem solved by non-negative
  least squares where they cannot all be met.
- The settings `stall_before_shrink` and `stall_before_stop` of
  `BoxSubdivisionSettings`, passed to the master as
  `step_decreasing_activation` and `upper_bound_stall`: the iterations without
  improvement after which the trust region shrinks, six by default, and after
  which the run stops, twenty by default.
- A warning when HiGHS stops a master problem at its time limit, with or
  without a solution.
- `benchmarks/compare_corrections.py` and the step `corrections` of
  `reproduce/analytic.sh`: the two corrections with stalls of three and ten,
  six and twenty, and ten and thirty iterations, in two, five and ten
  dimensions. Summaries in `docs/_static/corrections.json`.
- `benchmarks.variants.MASTER_TIME_LIMIT`: the master problems of the
  configurations solved by HiGHS are limited to ten minutes per solve in
  addition to 1000 nodes, the node limit bounding no time spent at the root.
- The summaries of the dimension studies in 10, 20 and 100 dimensions also
  without the Griewank function (`without_easy`).
- The table of the median wall-clock time of each method, from the times
  recorded by every run.
- `benchmarks/run_round2.py`: the configuration compared with the baselines,
  its initial boxes drawn with the seed of the starting point (`seeded`), since
  the master draws them with the default seed of GEMSEO so that every starting
  point shares all but one; and the Rastrigin function multiplied by $10^{-3}$
  and $10^3$ (`rastrigin_milli`, `rastrigin_kilo`), solved by the swept and the
  calibrated convexity. Summaries in `docs/_static/round2.json`.
- `benchmarks/run_problems.py`: the configuration and the baselines on ten
  problems in five, ten and twenty dimensions, of which six are new in
  `benchmarks/problems.py`: the Schwefel, Michalewicz, Levy and Lunacek
  functions, and the Rastrigin and Styblinski-Tang functions rotated by a fixed
  random orthogonal matrix. The runs are grouped into separable and
  non-separable problems, and into problems that a single local run solves or
  not; a run exceeding two hours is recorded as aborted. Summaries in
  `docs/_static/problems.json`.
- The baseline `local`, a single SLSQP run from the starting point, used to
  identify the problems that a local solver solves.
- `benchmarks/test_problems.py`: the gradients, minima and rotations of the new
  problems.
- `benchmarks/run_round3.py`: the configuration restarted from random points
  until its budget is spent (`restarted`), its initial boxes seeded by the
  starting point on the added problems, and the four first problems with bounds
  shifted so that their minimizer lies neither near a face nor near the centre
  of its box (`*_shifted`). Summaries in `docs/_static/round3.json`.

### Changed

- The trust region of the master shrinks after six iterations without
  improvement instead of three, and the run stops after twenty instead of ten.
- Every result of the paper was obtained again with the corrected cuts of the
  adaptive repair (`adaptive_correction = "hamming"`) and the stalls of six and
  twenty iterations.
- The bounds of the Michalewicz, Levy and Lunacek functions and of the rotated
  functions place every component of their minimizer between 15 and 35 % or
  between 65 and 85 % of its interval with two and ten subdivisions; the
  components of the Michalewicz minimizer stay at least 2.8 % of an interval
  from a face. The Michalewicz minimizer had a component on a face, and the
  Lunacek one lay near the centre of its box.
- The manuscript is organized around three questions, with the detail of the
  settings, variants and per-problem results moved to an online resource
  (`paper/supplement.tex`).
- The figure of the exploration of the method is drawn for the first of the
  twenty starting points, seed 11, instead of seed 12, which is not one of them.
- The figures of the manuscript are saved at 300 dpi, and the filled contours
  of the test problems are rasterized: the figure took 11.6 MB.
- The benchmarks draw the initial boxes of every configuration of the method
  with the seed of the starting point, instead of the default seed of GEMSEO.
- The chapter of the results of the documentation opens with the results of
  the paper; the studies of version 0.4.0 follow as earlier studies, and the
  annexes give the current values of the tables rerun for the paper.
- The animation of the cantilever is drawn from the run of the paper.
- The package is declared stable.

### Fixed

- The initial design of the master keeps its distinct boxes where the
  mixed-integer problem replacing a repeated box has no solution, instead of
  failing.
- The master solved by CBC through OR-Tools gives each variable the type of its
  design space: the epigraph variable was integer once the best value was a
  whole number, such as the minimum 0 of the Rastrigin and Griewank functions,
  which rounded the lower bound of the master up. The coefficients negligible
  beside the largest of their row are dropped, CBC aborting the process on
  them.
- The cuts of the adaptive repair no longer pass above a visited box: the
  least-squares correction of the master leaves some inequalities violated when
  there are more visited boxes than binaries.
- `benchmarks/configurations_by_dimension.py` reads the compact histories of the
  runs in two and five dimensions.
- `.gitattributes` marks the compressed and binary files as binary, so that the
  normalization of the line endings no longer corrupts them.

## 0.4.0 (2026-12-08)

The master of the swept construction can be solved by HiGHS with a time or node
limit, its probes laid out in a triangular design, and its trust region measured
by the Euclidean distance between box centres rather than by the Hamming one.
The benchmarks gain the runs, the statistics and the scripts behind the paper,
which `REPLICATION.md` explains how to reproduce.

### Added

- The settings `master_milp_solver`, `master_time_limit` and `master_node_limit`
  of `SweptBoxSubdivisionSettings`: the mixed-integer problems of the master can
  be solved by HiGHS through SciPy rather than by CBC, with a time limit or, with
  HiGHS, a node limit, the best box found being taken at the limit.
- The settings `probe_design`, `radius_span` and `headroom` of
  `SweptBoxSubdivisionSettings`: the `"triangular"` design probes radius $i$ of
  $m$, from the tightest, at rungs $0$ to $i$ of the ladder, with $m(m+1)/2$
  probes, over radii spread by `radius_span`; `headroom` sets the factor lifting
  the observed spread of the objective to the top of the ladder. The radii are
  distinct integers wherever the interval they span holds enough of them, so
  that no two probes bound the same boxes at the same rung. The three settings
  are refused where the master sweeps the convexity itself, which would ignore
  them. The screening runs of `benchmarks/run_screening.py` committed in
  `benchmarks/shards/screen-*` predate the integer radii.
- The settings `trust_region_metric`, `trust_region_anchor` and
  `trust_region_schedule`: a Euclidean trust region of the master, the squared
  distance between box centres being linear in the one-hot variables, with a
  fixed radius or a diameter schedule whose probes span $R/(2\sqrt{n})$ to $R$,
  around the incumbent or as a union of balls around the evaluated boxes. The
  master has no such option, so it is supplied around its solves, after
  checking the signatures of the private methods it patches; it is not
  reentrant, and `gemseo-bilevel-outer-approximation` is pinned below 0.2. The
  Hamming metric remains the default. Under the Euclidean metric the triangular
  design spreads its radii as the region spreads the probes, real rather than
  integer, and the diameter schedule keeps them.

- `benchmarks/run_review.py`: ablations of the master problem, a random choice
  of the boxes within the trust region (`random_box`) and cut slopes set to zero
  before the repair (`zero_slopes`), and baselines spending their budget, DIRECT
  without local bias (`direct_global`) and IPOP-CMA-ES (`ipop_cmaes`), compared
  with the configuration from the twenty starting points; summaries in
  `docs/_static/review.json`.
- Variants of five variables at ten subdivisions per variable: the calibrated
  margin, eight and sixteen probes and the ladder up to 30
  (`density_10_margin_100`, `density_10_probes_8`, `density_10_probes_16`,
  `density_10_ceiling_30`), profiled against the published targets.
- `benchmarks/cantilever/polish.py`: MMA without the box bounds from the best
  design of a cantilever run, with the number of subdivided variables on a face
  of their box.
- `benchmarks/exploration_path.py`: the exploration of the swept method on the
  Rastrigin function in two dimensions, drawn from the master problems recorded
  during one run: the initial boxes and their values, the prediction of the
  outer approximation in the trust region of each probe of the second iteration
  with the box it selects, and the boxes solved during the run. It replaces
  Fig. 9 of the paper.
- `benchmarks/cantilever/port_box_subdivision.py`: the box subdivision on the
  short cantilever of a NumPy port of `GGP_main.m`, with the probes solved over
  several processes and every evaluation logged, so that runs with different
  numbers of probes are compared at the same number of designs evaluated. It
  belongs to the earlier campaign of the benchmark page; the runs of the paper
  are those of `benchmarks/cantilever/ggp_study.py`, below.
- `benchmarks/paper_tables.py`: every other table of the paper, from the
  enumeration of the boxes to the effect of the budget, run again from the
  twenty starting points of the comparison with the baselines, with the same
  tolerance on the success; the summaries are in `docs/_static/paper_tables.json`,
  from which the paper, Tables 1, 3, 4 and 5 of the benchmark page, Tables C.1,
  C.2b, C.3, C.5b and C.6 of annex C, Tables D.1 to D.4, D.6, D.11 and D.12 of
  annex D, and the figures of the density, the encodings and the hierarchies are
  drawn. Claims which no longer hold from twenty starting points were corrected,
  among them the failure of the swept convexity on Rastrigin in five dimensions
  (eleven starting points against fifteen for the calibrated margin, not
  significant), the benefit of the multi-resolution encoding on
  Styblinski-Tang, and the failure of ten subdivisions on Styblinski-Tang. The
  remaining tables of the annexes are labelled as coming from the earlier study.
- `benchmarks/run_statistics.py` and `benchmarks/statistics.py`: the comparison
  with the baselines from twenty starting points per problem, with the exact
  McNemar test on the success, the Wilcoxon signed-rank test on the final
  distance, both corrected by Holm, and a paired bootstrap interval on the area
  under the data profile; the per-run results are in
  `docs/_static/statistics.json`, and Tables 6 to 8 of the benchmark page and
  the data profiles of the baselines are drawn from them.
- `python -m benchmarks.run_statistics --variants` runs every variant from the
  same twenty starting points, `benchmarks.statistics` compares each with the
  configuration and names those clearly better, and
  `benchmarks/confirm_challenger.py` reruns a selected one on twenty new
  starting points; the variants table of the paper and Table 2 of the benchmark
  page, and Figure 1, are drawn from these runs. Sixteen probes are confirmed
  better on the area in two variables, not on the success, and the
  configuration with four probes is kept.
- `benchmarks/small_budget_statistics.py`: the comparison at $500$ evaluations
  from the twenty starting points with the paired tests, written to
  `docs/_static/small_budget.json`; `data_profiles.collect` takes a budget for
  every method. Table 9 of the benchmark page and the table of the paper are
  drawn from it.
- `benchmarks/tunneling.py`, the classic tunneling method of Levy and Montalvo
  (1985) as a baseline, with SLSQP in both phases, analytic gradients of the
  tunneling function charged to the same budgeted counter, and settings fixed
  across problems; `benchmarks/run_tunneling.py` runs it under the protocols of
  Tables 6 to 8 and profiles it against the published targets, which it leaves
  unchanged. The variant of Zhang and Norato (2018) is not implemented, its
  formulation not having been verified from an accessible source.
- `benchmarks/cantilever/classic_tunneling.py`, the classic constrained
  tunneling method on the GGP short cantilever, MMA with the preset's settings
  in both phases, four tunneling searches in parallel, at the budget of the box
  subdivision, resumable from its logs. On the preset `short_cantilever_mna` in
  the GGP environment it reaches C = 82.92 after 39 877 of 56 000 designs, the
  row of Table 10 of the benchmark page and of the paper; the earlier run on a
  NumPy port of `GGP_main.m`, C = 82.8, is kept in Table 11 with its figure and
  data in `docs/_static/cantilever_tunneling.json`. The settings recalled from
  Levy and Montalvo (1985) rather than read from the article are marked as
  such in both drivers and in annex B.
- `benchmarks/sweep_termination.py`, which records why a swept run of the master
  stops, and the explanation of the early termination of the swept Rastrigin
  runs of Table D.12 in annex D.
- `docs/figures.py` draws the manuscript's data profiles, tunneling included.
- `benchmarks/euclidean_trust_region.py` and Tables C.11 to C.20 of annex C,
  which compare the Euclidean trust region with the Hamming one.
- `benchmarks/cantilever/ggp_study.py`, the comparison on the short cantilever
  of the GGP package with its preset `short_cantilever_mna`,
  `benchmarks/cantilever/parallel_time.py`, the time of these runs against the
  number of local solves run at once, and
  `benchmarks/cantilever/cantilever_figure.py`, the figure of the designs. One
  run per method at 56 000 designs: box subdivision with ten intervals
  C = 82.30, multistart 82.38, classic tunneling 82.92, MMA 84.03, box
  subdivision with two intervals and the Euclidean trust region 97.18, CMA-ES
  and IPOP-CMA-ES 525.07; Table 10 of the benchmark page.
- `REPLICATION.md` and `reproduce/`: the environments and the scripts that
  reproduce every table and figure of the paper.
- `paper/`: the manuscript, with its tables and figures, left out of the source
  distribution.

### Fixed

- The solves of HiGHS through SciPy drop the coefficients of a cut negligible
  beside the largest of its row, on which HiGHS could stall, receive the time
  limit of the master, and accept a solve stopped at the node limit.
- The least squares of the adaptive convexification fall back to the plain SVD
  driver of LAPACK where the divide-and-conquer one fails to converge.
- Both corrections patch functions shared with every user of SciPy and of the
  master, so they apply only while `BoxSubdivisionScenario` executes, not from
  the import of the package; a script driving the master directly enters
  `gemseo_box_subdivision._master_fixes.master_fixes()` itself. The benchmarks
  install them for their whole process.

- The fan-out invariance test of `benchmarks/test_basin_spacing.py` is skipped
  when the installed master lacks merge request 139 of
  `gemseo-bilevel-outer-approximation`, which it requires.

## 0.3.0 (2026-10-03)

### Added

- `benchmarks/basin_spacing.py`, which **proposes the number of subdivisions
  per variable** instead of requiring it declared. The density was the one
  setting with no default and no way for a caller to choose it well. The
  estimand is not a wavelength, which a general objective does not have per
  direction, but the expected number of minima along an axial line, which is
  exactly what the subdivision has to separate: jittered scans per component,
  minima kept by **topographic prominence** so a ripple riding a bowl is not a
  basin of its own, and a ladder of scan rates whose **failure to converge is
  information** rather than an error — on these problems it is the signal that
  routes a landscape to a hierarchy instead of a flat subdivision. The
  abscissae are drawn at random because an even scan resonates with a regular
  landscape: a uniform ladder reports a single basin for Ackley, twice running,
  which any stopping rule reads as convergence.

- A `constraint` for that estimator, because scanning the objective is an
  assumption about **where the multimodality lives**. Where the basins are cut
  by non-convex constraints — a feasible set in pieces, or a minimum pinned
  wherever the active set changes — a scan of the objective sees none of them
  and does not report that it has not: a mass, monotone along every line, under
  a limit feasible on six intervals per axis, returned one subdivision per
  component with the ladder marked converged. Given a constraint, what is
  counted is the minima of the objective **restricted to the feasible set**,
  which along a line decomposes into its feasible intervals, so a disconnected
  feasible set and an active-set corner are counted by the same rule. An
  infeasible line raises `NoFeasibleScanError` rather than counting as one
  basin, that being the confident wrong answer the change exists to remove.

- `BoxSubdivisionScenario.scenario_adapter_cls`, the adapter running the
  sub-problem of a box, which is where its **starting point** is decided. The
  center of a box was the policy of every construction and the only one the
  normalized formulation could express; it is still the default, and it now
  assumes something a caller may need to deny. A problem whose disciplines
  reject the center of a box — an unanalysable geometry, a simulation that does
  not converge there — returns that center unchanged from its local solver, and
  the master then cuts on a value nothing computed. Supplying an adapter lets
  the caller restore a startable point inside the box first. Applying the method
  to the EX-link engine, whose design box is 94 % unanalysable, is what asked
  for it.

- A constraint whose **name** differs from the discipline output it is built
  from is now refused by `add_constraint`, where it is written, instead of
  raising `KeyError` the first time the master linearizes the sub-problem
  adapter — several iterations into a run, which a short one never reaches.
  Three ordinary ways of writing a constraint rename it: `constraint_name=`,
  which is how a band is written as two inequalities on one output;
  `positive=True`, which GEMSEO names `-g`; and a non-zero `value`, which it
  names `[g-0.5]`. The message names the limitation and the way around it, a
  `LinearCombination` giving each side its own discipline output.

- `find_renamed_constraints`, `check_constraint_names` and
  `guard_renamed_constraints`, which read and enforce that rule, for a
  composition built by hand rather than through `BoxSubdivisionScenario`.

- `read_margin_report` and `MarginReport`, which say what the convexity margin
  was doing over a finished run: how many boxes were solved, how many of them
  were cut on *feasibility* rather than admitted, the best feasible value, and
  the spread of the objective over **every box solved**, which is the scale the
  margin has to be calibrated in and the one the sweep reads. A run that
  admitted no box at all now **logs a warning**, being otherwise
  indistinguishable from a run the margin governed well: what rejects a box is
  the `is_feasible` gate, so no value of the margin would have admitted one.

- `keep_couplings_internal` and `keep_every_mda_couplings_internal`, which do
  that to an MDA, for a composition built without the scenario.

- An animation of a run in two dimensions, on the landing page and in the
  methodology: the master choosing boxes of Rastrigin one after the other, the
  local solver descending in each, and the best value against the evaluations
  spent. `python docs/figures.py solve` writes it, and naming figures on that
  command line now writes only those.

- `benchmarks/data_profiles.py`, the **data profiles** of every method, which
  finally puts the `gemseo-benchmark` dependency of the `benchmark` group to
  use: the targets come from its `TargetsGenerator` over the pooled histories,
  the profiles from its `DataProfile`. The tables report where a method ends;
  the profiles report how fast it gets there. The benchmark `Counter` records
  the best value after each call, and a `Result` carries it as `history`, one
  entry per equivalent evaluation.

- `benchmarks/variants.py`, the **variants of the method** behind the interface
  of the baselines, each changing one thing from the swept configuration: the
  probes, the top of the convexity ladder, the density fixed or proposed by the
  basin count, the multi-resolution encoding and the deep hierarchy. The data
  profiles now run them beside the baselines on one set of targets, at $500$
  evaluations per variable, and cache every finished run so an interrupted
  study resumes. `run_swept_box_subdivision` takes the probes, the top of the
  ladder and the levels of the encoding.

- `benchmarks/cantilever/`: drivers for the short cantilever of the GGP
  package (108 variables, volume constraint, adjoint gradients) with the
  preset `short_cantilever_mna`, which reproduces `GGP_main.m` with the Moving
  Node Approach. `trivial_start.py` runs the box subdivision, with
  `--processes` to solve the probes in parallel (requires merge request 139 of
  gemseo-bilevel-outer-approximation) and `--record` to store every finite
  element solution; `parallel_multistart.py` runs a multistart of MMA over
  several processes; `cantilever_parallel_gif.py` animates a recorded run;
  `global_baselines.py` runs DIRECT, CMA-ES, EGO, GE-SBO and EGO on SMT's
  GEKPLS. The results page reports MMA, the multistart and the box
  subdivision with nine probes.

### Changed

- The results page profiles the variants **before** comparing with the
  baselines, and the comparison keeps only the best variant of each dimension:
  sixteen probes in two variables, ten subdivisions per variable in five. Its
  table and figure are rebuilt from the runs of the profiles, five starting
  points instead of three.

### Fixed

- The constraint formulation no longer fails when only some of the variables
  are subdivided: the adapter starting a sub-problem inside its box sets the
  starting point of the subdivided variables one at a time, instead of handing
  the design space a current value covering part of its variables, which it
  rejects. The variables that are not subdivided keep the value they have.

- The `markdownlint` pre-commit hook checked nothing at all. Its `--disable`
  takes a list of rules, so it consumed the file names `pre-commit` appends;
  `markdownlint` then printed its usage and exited 0, and the hook reported
  passing. The rule it disables moves into `.markdownlint.yml`, leaving nothing
  variadic on the command line.

- A table of *Using the method* dropped part of a row when rendered. It writes
  an absolute value with bars, and Markdown reads those as cell delimiters —
  five cells against a header of three — so everything after them was missing
  from the published page. Written `\vert` the row is three cells again.

- The table proposing the density no longer passes for its whole cost: the
  scans deciding the density were never counted, and they cost more than the
  runs they configure, about $6100$ evaluations on Rastrigin in five variables
  against $2103$. The page says so, and the profiles charge them.

### Documentation

- *Estimating the density instead of supplying it*, reporting the estimator
  above and four findings about configuring the method that it turned up: the
  convexity margin is **absolute, in the units of the objective**, and the
  calibrated hundred is 690 % of the range Ackley spans and 2045 % of
  Griewank's, which are exactly the two problems that never reach the optimum,
  so it was the margin losing Ackley and not the density; the patience of the
  master has to move with the trust region, holding the region open at its
  floor while leaving the stall count at ten costing Rastrigin its result; the
  number of trust-region probes is **not monotone**, four working, six not and
  ten working everywhere, on both encodings; and `number_of_processes` buys
  nothing here, the work being identical at one, two and four processes for a
  speed-up between 0.74 and 1.00, since the fan-out covers about a tenth of a
  run while roughly three quarters of it is the master's own MILP. One earlier
  reading is retracted in place rather than dropped.

- What the estimator does **not** reach, stress-constrained sizing and topology
  being the case that asks: a raw density field is neither something this
  method subdivides nor affordable to scan; a stress-feasible region is rarely
  a slab normal to a design variable, and an axial scan across a diagonal
  boundary overcounts or threads it; and a singular optimum lies in a
  degenerate part of the feasible set that carries no volume, so no sampling of
  feasibility will land on it.

- *Where the density comes from*, in the methodology: the estimand is the
  expected number of minima along an axial line rather than a wavelength, which
  a general objective does not have per direction; why a space-filling design
  cannot replace the line scans, its average being the ANOVA main effect, which
  neither Griewank's multimodality nor Ackley's survives; why the abscissae are
  drawn at random, an even scan resonating with a regular landscape and
  reporting a single basin for Ackley twice running; and why the one-sided error
  is kept rather than hidden, a ladder that does not settle being the signal
  that per-basin boxing is the wrong target.

- *Proposing it rather than sweeping it*, in the results, where the density had
  been described as the first thing to sweep on a new problem. On every problem
  whose ladder settled the proposal picks the better of the two fixed densities
  compared there, and beats both on the one with unimodal components to leave
  alone. The annex on tuning now says the first knob can be read off the
  landscape instead of turned.

- The conclusion no longer lists estimating the density among the directions the
  work could take, that being done, and lists instead what is left of it: the
  basins a **constraint** cuts, with the three things standing between the
  constraint-aware count and a stress-constrained problem, only the first of
  which is a matter of effort.

- Where each fault found in the master while profiling these runs went, as
  issues 7 to 11 of `gemseo-bilevel-outer-approximation`. Which master is
  installed is not cosmetic: the benchmark asserts that a run's outcome is
  identical at one process and at four, which is false without the first of
  them.

- *What the margin reaches, and what it does not*, with the repair written out:
  the margin is subtracted from differences of objective value over the whole
  history the master is given, which is the feasible and the infeasible boxes
  **together**, so an infeasible box's objective cut is guarded like any other
  and the scale to calibrate against is the spread over every box solved. What
  the margin does not reach is the `is_feasible` gate, an *equality* constraint
  the master repairs with a margin of zero — the master passes `min_dfk` to its
  inequality-constraint cuts only — so no value of it will admit a box the gate
  rejects. The section points at the sweep, which reads that same scale off the
  run and asks for no number at all.
- The tuning guidance now says that "erring high costs sub-problems rather than
  quality" is measured on the unconstrained benchmarks, and that the range to
  scale the margin to is the range over **every box solved**, which a penalised
  branch can make far wider than the design space suggests.
- A warning against counting feasible points in the database of the
  *sub-problem*: under the normalized formulation every box writes to the same
  keys, the centre of every box being `0.5`, so a later box overwrites an
  earlier one and that database reports the last box solved rather than the run.

- An MDA can now be a discipline of a `BoxSubdivisionScenario` once a
  constraint is attached. The disciplines are collapsed into one chain, which
  treats the couplings of an MDA as inputs of the chain, so the adapter asked
  the MDA for derivatives with respect to its own couplings as soon as there
  was a constraint to differentiate, and the Jacobian assembly refused with
  `Variable y2 is both a coupling and a design variable`. Inside a chain those
  couplings are internal, and the derivative that is no longer asked for is
  zero: a coupling enters an MDA as an initial guess and leaves it converged,
  and a converged fixed point does not depend on where the iteration started.

- *Coupled problems: the disciplines are chained*, saying that the disciplines
  are chained and that a coupled problem therefore needs its MDA built
  explicitly — a reader handing the scenario five coupled disciplines otherwise
  gets a feed-forward evaluation and no warning.

## 0.2.0 (2026-09-19)

The settings, in two entry points: the general construction, which names the
master and the solver running inside a box, and the swept one, which asks the
master to sweep the convexity rather than asking its user for a margin in the
units of an objective they have not measured. What each entry point holds is
what applies to it, every setting is given by name, and a setting of an outer
approximation no longer reaches a master that has none.

Measured against the baselines, the swept construction — nothing tuned, no
convexity value supplied — reaches the same distance to the optimum as the
calibrated one on every problem of the benchmark, and reaches it from more
starting points on two of them. The numbers this release reports are therefore
the ones a user gets without first tuning the method to the problem they are
about to solve.

### Added

- The algorithm of each of the two levels is a setting, with its own settings:
  `BoxSubdivisionSettings.master_algo_name` and `master_algo_settings` for the
  master, `sub_problem_algo_name` and `sub_problem_algo_settings` for the solver
  running inside a box. The defaults are the pair every reported result was
  measured with, the outer-approximation master over SLSQP, so a sub-problem is
  no longer solved by SLSQP with nothing but its iteration count to configure it.
  A derivative-free solver of the sub-problem is now a setting rather than a fork
  of the scenario; nothing here measures one, and what the method needs of a
  sub-problem solver is a local optimum of its box, the cut of that box being
  built at the point it returns.
- Both names are checked against what the algorithm declares when the settings
  are built: a name no GEMSEO library provides, a setting the algorithm named does
  not have, and an ordinary optimizer named as the master, which cannot hold the
  integers a box is made of, are all refused where they are written rather than in
  the middle of a run.
- Settings asking the master to **sweep the convexity**, so that a run no longer
  needs a margin calibrated in the units of its objective, which is the standing
  criticism of the method. The master probes one trust-region radius per
  parallel point; the same probes can carry a ladder of convexity values, the
  low rungs proposing the box next door and the high rungs the box across the
  design space, with every probe that proposes nothing new redeployed a rung
  higher until it proposes a new box or the ladder is exhausted.

  `SweptBoxSubdivisionSettings` asks for it, with an upper bound,
  `SweptBoxSubdivisionSettings(max_value=100.0)`, or with nothing at all,
  `SweptBoxSubdivisionSettings()`, the bound then following the spread of the
  objective over the boxes already solved, with a decade of headroom. It is an
  entry point of its own rather than a setting of `BoxSubdivisionSettings`: a run
  that sweeps has no convexity to calibrate and no master to name, and the rungs
  of its ladder are the parallel points of the master, a probe per rung, rather
  than a count of their own that could disagree with them.

  On Rastrigin and Ackley in two dimensions, whose objectives differ by a factor
  of four in scale, the unbounded sweep reaches the optimum from every starting
  point on both, which no fixed margin among those tried does, and a bound ten
  times too large costs two starting points where a margin ten times too small
  costs the run. See `benchmarks/convexity_sweep.py` and annex C.

  **The sweep belongs to the master**, and it is implemented in
  `gemseo-bilevel-outer-approximation`, under `convexity_sweep_points` and
  `convexity_sweep_max`; this package turns its two settings into those. Against
  a master predating them, `MASTER_SWEEPS_CONVEXITY` is `False` and the package
  drives the ladder itself, around the master's mixed-integer solve, computing
  the bound from the objective as the master would. That is what makes the
  unbounded form work against any master: the master's own convexity defaults to
  zero, so leaving it there would be a run with its cuts unguarded rather than a
  run without a sweep. Both `_convexity_sweep_driver` and
  `_convexity_sweep_fallback` are temporary and go once the master ships the
  sweep.

### Changed

- **Every setting is given by name.** The three settings classes are keyword-only,
  since which one holds which setting follows what applies to what rather than an
  order a reader could rely on: a value given positionally would bind to whatever
  sits in that position, and a convexity margin arriving as a trust-region radius
  is a run that measures something else in silence.
- **The two constructions are two entry points.** `BoxSubdivisionSettings` is the
  general one, naming any master that can choose a box and any sub-problem
  solver; `SweptBoxSubdivisionSettings` is the swept one, driving the master that
  implements the sweep with the parameters of that master chosen rather than
  supplied. What each holds is what applies to it: the swept entry point has no
  `master_algo_name`, no `master_algo_settings`, no `convexity_margin` and no
  `convexification_constant`, since a value to calibrate is what a sweep exists
  not to ask for.
- **A setting of the outer approximation no longer reaches a master that has
  none.** `mechanism`, the two convexity values, `trust_region_radius`,
  `n_parallel_points`, `max_iter` and `tolerance` are the method's names for
  settings of an outer-approximation master. They are translated only for a
  master declaring them, and setting one for a master that does not is refused
  where it is written, naming both the setting and what the master calls it,
  rather than sent blindly and rejected at execution. A master that is not an
  outer approximation is configured by `master_algo_settings` alone.
- **The master must be able to choose a box.** The master problem is a relaxable
  mixed-integer non-linear one, whose relaxation the outer approximation solves
  before recovering the integers from it, so an algorithm that cannot hold an
  integer variable returns the relaxation rather than a box, and is refused when
  the settings are built.
- The master is executed by its name with the settings `to_master_settings`
  returns, rather than through a `BiLevelMasterOuterApproximation_Settings` model.
  A GEMSEO settings model names the algorithm it selects, and the settings of
  `OUTER_APPROXIMATION` name one no library provides, so a model would have run an
  algorithm other than the one `master_algo_name` asks for. That mismatch is a
  defect of the plugin declaring those settings, not of the algorithm.
- **The documentation reports the method as a user gets it.** The comparison
  against the baselines carried a convexity margin chosen on the problems it
  reports; it now carries the swept configuration beside it, and the landing
  page sends a reader to the sweep rather than to a chapter on calibrating a
  constant. The methodology derives the sweep where the mechanisms it replaces
  are derived, the results carry what it reaches, the extensions move to an
  annex of their own, and the notes recording what an earlier version of a page
  reported are gone: a withdrawn measurement is not a finding.
- The published documentation has **two builds**: the released one at the root
  of the site and the integration branch under `/dev/`, which says on every page
  that it documents code in no release. Both are written to the `gh-pages`
  branch, which the site is served from, and every build — a pull request's
  included — uploads a browsable archive, so a change can be read before it is
  published. See `CONTRIBUTING.md`.

### Deprecated

- `BoxSubdivisionSettings.options`, the pass-through to the master, is
  `master_algo_settings`, which says which of the two levels it configures. The
  old name still works, and warns; given both, `master_algo_settings` wins.

### Fixed

- A variable of size $s$ subdivided into $m$ was always $s$ independent choices
  of one subdivision out of $m$, one one-hot group per component, and it still
  is; what was missing was a test that could tell. Every array-variable test
  used two components and two subdivisions, and a square case cannot distinguish
  a grouping by component from a grouping by subdivision. The cases added take
  the two sizes apart, and the usage chapter states the rule: the density is per
  component, so one variable of size five and five variables of size one give
  the same master.

## 0.1.0 (2026-09-15)

First public release.

The method, its four constructions and the benchmark that measures them. The
results are measurements on the problems reported, not a claim of generalization:
the settings were tuned on those very problems, and the convexity margin is in
the units of the objective, so it does not transfer between them unchanged.

### Added

- EGO, the Bayesian optimization of `egobox`, is a fifth baseline, and with it a
  comparison at one budget of five hundred evaluations that every method can
  afford, `benchmarks/small_budget.py`. It is the baseline of the regime the
  method targets, and at that budget it explores the hard multimodal cases
  better than anything else here, returning $1.99$ on Rastrigin at five variables
  against $4.98$ for DIRECT and $8.57$ for this method. Its own cost, a hundred
  times this method's on the same cell, is not counted in that table and is what
  an expensive objective would invert.
- Initial packaging of the project as a GEMSEO plugin, generated from the
  [GEMSEO copier template](https://gitlab.com/gemseo/dev/copier-gemseo).
- Dependency on `gemseo-bilevel-outer-approximation`.
- `benchmark` dependency group with `gemseo-benchmark`, and the matching
  `tox -e benchmark` environment.
- Design note for the box-subdivision outer approximation algorithm.
- `BoxSubdivision`, a Cartesian subdivision of a design space.
- `BoxConstraint`, the discipline expressing the selected box as a
  vector-valued constraint, with its analytic Jacobian.
- `create_box_design_space`, building the design space of both levels.
- `BoxSubdivision.locate` and `BoxSubdivision.get_one_hot_names`.
- `create_box_start_adapter_class`, a `Benders` scenario adapter starting
  each sub-problem at the center of its box.
- `create_box_samples`, the one-hot vectors of every box, to solve them all
  with the `CustomDOE` driver.
- Benchmark comparing the outer approximation with that enumeration.
- `benchmarks/configurations.py`, the two named configurations of the master,
  `adaptive`, the default, and `pure_convexification`, whose constant is the
  order of the variation of the objective rather than an arbitrarily large
  number, and which the benchmarks now sweep over the range where it is worth
  using, reporting the cost as a fraction of the enumeration it replaces.
- `benchmarks/configurations.py` sizes the trust region of the master to the
  design space for every configuration. The master's default radius of ten is
  unrelated to that space, whose diameter is the sum over the components of the
  number of subdivisions minus one, and starting below it confines the search:
  with five variables and ten subdivisions each, that is the difference between
  solving Rastrigin, which no baseline here does, and returning a gap of
  sixteen. The benchmark page reports the comparison with the radius sized, the
  density sweep it corrects, and the constants of both mechanisms at the fine
  subdivision, where the convexity margin goes up rather than down.
- `benchmarks/refine_some_variables.py`, comparing a coarse subdivision of every
  variable with a fine subdivision of some of them, and the `partly_multimodal`
  problem it needs, multimodal in two variables and convex in the others.
- `benchmarks/hierarchy.py`, subdividing coarsely and refining the boxes that
  look promising, with the same budget as a flat run, under three rules
  deciding what to refine: the value of the sub-problem solved in a box, the cut
  model of the master, which scores every box including those never solved, and
  a mix of the two, in two levels or in a deep hierarchy splitting every
  variable in two at each level. The deep one reaches the optimum of Ackley in
  five dimensions from three starting points out of six, which no flat
  subdivision here does; none of them beats the flat subdivisions elsewhere, a
  hierarchy being unable to return to a subdomain it passed over.
- `BoxSubdivision.max_step`, the largest trust-region step of the master in the
  distance induced by the weights of the boxes, to be passed as its `max_step`
  when a run stops early: the master's own default of ten is smaller than the
  design space as soon as the subdivision is not coarse, and the run then ends
  on an infeasible master instead of on its optimality test.
- Benchmark comparing the method with the baselines of the problem class,
  multistart, CMA-ES and DIRECT, at equal budget of equivalent objective
  evaluations under both gradient-cost conventions.
- `benchmarks/run_baselines.py`, sweeping the baselines over the problems,
  the dimensions and the seeds.
- `BoxMapping` and `create_normalized_box_design_space`, an alternative
  formulation solving the sub-problem in the normalized variables of the box.
- `BoxSubdivision.compute_bounds` and `BoxSubdivision.get_normalized_names`.
- `benchmarks/tune_convexification.py`, sweeping the convexification of both
  formulations, and the convexification tuned for each of them.

### Changed

- The multi-resolution encoding, one categorical variable per level, is part of
  the package rather than of the benchmarks: `MultiResolution` and
  `MultiResolutionMapping`. It reaches $m^L$ subdivisions per component for
  $n m L$ binaries, and on Styblinski-Tang at five variables, the problem the
  best flat density breaks on, two levels of four get within $0.27$ of the
  optimum on forty binaries against the eighty of the flat encoding that matches
  it, for fewer evaluations.
- The hierarchies of subdivisions are part of the package too,
  `algos/opt/hierarchy.py`, driven by a callable that solves one level, so that
  a shape can be applied to another problem without copying a benchmark.
- The density of a subdivision is bounded above by a measurable ratio rather than
  by the number of boxes: the cut model carries as many coefficients as there are
  binaries, and a budget affords a few dozen cuts. On five variables, ten
  subdivisions per variable is the best density measured and sixteen is markedly
  worse, whatever the boxes they represent. It is bounded below by the spacing of
  the basins, and refining past them degrades the ranking rather than merely
  costing sub-problems, so no single density serves the four benchmark problems.
- The results show the hierarchies beside the flat subdivisions in a figure of
  their own, the distance to the optimum and the cost, with a tick per starting
  point reaching the optimum, and the frontier is measured over six starting
  points like the rest.
- The documentation follows the method rather than its history: methodology,
  implementation, usage, results and a conclusion, with the benchmark problems,
  the baselines and the sweeps that set the settings of the master moved to
  annexes A, B and C. The methodology derives the hierarchies of subdivisions,
  the scores that rank a box and what each shape can and cannot undo, and the
  implementation and usage pages describe the extensions and how to refine a
  box.
- The methodology describes what the method has grown since: what grows with the
  dimension, the boxes or the master, the trust region and the distance it uses,
  subdividing some variables only, and the three shapes of hierarchy, each with
  its figure. The results carry the extensions and end on the directions that
  follow from them.
- The documentation is illustrated, `docs/figures.py` drawing every figure for
  the light and the dark theme, and it is split so that the results are readable
  on their own: the benchmark page reports what the method achieves, a page of
  its own covers the tuning of the master, and two appendices describe and cite
  the benchmark problems and the baselines. The appendix on the baselines gives
  the algorithm of each, the settings it is run with, how the budget is enforced
  across methods called from Python and from a C extension, what is deliberately
  absent, and a figure of where each one evaluates the objective.
- The project is named `gemseo-box-subdivision`, since it is about the
  box-subdivision outer approximation rather than a collection of
  algorithms. The package is `gemseo_box_subdivision`.
- The GEMSEO monogram is no longer used as the logo of the documentation,
  being the registered mark of GEMSEO.
- The documentation is built with Sphinx instead of MkDocs, and published on
  GitHub Pages by a dedicated workflow.
- The documentation uses the PyData theme, with a navigation bar, a section
  navigation, a page outline and cards on the landing pages.

### Fixed

- The trust region of the master measures a distance. The design spaces of this
  package now weigh every subdivision alike, so that the distance between two
  boxes is the number of components a candidate changes. They used to inherit the
  default of `CatalogueDesignSpace`, which weighs a numeric catalogue by the
  catalogue values themselves; with the cost of a move charged on the weight the
  **incumbent** holds, leaving the first subdivision of a component was free and
  leaving the last cost $m_j - 1$, whatever the destination, so the region was
  lopsided rather than local and became infeasible at high indexes. Reported
  upstream. On Rastrigin with five variables and ten subdivisions this is the
  difference between a gap of $0.995$ from two starting points out of six and the
  optimum from all six; the settings, the density sweep, the hierarchies and the
  multi-resolution encoding were all re-measured against it.
- The radius of the trust region is small, `TRUST_REGION_RADIUS = 2` components,
  rather than the diameter of the design space that the documentation used to
  recommend. Once the distance is a distance, widening the region is markedly
  worse and removing it is worse still.
- The benchmark runner survives a budget spent inside a linearization, which
  GEMSEO reports as a missing output key rather than as the budget error raised
  underneath it; such a run used to crash instead of returning its best point.
- The multi-resolution encoding is measured with a trust region at all. Its
  radius was being taken from the diameter helper, which for unit weights returns
  the number of one-hot groups, so the region did not constrain; it is now scaled
  by the number of levels, this encoding having one group per level per variable.
- The benchmarks no longer mix the two mechanisms of the master, the adaptive
  repair of the cut slopes and the fixed convexification constant, which are
  different approaches. The configuration is now an explicit axis,
  `benchmarks/configurations.py`, and the settings and results reported by the
  documentation are measured with one mechanism at a time. The previously
  reported comparison of the two formulations, 96% against 58%, compared their
  tuning rather than the formulations, and the reported collapse of the method
  when the number of boxes grows is a property of the fixed constant rather than
  of the method: with the adaptive repair, Styblinski-Tang in five dimensions is
  solved from every starting point over a hundred thousand boxes as well as over
  thirty-two.
- The benchmarks no longer have their report stripped by the `T20` rule of
  ruff, whose unsafe fixes silently replaced the `print` calls by `pass`.
- The equations of the documentation are rendered: MathJax is served by the
  documentation itself instead of a CDN, which a network blocking third-party
  CDNs, or a local build, left unreachable.
