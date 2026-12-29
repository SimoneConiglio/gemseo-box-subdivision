<!--
 Copyright 2026 Simone Coniglio

 This work is licensed under the Creative Commons Attribution-ShareAlike 4.0
 International License. To view a copy of this license, visit
 http://creativecommons.org/licenses/by-sa/4.0/ or send a letter to Creative
 Commons, PO Box 1866, Mountain View, CA 94042, USA.
-->

# Search for a structural problem with poor local optima

On the short cantilever, the methods differ by about 1 %, hardly more than the
variability of a method. A structural problem is sought in which a gradient-based
solver is trapped in poor local optima.

Rule, written before the screening:

- The candidates are screened by local optimizations from uniformly random
  starting points only. No master solver and no global method is run on them before
  the choice, so that a problem is not chosen because a method performs well on it.
- Criterion: over at least 50 starts (16 for the GGP problems, more expensive), the
  median final objective is at least 5 % above the best one, and at most 10 % of
  the starts end within 0.1 % of the best one.
- Among the candidates which meet it, the one with 10 to 20 variables and the
  cheapest analysis is preferred, so that repetitions are affordable.
- All the candidates screened are reported, retained or not.

Candidates: the short cantilever, the MBB beam and the L-shaped bracket of GGP
with 18 bars, poses drawn at random; the fibre angles of a composite plate in
plane stress, one angle per patch, minimum compliance, 10 and 20 patches, for a
cantilever plate with one tip load, an MBB beam and a cantilever plate with two
load cases.

Added after a first trial of the plate with 10 starts, before the other
candidates:

- The local optima must not come from the bounds of the variables. With angles
  bounded by -90 and 90 degrees, the solver stops at a bound although the angle is
  periodic; without bounds, the problems with 10 patches have one optimum. The
  criterion is therefore applied to the plate without bounds.
- New candidates: a clamped-free and a simply supported beam under a harmonic
  force, 10 and 20 segments whose heights are the variables, total mass fixed,
  minimum dynamic compliance at an excitation frequency of 1.5, 3 and 6 times the
  first natural frequency of the uniform beam. The solver may be trapped on the
  wrong side of a resonance.

Correction: the screening of the L-shaped bracket launched first ignored the void of
the bracket, so that a full square was optimized. Its values are discarded.

Topology optimization with a stress constraint, written before the runs, after one
start of 80 iterations to check the script:

- Question: does a constraint on the von Mises stress make the L-shaped bracket
  more multimodal? The same 16 random poses of the 18 bars are used without the
  constraint, with a limit of 2.5 (the preset of GGP) and with a limit of 1.5.
- Compliance is minimized with a volume fraction of 0.4 and the complete pipeline
  of GGP, 400 iterations of MMA with the settings of the preset. The allowable of
  the aggregated stress is fixed: the adaptive one depends on the history, so that
  the constraint would not be a function of the design.
- Measures: the share of the starts ending feasible, the gaps of the feasible ones
  to the best (median, 90 %), the share within 0.1 %, and the relative change
  over the last half of the iterations, to separate a local optimum from an
  unfinished optimization.
- Answer: more multimodal if the median gap is at least doubled or if at least a
  quarter of the starts end infeasible while all are feasible without the
  constraint. The criterion of the problem search is unchanged.

Amendment, written after the first starts and before the runs which count:

- The limits of 2.5 and 1.5 are inactive: the largest stress of the designs optimized
  without the constraint is between 0.74 and 0.92, and the aggregate underestimates it
  by about a half. These runs are stopped and give no answer.
- The gradient of the stress constraint in GGP is wrong for a domain with a void: the
  implicit term is not cancelled in the void. It is corrected in
  `screen_stress.py`; the corrected gradient agrees with finite differences. The
  gradient of the compliance is correct.
- From random poses, whose structure is not connected to the load, MMA with an active
  limit stays at a disconnected design. The constraint is therefore introduced from
  the designs optimized without it, with the step halved, as in the script of GGP.
- Runs: the 16 random starts, 400 iterations without the constraint; then, from
  each design, 300 iterations without the constraint (control), with an allowable of
  the aggregate of 0.35 and with 0.25. Four trials have been seen: allowable 0.35 for
  the starts 0, 1 and 3, and 0.4 for the start 0.
- The measures and the rule for the answer are unchanged, the control being the
  reference.

Outcome (`screening/`), 16 random starts:

| Problem | Feasible | Best C | Median gap | 90 % | Within 0.1 % |
|---|---|---|---|---|---|
| Short cantilever | 16 | 83.03 | 11.6 % | 19.5 % | 1 |
| MBB beam | 16 | 88.59 | 1.7 % | 2.7 % | 1 |
| Bracket, control | 16 | 78.34 | 3.8 % | 9.0 % | 1 |
| Bracket, allowable 0.35 | 16 | 79.53 | 3.3 % | 8.5 % | 1 |
| Bracket, allowable 0.25 | 0 | - | - | - | - |

- With the allowable of 0.35, the bracket is not more multimodal.
- With 0.25, no start ends feasible, the smallest violation being 10 %. The rule is
  formally met, but no feasible design is known, so that this does not show more
  local optima.
- The constraint is introduced once the layout is formed: the median number of bars
  which move by more than 0.1 is zero. The test does not say what a constraint
  present from the start would give.
- Between two designs, 16 bars of 18 in median are placed elsewhere, for a few
  percent of compliance.
- The short cantilever from random poses and the harmonic beam meet the criterion.
