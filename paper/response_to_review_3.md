<!--
 Copyright 2026 Simone Coniglio

 This work is licensed under the Creative Commons Attribution-ShareAlike 4.0
 International License. To view a copy of this license, visit
 http://creativecommons.org/licenses/by-sa/4.0/ or send a letter to Creative
 Commons, PO Box 1866, Mountain View, CA 94042, USA.
-->

# Response to the third review

Manuscript: "Box-subdivision outer approximation: a bi-level mixed-integer
method for multimodal design optimization", revision 3.

The comments of the reviewers are summarized in italics, followed by the
changes made.

**Note on the numbers.** After the answers below were written, two changes of
the method were made and every experiment of the paper was run again; they
are described in the last section, *Final changes*. The numbers quoted in the
answers are those of the intermediate version; the final values, which differ,
are those of the revised manuscript and of the last section. Section, table and figure numbers refer to the revised
manuscript; those prefixed with S refer to Online Resource 1. The new runs are
made by `benchmarks/run_round3.py` and summarized in
`docs/_static/round3.json`.

## Changes common to both reviews

The positions of all minimizers were checked for two and ten intervals per
variable. Besides the functions named by Reviewer 1, two other added functions
had a minimizer placed in a way that helps the method:

| function | old bounds | position, 2 intervals | position, 10 intervals |
|---|---|---|---|
| Levy | [−9.7, 10.3] | 0.07 | 0.35 |
| Lunacek | [−4.9, 5.1] | 0.48, near the centre | 0.4 |

With two intervals, the minimizer of the Lunacek function was 0.02 of an
interval from the centre of its box, where the sub-problems start. The bounds of
the Michalewicz, Levy, Lunacek, rotated Rastrigin and rotated Styblinski–Tang
functions were changed (Appendix B), and these five functions were solved again
by every method in 5, 10 and 20 dimensions. A unit test now checks that every
component of the minimizer of the added functions lies between 15 and 35% or
between 65 and 85% of its interval, for both densities. The Michalewicz function
is the exception: its components cluster near π/2, and they lie at least 2.8% of
an interval from a face.

The changes in Table 3 are:

| function, intervals | n | before | after | after, against baselines |
|---|---|---|---|---|
| Michalewicz, 10 | 5 | 17 | 15 | better than every one |
| Lunacek, 10 | 5 | 9 | 12 | better than every one |
| Lunacek, 2 | 20 | 8 | 0 | — |
| Levy, 2 | 10 | 0 | 19 | not significant |
| rotated Styblinski–Tang, 2 | 10 | 10 | 20 | better than every one |

The 8/20 on the Lunacek function in 20-D was therefore due to the position of
its minimizer, and has been removed from the text. Section 4.2 is rewritten
around three groups: problems on which the method is better, problems solved by
no method, and problems solved by local searches or by CMA-ES.

## Reviewer 1

### R1.1 Placement of the minimizers

*The minimizers of the Michalewicz, Ackley and Styblinski–Tang functions lie
on a face or near the centre of a box, contrary to Section 3.*

The sentence of Section 3 is corrected: it now gives the placement rule, says
that the Michalewicz function is the exception, and says that the four first
functions do not satisfy it. Their bounds were kept because they were used to
select the settings of the method; Appendix B gives the position of their
minimizers.

The Michalewicz function is now solved on [−0.55, 3.35], which keeps its
minimum unchanged because its terms are non-negative outside [0, π]. The method
reaches its minimum in 5-D from 15 starting points instead of 17, against at
most one for the baselines, still a significant difference.

The four first functions were also solved in 5-D with shifted bounds that
satisfy the rule, by every method but EGO (paragraph "Position of the
minimizers" of Section 4.2, Table S15):

| function | method, 10 intervals | best baseline | significance |
|---|---|---|---|
| Rastrigin | 14 (11 before) | 0 | better than every baseline |
| Ackley | 6 (13 before) | 19, CMA-ES | worse than CMA-ES and IPOP-CMA-ES |
| Styblinski–Tang | 17 (18 before) | 20, DIRECT and MLSL | not significant |
| Griewank | 0 (0 before) | 0 | — |

As suggested, the 13/20 on the Ackley function depends on the position of its
minimizer; the text says so. The advantage on the Rastrigin function is
retained.

### R1.2 Ackley and Locatelli (2003)

*Locatelli (2003) is about the Griewank function only, and Ackley is not
locally easy.*

The citation now applies to the Griewank function only. The Ackley function is
described as having a global trend that evolution strategies follow.

### R1.3 Early stop in ten and twenty dimensions

*The method stops after 800 to 2300 evaluations; state it and rerun with
restarts.*

Section 4.2 has a new paragraph, "Evaluations used". It gives the median number
of evaluations of the method on each problem: 843 to 2500 in 5-D, 804 to 2316
in 10-D, and 1038 to 2500 in 20-D. Appendix C now gives the median number of
evaluations of every method on every problem, next to its successes, since the
cost is part of the comparison.

The method was not restarted or forced to continue. Stopping before the budget
is a decision of the method, taken on its own criteria (Section 2.7); a run
that stops away from the minimum is a failure of the method, and its users
would observe the same. Continuing the runs would evaluate another method. The
paragraph also states that three baselines stop on their own criteria as well:
the multistart algorithm with ten starting points, the locally biased DIRECT
algorithm and, on the added problems in 5-D, CMA-ES. Restarted versions of these
baselines are already compared: IPOP-CMA-ES, the multistart algorithm with 50
starting points and DIRECT without local bias, which all spend the budget.

### Minor comments

1. Every reference to the online resource now names Online Resource 1 and,
   where needed, the title of its section rather than its number, as is usual
   in the journal. The section "Replication of results" now cites the
   repository of the package, which holds the scripts, the raw results and the
   instructions to reproduce them, instead of naming its files.
2. Criterion 2 is met when a probe proposes again a box already excluded by a
   no-good constraint in the same iteration; criterion 3 is met when the
   master problem of a probe has no admissible solution. Section 2.7 states
   this difference.
3. The caption of Table 1 now states the calibrated margin and refers to
   Table 5, where the swept convexity is assessed on the same problem.
4. Table 1 now gives the median and the range of the number of evaluations
   (median 312, against 1267 for the enumeration).
5. The values of the Michalewicz minimum are cited to Jamil and Yang (2013).
6. The results per method on the ten problems, previously in the online
   resource, are now given in Appendix C, whose first paragraph names each run
   counted as a failure.
7. Table 4 is reworded: "no baseline has a larger area".

## Reviewer 2

### R2.1 "Grows with the number of boxes"

*The effect is not monotone in the number of boxes.*

The claim is removed from Section 4.1, Section S9 and the conclusions. The
answer to Q1 now says that the master problem helps significantly in five and
twenty dimensions, marginally in ten, and not in two. Section 4.1 gives the
bootstrap intervals and says that density and dimension are confounded.

### R2.2 Density chosen with knowledge of the problem

*The advantage holds for a density that separates the basins.*

The abstract, the answer to Q2 and the conclusions now state that the advantage
requires a density chosen with a knowledge of the basins of the problem.

The Styblinski–Tang function in twenty dimensions is listed as "from ten
starting points against none, without significance after the correction".

The seeded initial design was run on the six added problems in 5-D (Table S14).
It reaches their minimum from 16, 16, 15, 9, 4 and 6 starting points, against
14, 15, 15, 12, 0 and 8 with the fixed design. None of these differences is
significant. Against the baselines:

- the Schwefel and Michalewicz functions remain solved significantly more often;
- the Lunacek function is solved from 9 starting points against none, which
  is not significant after the correction.

The paragraph "Initial design" of Section 4.2 reports these results.

### Minor comments

1. The abstract now reads "ten analytic functions in five to twenty
   dimensions, four of them also in two".
2. The Lunacek result in 20-D was due to the position of the minimizer (see
   the changes common to both reviews). With the new bounds, the method
   reaches the minimum of this function in 5-D from 12 starting points against
   none, a significant difference. Section 4.2 explains why the subdivision
   helps: the two funnels are centred on the diagonal, on either side of the
   middle of the bounds, so that two intervals per variable separate them.
3. The abstract now gives the numbers: with the swept margin, the minimum of
   the Rastrigin function in 5-D is reached from 11 to 15 starting points when
   it is multiplied by 10⁻³, 1 or 10³. A margin calibrated on the unscaled
   function reaches it from none when the function is multiplied by 10³. The
   conclusions give the same numbers, including the 15 starting points of the
   calibrated margin on the unscaled function.
4. The labels of Figure 6 are enlarged.

## Final changes

### Correction of the cuts

The least-squares repair of the cuts (Eq. 11) leaves conditions violated once
more boxes have been solved than there are binary variables, and may raise a
cut at a box not yet solved. The cuts which miss a solved box by the margin are
now corrected by the least multiple of the box at which they are built
(Eq. 12): the corrected cut is the original cut lowered by $t_i$ for every
component changed, at every box, solved or not. It is never raised, and it
satisfies the condition at every solved box. On the Rastrigin function, no
condition remains violated after this correction, against a median of 22% and
21% of the conditions with the least-squares repair in two and five dimensions.

The least-squares repair imposed on a selection of the solved boxes was also
implemented and compared with this correction (Online Resource 1, *Correction
of the cuts*). Their areas under the data profiles differ by at most 0.03, in
both directions depending on the dimension, and their success differs
significantly on no problem.

### Stalls

The trust region now shrinks after six iterations without improvement instead
of three, and the run stops after twenty instead of ten. With three, the radius
reached one after six iterations, so that the lower-bound criterion was soon
tested within a trust region of the boxes adjacent to the incumbent only. In ten dimensions, the longer
stalls increase the area by 0.006 [0.002, 0.011]; in two and five dimensions,
they change it by less than 0.001.

### Master problem in one hundred dimensions

The node limit of HiGHS bounds no time spent at the root node. On the Griewank
function from one starting point, a single master problem stayed more than four
hours at its root. A limit of ten minutes per solve was added to the node
limit. It stopped two solves of this run, each with a feasible box, and no
other solve of the study.

### Times

The wall-clock time of every run is now recorded. The median time of a run of
each method is given in Appendix C (Table 15). The method takes 2 to 8 seconds
per run in five to twenty dimensions, mainly in its master problems, against
less than a second for the baselines but EGO.

### Results that change

All the experiments were run again with these settings, with no abandoned run
but one of MLSL in twenty dimensions.

- **Q1.** The random choice of the boxes decreases the area significantly in
  five, ten and twenty dimensions, by 0.05, 0.02 and 0.02, and changes the
  success significantly in no dimension. The slopes of the cuts contribute in
  five dimensions only.
- **Q2.** In five dimensions with ten intervals per variable, the method
  reaches the minimum of the Rastrigin and Michalewicz functions from 11 and 9
  starting points, against none and at most one for the baselines. These
  differences are significant before the Holm correction only. The advantages
  on the Styblinski–Tang function in ten and twenty dimensions, on the Lunacek
  function in ten and on the rotated Styblinski–Tang function in ten remain
  significant.
- **One hundred dimensions.** The configuration for high dimensions reaches no
  optimum. Over the four problems, its area, 0.42, is smaller than those of
  CMA-ES and IPOP-CMA-ES, which reach the optimum of the Ackley and Griewank
  functions from every starting point. Without the Griewank function, its area,
  0.52, is larger than those of all baselines; Online Resource 1 gives both.
- **Q3.** When the Rastrigin function is multiplied by 10³, the swept margin
  reaches its minimum from 20 and 8 starting points in two and five dimensions,
  and the calibrated margin from 8 and 4. The swept margin is therefore not
  invariant to the scale either, and the text says so.
- **Cantilever.** The method with ten intervals reaches a compliance of 82.07,
  against 82.30 before; the method with two intervals reaches 97.09.

