<!--
 Copyright 2026 Simone Coniglio

 This work is licensed under the Creative Commons Attribution-ShareAlike 4.0
 International License. To view a copy of this license, visit
 http://creativecommons.org/licenses/by-sa/4.0/ or send a letter to Creative
 Commons, PO Box 1866, Mountain View, CA 94042, USA.
-->

# Structural and Multidisciplinary Optimization — simulated third-round review

**Manuscript:** "Box-subdivision outer approximation: a bi-level mixed-integer
method for multimodal design optimization" (revision 2)

**Material reviewed:** `paper/main.pdf` (27 pages), `paper/supplement.pdf`
(Online Resource 1, 26 pages), `paper/response_to_review_2.md`, branch
`claude/paper-round2-1796888710`.

**Simulated editor's decision: minor revision.**

The reorganization around three questions makes the paper readable. The
contribution is now stated as a heuristic with a clear domain of validity. The
classes of problems answer the main concern of the previous round: the
aggregate statistics depended on two functions that local searches solve. The
remaining issues are three factual errors in the protocol (R1.1, R1.2, R1.3)
and two conclusions that go beyond the data (R2.1, R2.2). None of them needs
new runs, except possibly R1.1.

---

## Reviewer 1

### Major comments

**R1.1 The placement of the minimizers contradicts Section 3.** Section 3
states: "The bounds are shifted so that the global minimizer lies neither at
the centre nor on the boundary of a box." This is false for three functions:

| function | bounds | intervals | position of x\* in its box (0 = lower face, 1 = upper face) |
|---|---|---|---|
| Michalewicz, component 2 | [0, π] | 2 and 10 | x\*₂ = π/2, **on a face** for both densities |
| Michalewicz, component 1 | [0, π] | 10 | 0.012, at 0.004 from a face |
| Michalewicz, component 5 | [0, π] | 10 | 0.476, near the centre |
| Ackley | [−28.7, 34.9] | 10 | 0.513: **at 0.08 from the centre**, inside the global basin |
| Styblinski–Tang (and rotated) | [−4.9, 5.1] | 10 | 0.9965: **at 0.0035 from a face** |

The Michalewicz bounds were not shifted at all. These positions matter
because each sub-problem starts at the centre of its box:

- For Ackley in five dimensions with ten intervals, the local search started
  at the centre of the optimal box is 0.08 per component from the optimum,
  well inside its basin (the local minima are one unit apart). Finding the box
  is then enough to solve the problem. This may explain part of the 13/20 on
  Ackley in 5-D (Table 2, Table 3), and of the difference with the random
  choice in the ablation.
- For Michalewicz and Styblinski–Tang, a minimizer on or next to a face is
  shared by two boxes. The local solver can reach it from either, which helps
  the method.

Either shift the bounds and rerun the affected rows, or correct the sentence
and discuss the effect. Rerunning Michalewicz with shifted bounds would test
whether the 17/20 in 5-D, the strongest result of Q2, depends on this
placement.

**R1.2 Ackley is not "easier for local searches as the dimension grows".**
Section 3 gives this as a reason for adding six functions, and cites
Locatelli (2003). That reference is about the Griewank function only. Table 3
contradicts the claim for Ackley: the single SLSQP run reaches its minimum
from 0/20 starting points in 5, 10 and 20 dimensions. The text of Section 4.2
says correctly that Ackley is not locally easy but solved by CMA-ES. Restrict
the sentence in Section 3 to the Griewank function, or give a reference for
Ackley.

**R1.3 The runs stop early in ten and twenty dimensions.** Online Resource 1,
Section S9, states that with four probes the method stops on its lower bound
after a median of 800 to 2300 evaluations, whereas the baselines spend the
whole budget of 2500. This is not mentioned in Section 4.2. It is a likely
cause of the failures on Levy and Griewank (0/20 with two intervals, against
20/20 for the multistart), and it weakens the comparison in both directions:

- the method is judged at a budget it does not use;
- a restart of the method, or more probes (which S9 shows to help), would be
  the obvious fix.

State in Section 4.2 how many evaluations the method actually uses in 10-D and
20-D. Then either rerun with a restart until the budget is spent, or say that
the failures on the locally easy problems are partly due to this early stop,
not only to the single start per box.

### Minor comments

1. Section 2.6 and Section 2.8 refer to "Section S3", "Section S4" and
   "Section S5" without "Online Resource 1". Other references include it. Be
   consistent.
2. Section 2.7: criteria 2 (no new box) and 3 (infeasible master problem)
   overlap. Once all proposed boxes are excluded by no-good constraints, the
   master problem becomes infeasible. Say how they differ, or merge them.
3. Table 1: the outer approximation compared with the enumeration uses a
   calibrated margin δ = 100, not the swept convexity of the rest of Q1. Either
   give the swept configuration or say why the calibrated one is used.
4. Section 4.1: "a median cost of a quarter of that of the enumeration". The
   median is not in Table 1, which gives only ranges. Add it.
5. Appendix B: "it agrees with the values −4.687658 and −9.66015 reported in
   five and ten dimensions". Reported by whom? Cite the source.
6. Online Resource 1, Section S10, first paragraph: "1 run stopped after two
   hours or aborted twice by the solver of the master problem are counted as
   failures." Write it as a sentence, and name the run (EGO, rotated
   Rastrigin, 5-D).
7. Table 4: "the area of the method is smaller than that of no baseline" is
   hard to parse. Write "no baseline has a larger area".

---

## Reviewer 2

### Major comments

**R2.1 Q1: the master problem's contribution does not "grow with the number
of boxes".** The answer to Q1 states that "its contribution grows with the
number of boxes". The area decreases caused by the random choice are:

| n | intervals | boxes | difference | 95 % interval |
|---|---|---|---|---|
| 2 | 10 | 10² | −0.02 | [−0.05, +0.01] |
| 10 | 2 | 2¹⁰ ≈ 10³ | −0.01 | [−0.02, −0.01] |
| 20 | 2 | 2²⁰ ≈ 10⁶ | −0.05 | [−0.07, −0.03] |
| 5 | 10 | 10⁵ | −0.09 | [−0.12, −0.06] |

The effect is not monotone in the number of boxes: 10-D with about 1000 boxes
gives a smaller effect than 2-D with 100, and 5-D with 10⁵ a larger one than
20-D with 10⁶. The configurations also differ in density, so density and
dimension are confounded. In 10-D, the effect (0.01) is negligible in
practice. The claim that is supported is: the master problem helps
significantly in 5-D and 20-D, not in 2-D, and marginally in 10-D. Remove
"grows with the number of boxes" from Section 4.1, Online Resource 1 (S9:
"therefore increases with the number of boxes") and the conclusions.

**R2.2 Q2: the advantage depends on the density being chosen with knowledge
of the problem.** The method wins on Rastrigin, Schwefel and Michalewicz with
ten intervals per variable, and on Styblinski–Tang with two. With the other
density it loses or ties: Rastrigin 5-D 0/20 with two intervals, Michalewicz
5-D 0/20 with two intervals. The baselines need no such choice. The
conclusions say the density "still has to be chosen by the user", which is
fair. However, the abstract and the answer to Q2 should say that the
advantage holds *for a density that separates the basins*, chosen from the
known spacing of the minima. A user without this knowledge would have to
guess, and the cost of a wrong guess is shown in Table 3.

Two related points:

- The conclusions list Styblinski–Tang "in ten and twenty dimensions" among
  the wins. In twenty dimensions the difference is not significant after the
  Holm correction (Section 4.2). Say "in ten dimensions, and in twenty
  dimensions without significance after correction".
- The seeded initial design (Section 4.2, "Initial design") was rerun only on
  the four first functions. The strongest new results, Schwefel and
  Michalewicz in 5-D, rest on one shared initial design. Either rerun these
  two with the seed of each starting point, or state this.

### Minor comments

1. Abstract: "ten analytic functions in two to twenty dimensions". The ten
   functions are compared in 5, 10 and 20 dimensions. Only four are run in
   2-D. Rephrase.
2. Section 4.2, Lunacek: 8/20 against 0/20 in 20-D, not significant after
   correction. This is the only non-separable problem where the method is
   ahead. One sentence on why the subdivision helps here (the two funnels are
   separated along every coordinate by the split at 0.1) would be useful.
3. Section 4.3, Table 6: in 5-D on the unscaled function, the calibrated
   margin reaches the optimum from 15 starting points against 11 for the
   swept one. The answer to Q3 mentions it; the abstract says "at least as
   often", which applies only to the scaled versions. Make it explicit.
4. The 27-page main text now reads well. Figure 6 is dense; enlarge the
   labels of the probes, or keep only two probes in the main text.

---

## Summary of requested changes

| # | Type | Change | New runs |
|---|---|---|---|
| R1.1 | Factual error | Minimizers on faces / near centres (Michalewicz, Ackley, Styblinski–Tang) | Optional: Michalewicz and Ackley with shifted bounds |
| R1.2 | Factual error | Ackley not locally easy; Locatelli cites only Griewank | No |
| R1.3 | Missing information | Early stop in 10-D/20-D | Optional: restart until budget |
| R2.1 | Overclaim | "Grows with the number of boxes" | No |
| R2.2 | Overclaim | Density chosen with knowledge; ST 20-D not significant; seeded design | Optional: Schwefel and Michalewicz seeded |
| Minor | Text | References, Table 1, criteria 2/3, wording | No |
