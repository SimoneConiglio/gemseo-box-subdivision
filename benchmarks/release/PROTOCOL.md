<!--
 Copyright 2026 Simone Coniglio

 This work is licensed under the Creative Commons Attribution-ShareAlike 4.0
 International License. To view a copy of this license, visit
 http://creativecommons.org/licenses/by-sa/4.0/ or send a letter to Creative
 Commons, PO Box 1866, Mountain View, CA 94042, USA.
-->

# Release of the bounds: confirmation

Written before the runs of the confirmation.

## Development

Sixteen variants were compared on the seeds 7001 to 7006, on 12 analytic functions in 10
and 20 variables and the 8 beams of `benchmarks/structure` (`development.jsonl`). The
frozen algorithm, `gp,share=.5,dist=.25,ad=1`, was chosen among them because it is good on
both families. It is not the best on each: `dist=.25` without `ad` reaches 74 optima
of 144 against 69, `share=.7` 22 beams of 48 against 19. The choice of the boxes by outer approximation
(`oa`) reaches 23 optima. The number of intervals still counts: 45, 60, 69
and 37 optima with 5, 7, 10 and 15 intervals. The ten intervals of the paper are kept.

## Confirmation

- Seeds 9001 to 9020, never used; the 32 problems above; 2500 equivalent evaluations.
- Frozen algorithm against: `old` (surrogate master of the paper with its final
  optimization), `tr` (the frozen algorithm with random boxes within two changes of the best
  box), `multistart`, `dirmin_paired`, `cmaes`.
- Exact or asymptotic two-sided Wilcoxon signed-rank test paired by seed for each problem;
  differences below 1e-6 are ties; Holm correction over the problems of a family (24
  analytic, 8 beams) for each method; level 5 %.
- The algorithm is as good everywhere if, against each of the other methods and in each
  family, it is significantly better on at least as many problems as it is worse.
- It improves the method of the paper if it is better than `old` on at least 4 beams
  and worse on none, and not worse than `old` on more analytic problems than better.
- Secondary: 5 and 7 intervals, and the number of runs reaching the optimum (1e-4), or
  1 % of the best amplitude known on the beams.

Every outcome is reported. The algorithm and the seeds are not changed afterwards.
