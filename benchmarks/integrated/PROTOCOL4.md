# Where the gain of the fitted cuts comes from, and the number of intervals

Written on 1 January 2027, before any run below. The problems, the seeds, the budget and the measures
are those of `PROTOCOL3.md`: these problems have been used, so that this study explains the result of
that test and does not repeat it. Nothing is tuned here: the published method keeps its settings and
its figures, whatever the outcome. The reference of each problem stays the one of the third test; a
run below it is solved.

Everything runs in the common frame of `pilots.py`: same initial cover, sub-problems of six iterations,
same descents. 320 runs per variant.

## 1. Origin of the gain

`fitted` differs from the other pilots by the form of its model, by what it is fitted to, and by the
start of the sub-problems. They are separated by:

| variant | data of the cuts | start of a sub-problem |
|---|---|---|
| `classic` (known) | value and sensitivity of a box | centre |
| `fitted-boxes` | one value per box, model of the boxes only | centre |
| `fitted-values` | every value, no gradient | predicted |
| `fitted-centre` | every value and gradient | centre |
| `fitted` (known) | every value and gradient | predicted |
| `gpseq` (known) | one value per box | centre |
| `gpseq-start` | one value per box | predicted by the global spline |
| `uniform` (known) | none, random box | centre |
| `uniform-start` | none, random box | predicted by the global spline |

Claims, for the area over the four families, intervals at 95 % by the bootstrap of `PROTOCOL3.md`,
each kept or given up as it is written:

1. Form alone: `fitted-boxes` is better than `classic`.
2. Information: `fitted` is better than `fitted-boxes`.
3. Gradients: `fitted` is better than `fitted-values`.
4. Start: `fitted` is better than `fitted-centre`.
5. Selection, with the same start: `fitted` is better than `gpseq-start` and than `uniform-start`.

`fitted-boxes` minus `gpseq`, which receive the same information, is given without a claim.

## 2. Number of intervals

`fitted` with 5, 7, 14 and 20 intervals per variable: `fitted-m5`, `-m7`, `-m14`, `-m20`. Their
differences with ten are given at the level 1 - 0.05/4, by family and overall, without a claim. The
splines keep six pieces per interval and the initial cover has one box per interval, as in the method.

## 3. Iterations of a sub-problem

The package proposes 40 iterations per sub-problem by default and the tests use 6. `oa40`, the package
with 40, is compared with `oa`. Six becomes the default of the package for the fitted cuts if `oa` is
better for the area over the four families with an interval above zero; otherwise the default stays.
