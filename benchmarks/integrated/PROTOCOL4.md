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

## Outcome of sections 2 and 3

Runs in `intervals_coarse.jsonl.gz`, `intervals_fine.jsonl.gz` and `iterations.jsonl.gz`, analysed by
`analyse_origin.py`. 1600 runs, none failed. Area and share of the runs solved, mean of the four families:

| intervals | area | solved | area minus that of ten, 98.75 % |
|---|---|---|---|
| 5 | 50.7 | 64 % | +3.6 [-2.8, +8.0] |
| 7 | 51.1 | 67 % | +4.0 [+0.9, +6.8] |
| 10, published | 47.1 | 63 % | |
| 14 | 45.2 | 63 % | -1.9 [-4.3, +0.5] |
| 20 | 40.9 | 62 % | -6.2 [-10.3, -2.0] |

Seven intervals are better than the ten of the method, and twenty are worse. The published method and
figures keep ten, as written above: seven was found on the problems of the test, and would have to be
confirmed on others. One run with twenty intervals goes below the reference of `frequencies` in 20
variables, which is therefore not its optimum.

Six iterations per sub-problem against forty: area 48.0 against 34.4, +13.6 [+9.5, +18.0], and 64 %
against 57 % of the runs solved. Six becomes the default of the package for the fitted cuts.

## Outcome of section 1

Runs in `families_origin.jsonl.gz`: 1600, none failed. Area over the four families, 95 %:

| claim | difference | interval | outcome |
|---|---|---|---|
| 1. `fitted-boxes` - `classic` | +9.0 | [+4.0, +13.7] | kept |
| 2. `fitted` - `fitted-boxes` | +22.7 | [+18.4, +26.6] | kept |
| 3. `fitted` - `fitted-values` | +7.6 | [+5.5, +9.6] | kept |
| 4. `fitted` - `fitted-centre` | +2.5 | [+0.7, +4.7] | kept |
| 5. `fitted` - `gpseq-start` | +17.4 | [+14.4, +20.5] | kept |
| 5. `fitted` - `uniform-start` | +31.0 | [+25.3, +37.0] | kept |

`fitted-boxes` minus `gpseq`: -3.7 [-7.8, +0.1]. With one value per box, no advantage is shown over the
surrogate. The differences come from the separable and slightly coupled families. On the rotated and
other families, the complete cuts are not better than `fitted-boxes` (-0.9 and -2.8, the latter with an
interval below zero), `gpseq-start` or `uniform-start`. The second difference contains the information,
the splines that it allows and the predicted start, which are separated only in part by claims 3 and 4.

Three runs of `fitted-centre` and `fitted-boxes` also go below the reference of `frequencies` in 20
variables; they count as solved.
