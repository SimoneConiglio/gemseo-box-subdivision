# Which pilot should choose the boxes?

Written before the runs below. Known when it was written: the results of `PROTOCOL2.md` on the
same problems and seeds, for the outer approximation, the surrogate master and the methods without
boxes; and one trial run of each pilot (Rastrigin, 10 variables, seed 7001), made to check the
script. No setting of a pilot is chosen from a result.

## Rules

- `pilots.py`: everything is common except the pilot (ten intervals, one cover of the intervals,
  six points of SLSQP in a box, the descents without bounds, 2500 calls).
- Pilots: `fitted` (outer approximation with fitted cuts), `classic` (outer approximation with
  post-optimal sensitivities and Hamming correction), `gpseq` (surrogate master), `near` (random
  box near the best one), `uniform` (random box), `nomad`, `rbfopt`, `casmopolitan`, `smac`,
  `cmawm`, `smtint`, `smtgower`, `smtehh`.
- Problems of classes A and B of `PROTOCOL2.md`, seeds 9401 to 9405: 160 runs per pilot. A pilot
  whose trial run lasts more than ten minutes is run on the problems in 10 variables or less only,
  and compared with `fitted` on these problems.
- A run is solved, and the area computed, as in `PROTOCOL2.md`. Each pilot against `fitted`, class
  by class: differences paired by run, bootstrap over the problems. The intervals are at the level
  1 - 0.05/12, for the twelve comparisons.
- `fitted` against `uniform` and `near` tells whether the choice of the boxes matters at all.
- Every outcome is reported, failed or stopped runs included.

## Durations, before the comparison

One trial run each, seconds: `smtint` 1518, `smtgower` 958, `smtehh` 618, `smac` 207, `gpseq` 146,
the others less than 40; `casmopolitan` was stopped at 3000. By the rule above, SMT and
Casmopolitan are run in 10 variables or less only.

## Two remarks made during the runs, after 1349 of them

- Seven runs of `nomad` ended with a crash of NOMAD once the budget was spent, because it does not
  catch the exception of the end of the budget. `pilots.py` now raises an ordinary error, and these
  seven runs are repeated. The choice of the boxes is not concerned.
- Not only the choice of the boxes differs between `fitted` and the others: its models use every
  value and gradient computed in the boxes, where the other pilots receive one value per box, and
  it starts the descent in a box from the best predicted point instead of the center.

## Runs in other sessions

SMT and Casmopolitan are run with `run_pilots_part.sh`, one part per seed, 16 problems of 9 or 10
variables. A run of Casmopolitan is stopped after 6900 s, one of SMT after 3500 s. The
runs stopped are counted and left out of the scores, with `fitted` compared on the same runs.

## Outcome of the nine faster pilots

1620 runs, none failed, all with 2500 calls; the seven runs of `nomad` are repeated. The 180 runs of a
pilot include 20 on the problems turned by an angle, left out of the scores.

- Class A: `fitted` is better than every other pilot, for the area and for the runs solved.
- Class B: no difference is shown with any pilot, `uniform` and `near` included: the choice of the
  boxes is not shown to matter there. The intervals are wide, and equality is not shown either.
- Control: `fitted` has here an area of 66.1 and 34.0, against 64.2 and 31.8 for the package.

```text

CLASS A, 60 runs: area, solved, calls | fitted minus pilot: area, solved
  fitted         60   66.1   86.7    847 |   +0.0 [+0.0, +0.0]    +0.0 [+0.0, +0.0]
  gpseq          60   19.4   33.3   2016 |  +46.7 [+21.9, +67.1]   +53.3 [+6.7, +98.3]
  near           60    8.8   21.7   2279 |  +57.3 [+30.0, +74.0]   +65.0 [+25.0, +100.0]
  rbfopt         60    4.8   13.3   2381 |  +61.4 [+30.5, +84.9]   +73.3 [+33.3, +100.0]
  uniform        60    3.9    6.7   2403 |  +62.2 [+32.4, +81.6]   +80.0 [+41.7, +100.0]
  classic        60    2.8   10.0   2430 |  +63.3 [+31.4, +85.1]   +76.7 [+40.0, +100.0]
  nomad          60    2.6    5.0   2434 |  +63.5 [+31.4, +85.0]   +81.7 [+43.3, +100.0]
  smac           60    0.9    3.3   2479 |  +65.3 [+29.8, +89.2]   +83.3 [+43.3, +100.0]
  cmawm          60    0.4    1.7   2489 |  +65.7 [+32.4, +90.0]   +85.0 [+45.0, +100.0]

CLASS B, 100 runs: area, solved, calls | fitted minus pilot: area, solved
  fitted        100   34.0   52.0   1649 |   +0.0 [+0.0, +0.0]    +0.0 [+0.0, +0.0]
  gpseq         100   33.7   52.0   1658 |   +0.4 [-8.1, +7.7]    +0.0 [-15.0, +20.0]
  cmawm         100   32.6   44.0   1686 |   +1.5 [-11.7, +13.7]    +8.0 [-15.0, +35.0]
  rbfopt        100   32.4   50.0   1689 |   +1.6 [-4.0, +5.9]    +2.0 [-9.0, +15.0]
  near          100   32.2   45.0   1695 |   +1.8 [-8.9, +12.2]    +7.0 [-12.0, +30.0]
  uniform       100   32.0   47.0   1699 |   +2.0 [-8.1, +13.0]    +5.0 [-16.0, +29.0]
  classic       100   30.7   45.0   1732 |   +3.3 [-5.9, +11.2]    +7.0 [-10.0, +26.0]
  smac          100   29.8   44.0   1754 |   +4.2 [-4.3, +14.4]    +8.0 [-12.0, +32.0]
  nomad         100   27.8   40.0   1804 |   +6.2 [-3.5, +15.3]   +12.0 [-8.0, +31.0]
```

## Outcome of SMT, in 9 or 10 variables

240 runs, none failed nor stopped. Every pilot on the same 80 runs; only the comparisons of the three
SMT pilots with `fitted` were planned on this subset.

- Class A: `fitted` is better for the area than the three of them; for the runs solved, this is not
  shown against `smtgower`.
- Class B: `fitted` is better than `smtgower` for the area; no difference is shown with `smtint`,
  and the interval of `smtehh` touches 0.

```text

CLASS A, 60 runs: area, solved, calls | fitted minus pilot: area, solved
  fitted         30   73.5   90.0    662 |   +0.0 [+0.0, +0.0]    +0.0 [+0.0, +0.0]
  smtgower       30   29.6   53.3   1759 |  +43.9 [+23.1, +66.1]   +36.7 [-10.0, +90.0]
  gpseq          30   25.5   40.0   1863 |  +48.0 [+24.2, +70.5]   +50.0 [+3.3, +96.7]
  smtehh         30   21.6   33.3   1961 |  +51.9 [+29.6, +76.5]   +56.7 [+6.7, +100.0]
  near           30   15.8   33.3   2106 |  +57.8 [+38.3, +76.9]   +56.7 [+6.7, +100.0]
  smtint         30   14.6   33.3   2135 |  +58.9 [+38.9, +77.0]   +56.7 [+6.7, +100.0]
  rbfopt         30    9.1   20.0   2272 |  +64.4 [+40.9, +84.3]   +70.0 [+23.3, +100.0]
  uniform        30    7.8   13.3   2305 |  +65.7 [+43.6, +80.5]   +76.7 [+46.7, +100.0]
  classic        30    5.6   20.0   2360 |  +67.9 [+43.2, +83.6]   +70.0 [+33.3, +100.0]
  nomad          30    5.2   10.0   2369 |  +68.3 [+44.6, +81.9]   +80.0 [+53.3, +100.0]
  smac           30    1.7    6.7   2457 |  +71.8 [+43.6, +89.2]   +83.3 [+53.3, +100.0]
  cmawm          30    0.9    3.3   2478 |  +72.6 [+45.6, +91.4]   +86.7 [+56.7, +100.0]

CLASS B, 100 runs: area, solved, calls | fitted minus pilot: area, solved
  fitted         50   44.9   64.0   1376 |   +0.0 [+0.0, +0.0]    +0.0 [+0.0, +0.0]
  gpseq          50   44.0   60.0   1400 |   +0.9 [-1.4, +5.0]    +4.0 [+0.0, +12.0]
  smtint         50   43.8   64.0   1406 |   +1.2 [-2.9, +5.7]    +0.0 [-12.0, +16.0]
  rbfopt         50   43.3   60.0   1418 |   +1.7 [-6.4, +7.8]    +4.0 [-8.0, +24.0]
  smtehh         50   40.1   58.0   1497 |   +4.8 [+0.0, +13.2]    +6.0 [+0.0, +20.0]
  near           50   38.9   52.0   1527 |   +6.0 [-1.0, +18.1]   +12.0 [+0.0, +32.0]
  smtgower       50   38.1   54.0   1547 |   +6.8 [+1.0, +15.5]   +10.0 [+0.0, +26.0]
  classic        50   38.0   54.0   1551 |   +7.0 [+0.3, +17.1]   +10.0 [+0.0, +26.0]
  smac           50   37.4   48.0   1566 |   +7.6 [+0.0, +22.4]   +16.0 [+0.0, +44.0]
  uniform        50   37.1   50.0   1573 |   +7.9 [-0.7, +23.1]   +14.0 [+0.0, +40.0]
  cmawm          50   36.5   48.0   1586 |   +8.4 [+0.3, +23.6]   +16.0 [+0.0, +44.0]
  nomad          50   35.3   48.0   1618 |   +9.6 [+1.6, +21.5]   +16.0 [+0.0, +38.0]
```

## Outcome of Casmopolitan, in 9 or 10 variables

80 runs; 74 in the separate sessions, the last six of seed 9405 on another machine with the same
code, libraries and time limit. `fourier_coupled`, seed 9405, gave no result: it failed twice with
`NotPSDError` (a covariance matrix no longer positive definite, in Casmopolitan), then was stopped by
the limit of 6900 s. It is counted as unsolved with an area of 0. Left out, class A is 23.9 and
41.4 %, and the differences are +48.6 [+26.0, +67.5] and +47.5 [+4.2, +93.3].

- Class A: `fitted` is better for the area and for the runs solved.
- Class B: no difference is shown.

```text
CLASS A, 60 runs: area, solved, calls | fitted minus pilot: area, solved
  fitted         30   73.5   90.0    662 |   +0.0 [+0.0, +0.0]    +0.0 [+0.0, +0.0]
  casmopolitan   30   23.1   40.0   1923 |  +50.4 [+29.9, +67.5]   +50.0 [+6.7, +93.3]
CLASS B, 100 runs: area, solved, calls | fitted minus pilot: area, solved
  fitted         50   44.9   64.0   1376 |   +0.0 [+0.0, +0.0]    +0.0 [+0.0, +0.0]
  casmopolitan   50   37.9   52.0   1554 |   +7.1 [-3.5, +23.1]   +12.0 [+0.0, +28.0]
```

## By family of problems: exploratory, drawn after the results

Runs solved (%). "Best other" is the best of the other pilots in each row; those of SMT and
Casmopolitan were run in 9 or 10 variables only.

| family | variables | fitted | best other | uniform |
|---|---|---|---|---|
| separable (class A, 1 to 5) | 10 | 100 | smtgower 52 | 16 |
| | 20 | 100 | gpseq 32 | 0 |
| 10 % of coupling (class A, 6) | 10 | 40 | smtgower 60 | 0 |
| | 20 | 0 | 0 | 0 |
| rotated (class B, 1 to 4) | 10 | 20 | rbfopt, smtint 25 | 0 |
| | 20 | 10 | gpseq 25 | 0 |
| peaks, clusters, beams | 9-10 | 93 | smtint 90 | 83 |
| | 18-20 | 60 | uniform 73 | 73 |

These families were not planned. They are a hypothesis for a test on new problems, not a result.
