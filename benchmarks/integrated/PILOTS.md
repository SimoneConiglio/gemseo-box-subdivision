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
