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
