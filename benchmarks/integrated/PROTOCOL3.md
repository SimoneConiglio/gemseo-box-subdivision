# Third test: where the fitted outer approximation works, by families fixed beforehand

Written on 1 January 2027, before any run of a method on these problems. The families found in
`PILOTS.md` were drawn after the results; this test confirms or refutes them on new problems.

## Problems (`families.py`)

32 problems in 10 and 20 variables (9 and 18 for the cluster, 10 and 19 for the network), 5 seeds
(9501 to 9505): 320 runs per method.

- `separable`: sums of eight functions of one variable, none used before, each variable shifted.
- `slight`: the same eight, four of them in variables turned by at most 5 degrees, four with a
  coupling between neighbours carrying 3 % of the variance.
- `rotated`: the same eight in fully rotated variables.
- `other`: Morse cluster, sensor positions, coupled rotors, sum of sines fitted in frequency and
  phase, small network, phases of an antenna array, two beams at a new frequency (3.6).

Checked before any run (`check_families.py`, `families_check.txt`): gradients, optimal values, and
the share of the squared Hessian out of its diagonal at random points, which is 0 for `separable`,
0.0001 to 0.012 for `slight`, 0.45 to 0.90 for `rotated` and 0.15 to 0.71 for `other`. A problem
with fewer than 10 distinct minima over 200 descents is not multimodal and is replaced: one was (a
sum of wells with heavy tails, replaced by the antenna). The optimum is known for `separable`,
`rotated` and the turned half of `slight`; otherwise the reference is the best value of all runs.

## Methods, 2500 calls, one for a value and one for a gradient

- `oa`: the outer approximation with fitted cuts of the package, `fix/scaled-master` (fccecd3), ten
  intervals, settings of the earlier tests, unchanged.
- `coordinate10`, `coordinate20` (a search one variable at a time), `gp` (the surrogate master),
  `multistart`, `dirmin_paired`, each with both versions of SLSQP, and `ipop_cmaes`. The version
  with the larger overall area on this test is compared, which favours the rivals.
- In the common frame of `pilots.py`: `fitted`, `gpseq`, `near`, `uniform`, `classic`, `rbfopt`,
  `nomad`, `cmawm`, `smac`. SMT and Casmopolitan are left out for their duration. `fitted` uses every
  value and gradient, the other pilots one value per box.

## Claims, each one kept or given up as it is written

Area under the data profile, and runs solved within 1e-4 max(1, |f*|), or 1 % of the amplitude for
the beams. Intervals at 95 % by a bootstrap over the problems, the three forms of one function and
the two dimensions together. "Overall" is the mean of the four families.

1. `separable`: `oa` is better for the area than every method except the coordinate search, and not
   inferior to the latter by more than 5 points.
2. `slight`: `oa` is better for the area than the coordinate search.
3. `rotated` and `other`: `oa` is not inferior for the area to any method by more than 5 points. The
   former tests make this doubtful against `multistart` on `other`.
4. Overall: `oa` is better for the area than every method.

Each claim requires all its comparisons, so that no correction of the level is needed. The pilots
are compared with `fitted` at the level 1 - 0.05/8 without a claim. A run without result within
1500 s, tried twice, counts as not solved with an area of 0. The analysis is `analyse_families.py`.

# Outcome

Main methods, 3840 runs of 3840, none without result (`families_main.jsonl.gz`). The pilots are still
running: where the optimum is not known (coupled half of `slight`, most of `other`) the reference is
the best value of all runs, so that these figures may still move. The analysis is printed by
`analyse_families.py`.

Area / runs solved (%), best version of each method:

| | separable | slight | rotated | other | overall |
|---|---|---|---|---|---|
| `oa` | 83.2 / 100 | 55.7 / 78 | 9.1 / 20 | 44.5 / 60 | 48.2 / 64 |
| `coordinate10` | 80.9 / 96 | 58.6 / 78 | 0.5 / 1 | 40.3 / 61 | 45.1 / 59 |
| `gp` | 30.5 / 68 | 25.2 / 58 | 5.6 / 13 | 43.6 / 64 | 26.2 / 50 |
| `dirmin_paired` | 19.9 / 31 | 26.8 / 38 | 0.5 / 6 | 42.7 / 55 | 22.5 / 33 |
| `multistart` | 5.4 / 9 | 9.9 / 18 | 3.8 / 5 | 45.2 / 64 | 16.1 / 24 |
| `ipop_cmaes` | 4.7 / 8 | 7.6 / 13 | 4.3 / 9 | 4.2 / 13 | 5.2 / 10 |

Differences of area, `oa` minus the method, 95 %:

| | separable | slight | rotated | other | overall |
|---|---|---|---|---|---|
| `coordinate10` | +2.4 [-4.6, +10.3] | -2.8 [-9.4, +2.2] | +8.6 [+1.6, +17.4] | +4.2 [-9.4, +18.4] | +3.1 [-2.1, +8.0] |
| `gp` | +52.8 [+44.2, +61.4] | +30.5 [+20.4, +40.2] | +3.5 [+0.9, +6.0] | +0.9 [-3.4, +4.8] | +21.9 [+18.6, +25.7] |
| `multistart` | +77.8 [+72.5, +83.6] | +45.8 [+26.1, +65.0] | +5.3 [-0.9, +12.9] | -0.7 [-8.2, +6.5] | +32.1 [+25.0, +39.3] |
| `dirmin_paired` | +63.4 [+48.9, +76.0] | +29.0 [+7.4, +50.4] | +8.7 [+1.4, +17.5] | +1.8 [-18.4, +19.7] | +25.7 [+16.6, +35.6] |
| `ipop_cmaes` | +78.6 [+72.3, +85.4] | +48.1 [+29.1, +66.0] | +4.8 [+0.2, +11.3] | +40.4 [+22.0, +57.1] | +43.0 [+35.3, +50.3] |

1. **Kept.** `separable`: better than every method except the coordinate search, not inferior to it.
2. **Given up.** `slight`: not shown better than the coordinate search, whose mean is higher.
3. **Given up as a whole.** It holds on `rotated`, where however `oa` solves 20 % of the runs only; on
   `other` it is not shown against the coordinate search, `multistart` and `dirmin_paired`.
4. **Given up.** Overall: better than every method except the coordinate search, +3.1 [-2.1, +8.0];
   it is not inferior to that one by more than 5 points.
