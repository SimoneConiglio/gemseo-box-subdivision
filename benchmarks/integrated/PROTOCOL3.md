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
