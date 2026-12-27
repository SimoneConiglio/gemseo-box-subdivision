# Solvers of the literature as the master of the bi-level formulation

`benchmarks/master_solvers.py`; environment: `setup.sh <directory> <repository>`.

## Trial, written before its runs

- 10 variables, 10 intervals, 2500 equivalent evaluations; `rastrigin_shifted`,
  `ackley_shifted`, `griewank_shifted`, `styblinski_tang_rotated`; seeds 10001 to
  10005, never used.
- Common to all: the 20 covering boxes, 10 iterations per box, the final local
  optimization of 10 evaluations per variable. Only the choice of the boxes differs.
- Solvers with their default settings: NOMAD 4.6.0, RBFOpt 4.3.0 (Bonmin, Ipopt),
  CASMOPOLITAN (settings of its script on categorical problems), SMAC 2.4.1
  (random forest), CMA-ES with margin (cmaes 0.13.1). NOMAD and CMA-ES start from
  the best covering box, the others receive the 20 boxes and their values.
- References: `gp` (the surrogate master, frozen), `gpseq` (the same surrogate, one
  box at a time, as the solvers above), `oa` (the outer approximation), `randomtr`
  (random box of the trust region), `uniform` (random box).
- Purpose: check the solvers and select those of the full comparison. Mean ranks
  over the 20 runs, values within 1e-6 being ties. No statistical claim.

Checks before the runs: the values of the 20 covering boxes are identical in the
loop of the package and in the driver; `gp` reproduces a recorded run exactly.

Added during the trial, after 167 runs and before any comparison of the solvers.

- 11 runs failed: the tolerances of GEMSEO on the loop over the boxes, and a budget
  spent inside a gradient, were not handled by the driver. Both are corrected, and
  only the runs without a result are launched again.
- The same tolerances, and the stop after 20 iterations without progress, end the
  loop of the package before its budget: `gp` stops below 2300 evaluations in 10
  runs of 20, most often once the optimum is found. The variants `gpfull` and
  `oafull` ignore both, so as to spend the budget as the solvers do.

## Outcome of the trial (`trial-report.txt`, written by `report_trial.py`)

240 runs, 20 per solver. Mean rank and runs reaching the optimum: RBFOpt 3.60, 13;
`gpfull` 3.95, 13; `gpseq` 4.00, 13; `gp` 4.05, 12; NOMAD 5.00, 10; CASMOPOLITAN 5.78,
8; CMA-ES with margin 6.80, 3; `oafull` 8.20, 1; `oa` 8.47, 1; `randomtr` 8.50, 1; SMAC
8.88, 1; `uniform` 10.78, 0. Median time of CASMOPOLITAN: 16 minutes per run, against
15 to 36 s for RBFOpt, NOMAD and the surrogate master. The surrogate master was tuned
on some of these functions with other seeds; the solvers have their default settings.
Seed 10002 of CASMOPOLITAN on `rastrigin_shifted` failed in its session, before the
correction of the driver, and was run again.
