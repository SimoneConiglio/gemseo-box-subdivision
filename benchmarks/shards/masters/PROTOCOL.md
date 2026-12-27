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
