# Oriented cuts: what to investigate, and from where

## The question

The outer approximation with fitted cuts (`fitted`) solves the separable problems and loses its
advantage when the variables are coupled. Two causes are suspected: the cuts follow the axes, and
their number (10) is the same for every problem. The idea of the author of the study:

1. run a multistart and keep the trajectory of every start;
2. from them, place planes with free normals and a variable spacing, by an optimization problem;
3. let the same driver choose the region, with sub-problems under linear constraints.

## What is known (read `NOTES.md` here, `../PILOTS.md`, `../PROTOCOL2.md`, `../NOTES.md`)

- Isolating each known basin is not enough: 40 descents end in 34 to 40 distinct minima on the
  sums, rotated or not, and the minimum of a region already visited is known. The gain is in the
  regions without a trajectory, which needs planes shared by many regions.
- The directions which diagonalize a few Hessians, made from differences of gradients, recover the
  rotations. They do not exist for the peaks and the clusters. The beams were not measured.
- In these directions, `cosine_rotated` is solved in 5 runs of 5 (10 and 20 variables). The other
  three are not with 10 intervals: 60 to 73 % of the calls are out of the domain. With 25 intervals
  `gramacy_rotated` in 10 variables goes from 0 to 40 %, `cosine_rotated` in 20 from 100 to 40 %.
- The same functions along the axes (class A) are all solved: this is the level to aim at.

## Steps, in this order, each one measured before the next

1. Linear constraints of the domain: in the master (a region which does not meet the domain must
   not be chosen) and in the sub-problems and the descents (no call out of the domain).
2. Number and places of the planes along each direction, from the fitted profile: as few planes as
   possible which separate its wells. One rule for every problem, no value set for one of them.
3. Directions estimated from the trajectories of the multistart instead of separate Hessians, if
   this costs fewer calls. The axes are kept when the coupling does not decrease.
4. Runs on the four rotated functions, then the beams (`axes_run.py` does not handle them yet), then
   class A, peaks and clusters, to check that nothing is lost there.

Compare with `fitted` along the axes, `uniform` and `gpseq` in the same directions, and the
stored runs `../pilots.jsonl.gz`. Budget 2500 calls, one for a value and one for a gradient, the
cost of the directions and of the multistart included. Seeds 9401 to 9405.

These problems have been used: everything found here is a hypothesis. The test on new problems, by
families fixed beforehand, comes later and only with the agreement of the author.

Prior work to read before any claim of novelty: LA-MCTS, decision trees with oblique splits,
multi-level single linkage, and the partially separable or additive models in rotated variables.

## Setup

Work in this repository on the branch `feat/oriented-cuts`, started from `feat/integrated-cuts`. The
runs use the package sources of `fix/scaled-master` (fccecd3):

```bash
git fetch origin fix/scaled-master && git worktree add ../scaled FETCH_HEAD
# Python 3.12: gemseo 6.3.3, gemseo-bilevel-outer-approximation 0.1.1, gemseo-mma 4.0.0,
# gemseo-benchmark 4.0.1, numpy 2.3.3, scipy 1.15.2, ortools 9.15.6755
export PYTHONPATH=../scaled/src:. OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 PYTHONHASHSEED=0
python -W ignore benchmarks/integrated/axes/axes_run.py fitted cosine_rotated 10 9401 10
# expected: area 68.04, solved 100, out 708
```

A run takes 10 to 70 s. `axes_run.py` adds the sources; `summary.py runs.txt` prints the means.

## Rules of the study

- Every result is reported as it is; no criterion is changed after the results.
- Fixes must come from a cause and apply to every problem; no fix for one function.
- `fitted` uses every value and gradient while the other pilots receive one value per box: to be
  stated with every comparison.
- No global optimum is claimed for a topology optimization.
