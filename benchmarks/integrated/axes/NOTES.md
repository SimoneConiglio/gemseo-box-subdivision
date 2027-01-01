# Cuts along directions found in the gradients: exploratory

Done on problems already used, so this is a hypothesis and not a test.

- `directions.py`: 40 descents per problem, and the directions which diagonalize together 5
  Hessians made from differences of gradients, 5 (n + 1) gradients. "coupling" is the share of
  the squared Hessian out of its diagonal at 20 other points.
- `axes_run.py <pilot> <problem> <n> <seed> <intervals>`: the pilot in the directions found with
  3 of the 5 Hessians and kept if the other 2 confirm them, their cost counted. The box of the new
  variables encloses the domain; nothing forbids a point out of the domain, but such a point never
  counts as a solution.

The separable functions in rotated variables have their directions found. `cosine_rotated` is then
solved in 5 runs of 5 in 10 and in 20 variables. The three others are not solved with 10 intervals:
most calls are spent out of the domain, which needs linear constraints in the master and in the
sub-problems. Peaks and clusters have no such directions.

# Linear constraints, places of the planes, trajectories: steps 1 to 4 of `HANDOFF.md`

`oriented.py` (algorithm), `turning.py` (directions), `oriented_run.py` (runs, resumed from their
file), `table.py` (means, next to the stored pilots). Runs in `runs/`. These problems have been
used and the rules below were written while looking at them: hypotheses, not a test.

## Settings, written before the runs of steps 2 to 4

Development was done on single runs of the rotated functions, seeds 9401, 9402, 9404 and 9405.
A variant is `pilot:directions:planes`.

- `hess`: 5 Hessians as in `axes_run.py`. `seq`: Hessians until the last one confirms the others,
  the axes kept when it does not. `traj`: a multistart until its last descent does, all its calls
  kept as data, within a quarter of the budget.
- `10`: ten equal intervals. `wells`: planes at the barriers of the fitted profile higher than its
  error, known from the gradients of other descents; ten equal intervals in a direction where the
  profile explains less than half of them. Done again each time the gradients are 1.5 times more.
- `shape`: the master uses the convex envelope of the profile in an interval, not only its minimum,
  so that the point expected in a region is in the domain.
- `probe`: gradients alone at random points, 50, then twice as many until the profiles explain 95 %.
- `gibbs`: a master with one cut is solved by an annealing, not by HiGHS within 3 s.
- `profile`: a control without region nor cut, descents from the least point of the profiles.

The variant `fitted:seq:wells+shape+probe+gibbs` runs on every problem; the others, which remove one
part each, on the rotated functions. A run ends when its problem is solved, for the optima known.

## A second version, written after 200 runs of the first

- In `fourier`, 10 variables, seed 9402, the region of the optimum was chosen, left after its six
  points at 0.042 of the optimum, and never taken again: only regions held by their planes, and far
  from better points, were. Planes at the barriers make a region a well, so that distance no longer
  tells. `finish`: a region is descended in too if the profiles expect better there than the best
  point. The budget is also spent when no new region is proposed: three runs had stopped early.
- `coordinate` (rival): the search one variable at a time of `PROTOCOL2.md`, along the directions.
- The runs of the first version stay as they are, in `runs/step4.jsonl`.
