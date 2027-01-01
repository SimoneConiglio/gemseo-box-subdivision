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

## Results

Area under the data profile / runs solved (%), 2500 calls, seeds 9401 to 9405, the cost of the
directions included. `fitted` and the profiles use every value and gradient, `uniform` and `gpseq`
one value per region.

| | rotated (40) | sums, A 1-5 (50) | weak coupling, A 6 (10) | peaks, clusters (20) | beams (40) |
|---|---|---|---|---|---|
| `fitted` along the axes, stored | 7.0 / 15 | 76.2 / 100 | 15.8 / 20 | 62.6 / 100 | 46.8 / 65 |
| best other pilot along the axes, stored | `gpseq` 11.7 / 22 | `gpseq` 22.0 / 38 | `gpseq` 6.4 / 10 | `rbfopt` 64.2 / 90 | `cmawm` 52.9 / 72 |
| first version | 78.3 / 98 | 87.3 / 96 | 6.7 / 10 | 62.9 / 90 | 42.7 / 62 |
| second version (`finish`) | 80.8 / 100 | 89.8 / 100 | 5.2 / 10 | 61.5 / 85 | 42.0 / 60 |
| no region nor cut (`profile`) | 69.4 / 85 | 86.2 / 98 | 0 / 0 | | |
| `gpseq` in the same directions, 10 intervals | 0.6 / 2 | | | | |
| one direction at a time (`coordinate`) | 53.5 / 90 | 77.2 / 100 | 27.8 / 40 | | |

One part added at a time, rotated functions, 40 runs each:

| | area / solved |
|---|---|
| step 1: Hessian directions, 10 intervals, domain in the master and the sub-problems | 25.8 / 32 |
| the same, regions drawn at random (`uniform`) | 3.5 / 5 |
| step 2: planes at the barriers of the profiles | 32.3 / 48 |
| and the shape of the profiles in the master | 54.4 / 78 |
| and gradients at random points | 78.3 / 98 |
| the last one with HiGHS, 3 s, instead of the annealing | 69.9 / 88 |
| step 3: directions from a multistart, without the gradients at random points | 19.1 / 35 |
| and with them | 18.9 / 38 |

- **Step 1** holds: no call out of the domain in any run.
- **Step 2** holds where the objective is a sum along the directions: 3 to 8 planes for most, 20 to
  28 for `shubert`. Nine runs of each of the two variants without random gradients stopped early,
  no new region being proposed (corrected by `finish` only), which lowers them.
- **Step 3 fails.** With 5 Hessians 55 or 105 calls are spent, with the sequential ones 33 to 87 on
  average, and the directions are exact. The multistart needs 309 to 793 calls; its directions are
  0.2 to 40 degrees off, or are not confirmed in 9 runs of 20 in 20 variables.
  Cause: the secants are usable at the bottom of a well only, where similar functions have nearly
  the same curvature in every direction (`cosine` is the extreme case), so that nothing tells the
  directions apart. The gradients of a descent also gather at the bottoms: 800 calls of descents
  explain less of the gradient elsewhere than 50 gradients at random points.
- **Step 4**: nothing is lost on the sums. The weak coupling is hardly solved: the profiles ignore it
  and the search stays at the optimum of the sum; but the same code along the axes solves 1 run of 10
  too, where the stored one solves 2, so that a loss is not shown. `coordinate` solves 4. The beams
  and the peaks gain nothing. There the
  Hessians and the random gradients cost 94 to 134 calls for a negative answer.
- The same code along the axes gives 45.7 / 65 on the beams, close to the stored 46.8 / 65. On
  `peaks`, 20 variables, it solves 1 run of 5 where the stored one solves 5; on ten more seeds 8 and
  7 (`runs/peaks-control.jsonl`): five seeds say nothing there.
- One run with HiGHS failed at first: the master accepts a region which touches the domain within
  1e-6, the sub-problem asked for 1e-7. The tolerance was widened and this run done again.
- `gpseq` is worse in the directions than along the axes: ten intervals there span 2.5 to 3.6 times
  the side of the domain.
- **What the regions bring**: the directions and the profiles do most. Without regions nor cuts
  `gramacy` is lost in 20 variables, but `shubert` is as good or better.

Limits: problems already used; the rules were written while looking at runs on them; four of the
rotated problems are exactly sums in rotated variables, the structure the method looks for. Nothing
here says how often it is met elsewhere: not in the beams, the peaks nor the clusters.

## Next, if the author agrees

1. Test on new problems by families fixed beforehand, with `coordinate` and `profile` among the rivals:
   they are the simplest explanations of the gain, and the first costs nothing to run.
2. Two Hessians decide whether the method applies: stop there when the coupling does not decrease,
   and keep the original algorithm, rather than spend 50 more gradients.
3. Give up the directions from the trajectories alone; keep the multistart as data only.
4. A coupling left constant by the Hessians could enter the master as a quadratic term (A 6).
