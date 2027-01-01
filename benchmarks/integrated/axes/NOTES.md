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
