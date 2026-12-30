# Cuts fitted to every value and gradient: development notes

Aim, set by the user: an outer approximation better than the other methods on the area under
the data profile, the problems solved and the number of calls, on all the problems.

Work in progress, on development seeds (7001 and following) only. Nothing here is a result.

- A cut is linear in the one-hot vector. Its coefficient for an interval of a variable is no
  longer the slope at the solution of the box times the distance, but the change of a
  function of this variable, a spline fitted to all the values and gradients computed in the
  boxes, or a coefficient per interval fitted to the values of the boxes.
- Integrating the gradients alone fails on Rastrigin: they gather at the bottoms of the basins.
- The cuts differ by their smoothness and their locality; the one that predicted the last
  boxes best is used first.
- 10 of the 24 analytic problems are sums of functions of one variable, which
  favours this form of cut. To be said with any result.

## Round 1, seeds 7001 and 7002, 32 problems, 2500 calls

Solved: 1e-4 of the optimum, or 1 % of the best amplitude known for the beams. The area is that
under the data profile, linear in the calls. Runs solved and area, all problems:

| Method | Solved | Area |
| --- | --- | --- |
| cuts, four smoothnesses and five boxes at a time | 54.7 % | 33.4 |
| cuts, finer windows when the search stalls | 56.2 % | 32.0 |
| Gaussian process, frozen | 60.9 % | 34.4 |
| `multistart` | 23.4 % | 16.2 |
| `dirmin_paired` | 28.1 % | 20.9 |
| `cmaes` | 17.2 % | 5.3 |
