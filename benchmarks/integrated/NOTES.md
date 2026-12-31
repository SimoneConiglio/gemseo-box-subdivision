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

## Rounds 2 to 5, same seeds and problems

Changes kept: coefficients per interval with the penalty chosen by leave-one-out error; a cut
lowered by its own standard deviation as second probe; bounds released only when the master
stalls; one initial cover (10 boxes); one trust region per cut, in number of variables changed.
High values are weighted down instead of capped, which distorted the fit.

| Variant | Solved | Area |
| --- | --- | --- |
| round 3, no trust region, 10 points per box | 51.6 % | 34.6 |
| round 4, trust region, 10 points | 50.0 % | 34.2 |
| round 4, trust region, 6 points | 53.1 % | 38.7 |
| round 5, 4 points | 50.0 % | 38.0 |
| round 5, 6 points, releases and boxes rewarded equally at the start | 56.2 % | 40.0 |
| round 5, 3 points, second lowered cut (63 runs of 64) | 44.4 % | 36.7 |
| Gaussian process, frozen | 60.9 % | 34.4 |

Never solved by any method: Michalewicz, rotated Rastrigin, rotated Styblinski-Tang 20.

A run of round 5 (Rastrigin 10, seed 7001, 3 points) never ended: the trust region was down to
one variable, every box within it was known, no box was proposed and the radius never changed.
The radius now grows until a new box is found. Rounds 4 and 5 were run before this correction.

Rounds 2 to 5 were compared on two seeds, so differences of a few points are not reliable, and
the settings were chosen on them, so they are optimistic. Round 6 uses three seeds.

## Rounds 6 to 8, seeds 7001 to 7003, after the correction of the endless loop

Common settings: 6 points per box, two lowered cuts, trust region, releases and boxes rewarded
equally at the start. 96 runs per variant.

| Variant | Solved | Area | Analytic area | Beam area |
| --- | --- | --- | --- | --- |
| common settings (round 6) | 55.2 % | 39.6 | 45.4 | 22.2 |
| unreliable cuts skipped (7) | 52.1 % | 38.0 | 44.3 | 19.0 |
| skipped, and finer windows in the second half of the budget (7) | 58.3 % | 38.8 | 45.4 | 19.2 |
| the same, releases by gain per call (8) | 55.2 % | 37.9 | 44.6 | 17.8 |
| the same, distant descents at stalls (8) | 51.0 % | 36.8 | 42.6 | 19.2 |
| the same, both (8) | 52.1 % | 35.4 | 41.2 | 17.9 |
| Gaussian process, frozen | 59.4 % | 32.5 | 37.0 | 18.7 |
| `multistart` | 24.0 % | 16.6 | 14.6 | 22.6 |
| `dirmin_paired` | 29.2 % | 22.5 | 23.5 | 19.5 |

Rejected: the increasing transformation of the objective (tried on 12 cases, no gain), releases
by gain per call, distant descents. The last two were suggested by Griewank and Levy: they
repaired those cases when tried on a few of them, and lowered the results over all the problems.

These mechanisms are not specific to a function in the code, but they were chosen by looking at
the problems that failed. Fresh seeds alone would not test this: other problems are needed.

From here on, nothing is added: see `PROTOCOL.md`.
