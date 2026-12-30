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
- 12 of the 24 analytic problems are sums of functions of one variable, or close to it, which
  favours this form of cut. To be said with any result.
