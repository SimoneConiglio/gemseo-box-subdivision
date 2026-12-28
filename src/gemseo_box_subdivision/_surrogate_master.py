# Copyright 2026 Simone Coniglio
#
# This program is free software; you can redistribute it and/or
# modify it under the terms of the GNU Lesser General Public
# License version 3 as published by the Free Software Foundation.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
# Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with this program; if not, write to the Free Software Foundation,
# Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301, USA.
r"""A master minimizing a surrogate of the values of the boxes.

A box is a vector of interval indices, one per subdivided component, and its
value is the objective its sub-problem returns. The surrogate is a Gaussian
process over these indices, fitted to the values of the boxes solved. The next
box minimizes its lower confidence bound $\mu - \kappa \sigma$ over the boxes not
solved yet.

This minimization is itself an outer approximation, whose evaluations are free:
the slope of a cut for an interval is the change of the bound when one component
takes this interval, each cut is lowered by the least multiple of the Hamming
distance that puts it below every value of the bound known, and a mixed-integer
linear program minimizes the largest cut.

The master of ``gemseo-bilevel-outer-approximation`` keeps its loop over the
boxes; its initial design and its mixed-integer problem are replaced, only within
:func:`surrogate_master`. No random number is used.
"""

from __future__ import annotations

from contextlib import contextmanager
from typing import TYPE_CHECKING
from typing import Any

from gemseo_bilevel_outer_approximation.algos.opt.core.outer_approximation_optimizer import (  # noqa: E501
    OuterApproximationOptimizer,
)
from numpy import arange
from numpy import argsort
from numpy import array
from numpy import asarray
from numpy import concatenate
from numpy import cumsum
from numpy import diag
from numpy import diag_indices_from
from numpy import exp
from numpy import eye
from numpy import full
from numpy import inf
from numpy import int64
from numpy import linspace
from numpy import log
from numpy import maximum
from numpy import median
from numpy import minimum
from numpy import ndarray
from numpy import ones
from numpy import ravel
from numpy import real
from numpy import repeat
from numpy import sqrt
from numpy import unique
from numpy import zeros
from numpy.linalg import LinAlgError
from scipy.linalg import cho_factor
from scipy.linalg import cho_solve
from scipy.linalg import cholesky
from scipy.linalg import solve_triangular
from scipy.optimize import Bounds
from scipy.optimize import LinearConstraint
from scipy.optimize import milp
from scipy.optimize import minimize
from scipy.sparse import csr_matrix
from scipy.sparse import hstack

if TYPE_CHECKING:
    from collections.abc import Iterator
    from collections.abc import Sequence

_JITTER = 1e-8
"""The term added to the diagonal of the covariance matrix."""

_PRIOR = array([-1.0, 0.0, -1.0, -0.5, -0.5, -1.0, -4.0])
"""The centre of the prior of the logarithms of the hyperparameters.

They are the variances of the linear, additive and product terms, the lengths of
the additive and product terms, the variance of the quadratic term, and the noise.
"""

_PRIOR_DEVIATION = 3.0
"""The standard deviation of the prior."""

_BOUNDS = ((-6, 6), (-6, 6), (-6, 6), (-2.5, 2), (-2.5, 2), (-6, 6), (-9, 0))
"""The bounds of the logarithms of the hyperparameters."""

_MAX_LIKELIHOOD_ITERATIONS = 15
"""The iterations maximizing the likelihood, from the previous optimum."""

_MAX_CUT_ITERATIONS = 5
"""The mixed-integer programs solved to choose a box."""

_NODE_LIMIT = 50
"""The nodes of each of these programs."""

_RELATIVE_GAP = 0.02
"""The relative gap at which each of these programs stops."""


class IntervalSurrogate:
    """A Gaussian process over the interval indices, fitted by likelihood."""

    def __init__(self, sizes: Sequence[int]) -> None:
        """
        Args:
            sizes: The number of intervals of each component.
        """  # noqa: D205, D212
        self.sizes = array(sizes, dtype=int)
        self.n = len(self.sizes)
        width = int(self.sizes.max())
        # The intervals of a component are spread over [-1, 1], whatever their
        # number; a table is padded where a component has fewer intervals.
        self.__grid = zeros((self.n, width))
        self.__distance = zeros((self.n, width, width))
        for j, size in enumerate(self.sizes):
            grid = linspace(-1, 1, size) if size > 1 else zeros(1)
            self.__grid[j, :size] = grid
            self.__distance[j, :size, :size] = abs(grid[:, None] - grid[None])
        self.__theta = None
        self.mean = 0.0
        self.deviation = 1.0

    def __coordinates(self, boxes: ndarray) -> ndarray:
        """Return the coordinates of boxes, one per row."""
        return self.__grid[arange(self.n), boxes]

    @staticmethod
    def __matern(r: ndarray, variance: float = 1.0) -> ndarray:
        """Return the Matérn 5/2 covariance at scaled distances."""
        return variance * (1 + r + r * r / 3) * exp(-r)

    def __covariance(self, theta: ndarray, a: ndarray, b: ndarray) -> ndarray:
        """Return the prior covariance between two sets of boxes."""
        n = self.n
        xa, xb = self.__coordinates(a), self.__coordinates(b)
        pairs = [(a[:, j][:, None], b[:, j][None]) for j in range(n)]
        # The covariances of the intervals of a component, then those of the boxes.
        tables = self.__matern(sqrt(5) * self.__distance / exp(theta[3]))
        additive = sum(table[pair] for table, pair in zip(tables, pairs, strict=True))
        squared_distance = (
            sum(
                table[pair] ** 2
                for table, pair in zip(self.__distance, pairs, strict=True)
            )
            / n
        )
        covariance = exp(theta[0]) * (1 + xa @ xb.T / n)
        covariance = covariance + exp(theta[1]) * additive / n
        covariance = covariance + exp(theta[5]) * ((xa**2) @ (xb**2).T / n)
        return covariance + self.__matern(
            sqrt(5 * squared_distance) / exp(theta[4]), exp(theta[2])
        )

    def __variance(self, theta: ndarray, boxes: ndarray) -> ndarray:
        """Return the prior variance of boxes."""
        squares = self.__coordinates(boxes) ** 2
        return (
            exp(theta[0]) * (1 + squares.sum(1) / self.n)
            + exp(theta[1])
            + exp(theta[5]) * (squares**2).sum(1) / self.n
            + exp(theta[2])
        )

    def fit(self, boxes: ndarray, values: ndarray, optimize: bool) -> None:
        """Fit the surrogate to the values of boxes.

        Args:
            boxes: The interval indices of the boxes, one box per row.
            values: The values of the boxes.
            optimize: Whether to maximize the likelihood; otherwise keep the
                hyperparameters of the previous fit, if any.
        """
        self.__boxes = boxes
        # The values far above the median carry no information on the minimum.
        middle = median(values)
        cap = middle + 2 * max(middle - values.min(), 1e-12)
        values = minimum(values, cap)
        self.mean, self.deviation = values.mean(), max(values.std(), 1e-12)
        scaled = (values - self.mean) / self.deviation

        def factorize(theta: ndarray) -> ndarray:
            covariance = self.__covariance(theta, boxes, boxes)
            covariance[diag_indices_from(covariance)] += exp(theta[6]) + _JITTER
            return covariance

        def compute_loss(theta: ndarray) -> float:
            try:
                lower = cholesky(factorize(theta), lower=True, check_finite=False)
            except LinAlgError:
                return 1e10
            residual = solve_triangular(lower, scaled, lower=True, check_finite=False)
            penalty = 0.5 * (((theta - _PRIOR) / _PRIOR_DEVIATION) ** 2).sum()
            return 0.5 * residual @ residual + log(diag(lower)).sum() + penalty

        if self.__theta is None or optimize:
            self.__theta = minimize(
                compute_loss,
                _PRIOR if self.__theta is None else self.__theta,
                method="L-BFGS-B",
                bounds=_BOUNDS,
                options={"maxiter": _MAX_LIKELIHOOD_ITERATIONS},
            ).x
        self.__factor = cho_factor(
            factorize(self.__theta), lower=True, check_finite=False
        )
        self.__weights = cho_solve(self.__factor, scaled)

    def predict(self, boxes: ndarray, weight: float = 0.0) -> ndarray:
        """Return the lower confidence bound of the values of boxes.

        Args:
            boxes: The interval indices of the boxes, one box per row.
            weight: The weight of the standard deviation subtracted from the mean.

        Returns:
            The bounds, in the units of the values.
        """
        covariance = self.__covariance(self.__theta, boxes, self.__boxes)
        bound = covariance @ self.__weights
        if weight:
            w = solve_triangular(
                self.__factor[0], covariance.T, lower=True, check_finite=False
            )
            variance = self.__variance(self.__theta, boxes) - (w * w).sum(0)
            bound = bound - weight * sqrt(maximum(variance, 0))
        return self.mean + self.deviation * bound


def create_covering_boxes(start: ndarray, sizes: ndarray, n_covers: int) -> ndarray:
    """Return the starting box and boxes covering every interval.

    A cover is a Latin design: where all components have the same number of
    intervals, it visits each of them once. The orders are the ranks of a
    Kronecker sequence, shifted cyclically so that the first box is the starting
    one.

    Args:
        start: The interval indices of the starting box.
        sizes: The number of intervals of each component.
        n_covers: The number of covers.

    Returns:
        The interval indices of the distinct boxes, one box per row.
    """
    primes: list[int] = []
    candidate = 2
    while len(primes) < len(start):
        if all(candidate % prime for prime in primes):
            primes.append(candidate)
        candidate += 1
    width = int(sizes.max())
    boxes = []
    for cover in range(n_covers):
        k = arange(1 + cover * width, 1 + (cover + 1) * width)[:, None]
        ranks = argsort(argsort((k * sqrt(array(primes))) % 1.0, axis=0), axis=0)
        boxes.append((start + ranks - (0 if cover else ranks[0])) % sizes)
    boxes = concatenate(boxes)
    _, first = unique(boxes, axis=0, return_index=True)
    return boxes[sorted(first)]


def _create_neighbours(box: ndarray, sizes: ndarray) -> ndarray:
    """Return the boxes differing from a box by one component."""
    changes = [(j, i) for j, m in enumerate(sizes) for i in range(m) if i != box[j]]
    neighbours = repeat(box[None], len(changes), 0)
    if changes:
        components, intervals = array(changes).T
        neighbours[arange(len(changes)), components] = intervals
    return neighbours


def minimize_surrogate(
    surrogate: IntervalSurrogate,
    weight: float,
    excluded: set[bytes],
    starts: Sequence[ndarray],
) -> ndarray | None:
    """Minimize the lower confidence bound of a surrogate by outer approximation.

    Args:
        surrogate: The surrogate.
        weight: The weight of the standard deviation.
        excluded: The boxes not to return, as the bytes of their indices.
        starts: The boxes of the first cuts.

    Returns:
        The interval indices of the best box found, or ``None`` when every box met
        is excluded.
    """
    sizes, n = surrogate.sizes, surrogate.n
    offsets = concatenate([[0], cumsum(sizes)[:-1]])
    n_binaries = int(sizes.sum())
    known, values, cuts = [], [], []
    best, best_value = None, inf

    def encode(boxes: ndarray) -> ndarray:
        """Return the one-hot vectors of boxes."""
        one_hot = zeros((len(boxes), n_binaries))
        one_hot[arange(len(boxes))[:, None], offsets + boxes] = 1.0
        return one_hot

    def add_cut(box: ndarray) -> None:
        """Evaluate the bound at a box and its neighbours, and cut there."""
        nonlocal best, best_value
        boxes = concatenate([box[None], _create_neighbours(box, sizes)])
        bounds = surrogate.predict(boxes, weight)
        bounds = (bounds - surrogate.mean) / surrogate.deviation
        slopes = zeros(n_binaries)
        changed = (boxes[1:] != box).argmax(1)
        slopes[offsets[changed] + boxes[1:][arange(len(changed)), changed]] = (
            bounds[1:] - bounds[0]
        )
        cuts.append((box, bounds[0], slopes))
        known.append(boxes)
        values.append(bounds)
        for i in argsort(bounds, kind="stable"):
            if bounds[i] >= best_value:
                break
            if boxes[i].tobytes() not in excluded:
                best, best_value = boxes[i], bounds[i]
                break

    for start in starts:
        add_cut(start)

    # Sorted, so that the programs do not depend on the order of a set.
    removed = array([list(memoryview(b).cast("q")) for b in sorted(excluded)])
    no_good = hstack([
        csr_matrix(encode(removed)),
        csr_matrix((len(removed), 1)),
    ]).tocsr()
    one_hot = zeros((n, n_binaries + 1))
    for j, (offset, size) in enumerate(zip(offsets, sizes, strict=True)):
        one_hot[j, offset : offset + size] = 1.0
    one_hot = csr_matrix(one_hot)

    visited = {start.tobytes() for start in starts}
    for _ in range(_MAX_CUT_ITERATIONS):
        boxes, bounds = concatenate(known), concatenate(values)
        rows, lower = [], []
        for box, value, slopes in cuts:
            distance = (boxes != box).sum(1)
            far = distance > 0
            excess = value + slopes[offsets + boxes].sum(1) - bounds
            # The adaptive repair, by the Hamming distance.
            slope = max(0.0, (excess[far] / distance[far]).max()) if far.any() else 0.0
            rows.append(
                concatenate([-(slopes + slope * encode(box[None])[0]), ones(1)])
            )
            lower.append(value - slope * n)
        result = milp(
            concatenate([zeros(n_binaries), ones(1)]),
            integrality=concatenate([ones(n_binaries), zeros(1)]),
            bounds=Bounds(
                concatenate([zeros(n_binaries), full(1, -1e4)]),
                concatenate([ones(n_binaries), full(1, 1e4)]),
            ),
            constraints=[
                LinearConstraint(one_hot, 1, 1),
                LinearConstraint(no_good, -inf, n - 1),
                LinearConstraint(array(rows), lower, inf),
            ],
            options={"node_limit": _NODE_LIMIT, "mip_rel_gap": _RELATIVE_GAP},
        )
        if result.x is None:
            break
        box = array(
            [
                result.x[offset : offset + size].argmax()
                for offset, size in zip(offsets, sizes, strict=True)
            ],
            dtype=int64,
        )
        if box.tobytes() in visited:
            break
        visited.add(box.tobytes())
        add_cut(box)
    return best


class _Master:
    """The choice of the boxes of one run."""

    def __init__(self, n_covers: int, max_weight: float) -> None:
        self.__n_covers = n_covers
        self.__max_weight = max_weight
        self.__surrogate = None
        self.__n_values = -1
        self.__probe = 0

    @staticmethod
    def __get_sizes(master: OuterApproximationOptimizer) -> ndarray:
        """Return the number of intervals of each subdivided component."""
        return array([
            master.n_catalogues[name]
            for name in master.design_space.variable_names
            for _ in range(master.n_members[name])
        ])

    @staticmethod
    def __decode(one_hot: Sequence[ndarray], sizes: ndarray) -> ndarray:
        """Return the interval indices of one-hot vectors, one box per row."""
        vectors = array([ravel(asarray(v, float)) for v in one_hot])
        ends = cumsum(sizes)
        return array(
            [
                vectors[:, end - size : end].argmax(1)
                for end, size in zip(ends, sizes, strict=True)
            ],
            dtype=int64,
        ).T.copy()

    @staticmethod
    def __encode(boxes: ndarray, sizes: ndarray) -> ndarray:
        """Return the one-hot vectors of boxes, one per row."""
        return concatenate(
            [eye(size)[boxes[:, j]] for j, size in enumerate(sizes)], axis=1
        )

    def build_doe(
        self,
        master: OuterApproximationOptimizer,
        n: int,  # noqa: ARG002
        algorithm: str = "",  # noqa: ARG002
        x0: ndarray | None = None,
    ) -> ndarray:
        """Return the one-hot vectors of the initial boxes, one per row."""
        # GEMSEO counts the boxes and not the iterations, and would stop the run
        # among the initial boxes; the loop of the master counts its iterations.
        master.problem.evaluation_counter.maximum = 0
        sizes = self.__get_sizes(master)
        start = self.__decode([x0], sizes)[0]
        return self.__encode(
            create_covering_boxes(start, sizes, self.__n_covers), sizes
        )

    def solve_milp(
        self, master: OuterApproximationOptimizer, *args: Any, **kwargs: Any
    ) -> tuple[ndarray, float, bool]:
        """Return the next box to solve, no lower bound, and whether there is one."""
        arguments = dict(zip(_ARGUMENTS, args, strict=False)) | kwargs
        sizes = self.__get_sizes(master)
        boxes = self.__decode(arguments["alpha_hist"], sizes)
        values = array([float(ravel(real(v))[0]) for v in arguments["fopt_hist"]])
        solved = {box.tobytes() for box in boxes}
        chosen = arguments["eliminated_alpha"]
        pending = {}
        if len(chosen):
            for box in self.__decode(chosen, sizes):
                if box.tobytes() not in solved:
                    pending.setdefault(box.tobytes(), box)

        if self.__surrogate is None:
            self.__surrogate = IntervalSurrogate(sizes)
        is_new = len(values) != self.__n_values
        self.__probe = 0 if is_new else self.__probe + 1
        self.__n_values = len(values)
        self.__surrogate.fit(boxes, values, is_new)
        if pending:
            # The boxes chosen but not solved yet take their predictions.
            others = array(list(pending.values()))
            predictions = self.__surrogate.predict(others)
            self.__surrogate.fit(
                concatenate([boxes, others]), concatenate([values, predictions]), False
            )

        # The first probe exploits, the last one explores the most.
        last = max(master.n_parallel_points - 1, 1)
        box = minimize_surrogate(
            self.__surrogate,
            self.__max_weight * min(self.__probe, last) / last,
            solved | set(pending),
            list(boxes[argsort(values, kind="stable")[:3]]),
        )
        if box is None:
            return asarray(arguments["retained_alpha"], float), -inf, False
        # The surrogate is no lower bound: it must not end the run by its gap.
        return self.__encode(box[None], sizes)[0], -inf, True


_ARGUMENTS = (
    "slopes_hist",
    "alpha_hist",
    "fopt_hist",
    "ineq_constr_alpha",
    "ineq_constraint_violation_hist",
    "ineq_constraint_violation_jac_hist",
    "eq_constr_alpha",
    "eq_constraint_violation_hist",
    "eq_constraint_violation_jac_hist",
    "eliminated_alpha",
    "infeasible_slopes_hist",
    "infeasible_alpha_hist",
    "infeasible_fopt_hist",
    "retained_alpha",
    "current_step",
)
"""The arguments of the mixed-integer problem of the master."""


@contextmanager
def surrogate_master(n_covers: int, max_weight: float) -> Iterator[None]:
    """Make the master choose the boxes with a surrogate of their values.

    Args:
        n_covers: The number of covers of the intervals by the initial boxes.
        max_weight: The weight of the standard deviation at the last probe.

    Yields:
        Nothing.
    """
    run = _Master(n_covers, max_weight)

    def build_doe(self: OuterApproximationOptimizer, *args: Any, **kwargs: Any) -> Any:
        return run.build_doe(self, *args, **kwargs)

    def solve_milp(self: OuterApproximationOptimizer, *args: Any, **kwargs: Any) -> Any:
        return run.solve_milp(self, *args, **kwargs)

    original = OuterApproximationOptimizer.build_doe
    original_solve = OuterApproximationOptimizer._solve_milp
    OuterApproximationOptimizer.build_doe = build_doe
    OuterApproximationOptimizer._solve_milp = solve_milp
    try:
        yield
    finally:
        OuterApproximationOptimizer.build_doe = original
        OuterApproximationOptimizer._solve_milp = original_solve
