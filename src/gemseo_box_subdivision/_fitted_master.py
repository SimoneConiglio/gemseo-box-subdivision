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
r"""An outer approximation whose cuts are fitted to what the run computed.

The master of ``gemseo-bilevel-outer-approximation`` keeps its loop, its
mixed-integer linear program, its exclusion of the boxes solved and its cuts for
the violation of the constraints. Within :func:`fitted_master`, its slopes are
not the post-optimal sensitivities but come from separable models of the
objective, $\sum_j \phi_j(u_j)$, over the unit cube:

- **splines**, fitted to every value and gradient computed in the sub-problems, a
  cubic spline per variable. The coefficient of an interval is the minimum of the
  spline over it, less its value at the solution where the cut is written. A
  spline is fitted to the whole cube, or around the solution of the cut, with
  weights decreasing with the distance;
- **boxes**, a coefficient per interval fitted to the values of the boxes, see
  :mod:`gemseo_box_subdivision._fitted_coefficients`, which may be lowered by
  their standard deviation.

The models are compared by their error on the boxes solved next, and the probes of
an iteration use, in turn, the best model, the box model lowered by one and by two
standard deviations, and the other models. The last two of these also lower each cut
by a multiple of the Hamming distance, the least one for which it passes below the
boxes solved, multiplied by 0.3 and 1. No cut is a bound of the objective, and the
run does not stop on the bound of the master.

Where an iteration improves no box, descents without the bounds of a box are run,
see :mod:`gemseo_box_subdivision._box_memory`: from the best solution, then from
those a bound of their box stops, far from any better one, while they take a share
of the calls. This share falls from 1 to 0 as the rank correlation of the values
predicted and found in the last boxes goes from 0 to 1: the calls go to the boxes as
far as the models predict them.
"""

from __future__ import annotations

from contextlib import contextmanager
from logging import getLogger
from typing import TYPE_CHECKING
from typing import Any

from gemseo_bilevel_outer_approximation.algos.opt.core.outer_approximation_optimizer import (  # noqa: E501
    OuterApproximationOptimizer,
)
from numpy import arange
from numpy import argmax
from numpy import array
from numpy import asarray
from numpy import atleast_1d
from numpy import concatenate
from numpy import cumsum
from numpy import diff
from numpy import exp
from numpy import eye
from numpy import inf
from numpy import isinf
from numpy import median
from numpy import minimum
from numpy import ndarray
from numpy import ones
from numpy import ptp
from numpy import sqrt
from numpy import vstack
from numpy import zeros
from numpy.linalg import norm
from scipy.interpolate import BSpline
from scipy.linalg import cho_factor
from scipy.linalg import cho_solve
from scipy.stats import spearmanr

from gemseo_box_subdivision._fitted_coefficients import fit
from gemseo_box_subdivision._surrogate_master import _ARGUMENTS
from gemseo_box_subdivision._surrogate_master import create_covering_boxes

if TYPE_CHECKING:
    from collections.abc import Iterator
    from collections.abc import Sequence

    from gemseo_box_subdivision._box_memory import Box
    from gemseo_box_subdivision._box_memory import BoxMemory

LOGGER = getLogger(__name__)

_KNOTS = 6
"""The pieces of a spline in an interval."""

_CELLS = 20
"""The points of an interval where the minimum of a spline is sought."""

_BOXES = "boxes"
"""The name of the model fitted to the values of the boxes."""

MODELS: tuple[Any, ...] = ((inf, 0.1), _BOXES, (0.15, 0.01), (0.05, 0.01))
"""The models compared: the splines, given by the length of the weights in the unit
cube, infinite for one fit over the whole cube, and the penalty on their second
differences, and the model of the values of the boxes."""

_HAMMING_FACTORS = (0.0, 0.0, 0.3, 1.0)
"""The part of the correction by the Hamming distance, for each probe."""

_N_CUTS = 40
"""The number of cuts, at the best boxes."""

_N_LOCAL_FITS = 3
"""The number of best boxes around which a spline is fitted."""

_N_ERRORS = 20
"""The number of last boxes on which the models are compared."""

_N_FIRST_BOXES = 10
"""The number of boxes predicted from which the models are judged."""

_DISTANCE = 0.25
"""The distance under which a descent is not run near a better solution, relative to
the diagonal of the unit cube."""


class Splines:
    """Separable splines fitted to the values and gradients of a memory."""

    def __init__(self, memory: BoxMemory) -> None:
        """
        Args:
            memory: The memory holding the values and the gradients.
        """  # noqa: D205, D212
        self.__memory = memory
        self.__bases = []
        self.__grids = []
        for size in memory.sizes:
            n_pieces = int(size) * _KNOTS
            basis = BSpline(arange(-3, n_pieces + 4) / n_pieces, eye(n_pieces + 3), 3)
            self.__bases.append((basis, basis.derivative()))
            points = (arange(size * _CELLS) + 0.5) / (size * _CELLS)
            self.__grids.append(basis(points))
        widths = [grid.shape[1] for grid in self.__grids]
        ends = cumsum(widths)
        self.__blocks = [
            slice(end - width, end) for end, width in zip(ends, widths, strict=True)
        ]
        self.__values = zeros((0, ends[-1]))
        self.__slopes = zeros((0, ends[-1]))

    def __evaluate(self, positions: Sequence[ndarray], order: int) -> ndarray:
        """Return the basis functions, or their derivatives, at positions."""
        points = array(positions)
        return concatenate(
            [bases[order](points[:, j]) for j, bases in enumerate(self.__bases)],
            axis=1,
        )

    def update(self) -> None:
        """Evaluate the basis functions at the points computed since."""
        memory = self.__memory
        if len(self.__values) < len(memory.positions):
            new = memory.positions[len(self.__values) :]
            self.__values = vstack([self.__values, self.__evaluate(new, 0)])
        if len(self.__slopes) < len(memory.gradients):
            new = memory.gradient_positions[len(self.__slopes) :]
            # The slopes are per interval, for the values and them to weigh alike.
            slopes = self.__evaluate(new, 1)
            for block, size in zip(self.__blocks, memory.sizes, strict=True):
                slopes[:, block] /= size
            self.__slopes = vstack([self.__slopes, slopes])

    def fit(self, centre: ndarray, length: float, penalty: float) -> ndarray:
        """Return the coefficients of the splines.

        Args:
            centre: The centre of the weights.
            length: The length of the weights, infinite for equal ones.
            penalty: The penalty on the second differences of the coefficients.

        Returns:
            The coefficients of the basis functions.
        """
        memory = self.__memory
        y = array(memory.values)
        middle = median(y)
        spread = middle - y.min() + 1e-12
        weights = ones(len(y))
        slope_weights = ones(len(memory.gradients))
        if not isinf(length):
            squares = ((array(memory.positions) - centre) ** 2).mean(axis=1)
            least = squares.min()
            weights = exp(-(squares - least) / 2 / length**2) + 1e-6
            if len(slope_weights):
                others = (array(memory.gradient_positions) - centre) ** 2
                others = others.mean(axis=1)
                least = min(least, others.min())
                weights = exp(-(squares - least) / 2 / length**2) + 1e-6
                slope_weights = exp(-(others - least) / 2 / length**2) + 1e-6
        # The highest values matter less, and do not set the scale.
        weights = weights / (1 + ((y - middle).clip(0) / (3 * spread)) ** 2)
        scale = max(minimum(y, middle + 3 * spread).std(), 1e-12)
        total = weights.sum()
        residual = (y - weights @ y / total) / scale
        centred = self.__values - (weights @ self.__values) / total
        matrix = (centred * weights[:, None]).T @ centred
        target = centred.T @ (weights * residual)
        for j, (block, size) in enumerate(
            zip(self.__blocks, memory.sizes, strict=True)
        ):
            width = block.stop - block.start
            second = diff(eye(width), 2, axis=0)
            matrix[block, block] += penalty * second.T @ second + 1e-4 * eye(width)
            if len(slope_weights):
                basis = self.__slopes[:, block]
                weighted = basis * slope_weights[:, None]
                slopes = array(memory.gradients)[:, j] / size / scale
                matrix[block, block] += weighted.T @ basis
                target[block] += weighted.T @ slopes
        factor = cho_factor(matrix, check_finite=False)
        return scale * cho_solve(factor, target, check_finite=False)

    def tabulate(self, coefficients: ndarray) -> tuple[ndarray, ndarray]:
        """Return the minimum of the splines over each interval, and where it is.

        Args:
            coefficients: The coefficients of the basis functions.

        Returns:
            The minima, one per binary, and their positions in the unit cube.
        """
        minima, positions = [], []
        for grid, block, size in zip(
            self.__grids, self.__blocks, self.__memory.sizes, strict=True
        ):
            table = (grid @ coefficients[block]).reshape(size, _CELLS)
            cells = table.argmin(axis=1)
            minima.append(table[arange(size), cells])
            positions.append((arange(size) * _CELLS + cells + 0.5) / (size * _CELLS))
        return concatenate(minima), concatenate(positions)

    def predict(self, coefficients: ndarray, position: ndarray) -> float:
        """Return the sum of the splines at a position."""
        return float((self.__evaluate([position], 0) @ coefficients)[0])


class _Cuts:
    """The cuts of one model at the best boxes."""

    def __init__(
        self, slopes: ndarray, offsets: ndarray, positions: ndarray, values: ndarray
    ) -> None:
        """
        Args:
            slopes: The coefficients of the cuts, one cut per row.
            offsets: The value of each cut less the product by its coefficients.
            positions: The position suggested in each interval, for each cut.
            values: The values of the boxes where the cuts are written.
        """  # noqa: D205, D212
        self.slopes = slopes
        self.offsets = offsets
        self.positions = positions
        self.values = values

    def predict(self, one_hot: ndarray) -> float:
        """Return the value of the first cut, written at the best box."""
        return float(self.offsets[0] + self.slopes[0] @ one_hot)


class FittedMaster:
    """The choice of the boxes, and of the descents, of one run."""

    def __init__(self, adapter: Any, n_covers: int) -> None:
        """
        Args:
            adapter: The adapter of the sub-problems, which holds the memory.
            n_covers: The number of covers of the intervals by the initial boxes.
        """  # noqa: D205, D212
        self.__adapter = adapter
        self.__memory: BoxMemory = adapter.memory
        self.__memory.clear()
        self.__n_covers = n_covers
        self.__splines = Splines(self.__memory)
        self.__ends = cumsum(self.__memory.sizes)
        self.__errors = {model: [] for model in MODELS}
        self.__pending: list[tuple[bytes, dict[Any, float]]] = []
        self.__chosen: dict[bytes, ndarray] = {}
        self.__excluded: dict[bytes, ndarray] = {}
        self.__descended: set[bytes] = set()
        self.__found: list[tuple[dict[Any, float], float]] = []
        self.__descent_calls = 0
        self.__best = None
        self.__improved = True
        self.__probe = -1
        self.__turn = 0
        self.__cuts: dict[Any, _Cuts] = {}
        self.__n_solved = -1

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
        memory = self.__memory
        boxes = create_covering_boxes(memory.split(x0), memory.sizes, self.__n_covers)
        return array([memory.encode(box) for box in boxes])

    def __sort(self) -> list[Box]:
        """Return the boxes, the best one first."""
        return sorted(self.__memory.boxes.values(), key=lambda box: box.rank)

    def __start_iteration(
        self, master: OuterApproximationOptimizer, arguments: dict[str, Any]
    ) -> None:
        """Learn from the boxes solved since, and run the descents that are due.

        Args:
            master: The master.
            arguments: The arguments of its mixed-integer problem.
        """
        memory = self.__memory
        for key, predictions in self.__pending:
            if key in memory.boxes:
                value = memory.boxes[key].value
                self.__found.append((predictions, value))
                for model, prediction in predictions.items():
                    self.__errors[model].append(abs(prediction - value))
        self.__pending = []
        self.__chosen = {}

        best = self.__sort()[0]
        if self.__best is not None:
            self.__improved = _is_better(best, self.__best, 1e-6)
        while not self.__improved and (box := self.__choose_descent()) is not None:
            self.__descend(master, arguments, box)

        self.__best = self.__sort()[0]
        self.__cuts = {}
        self.__probe = 0
        self.__splines.update()

    def __choose_descent(self) -> Box | None:
        """Return the box to start a descent from, if one is due."""
        memory = self.__memory
        boxes = self.__sort()
        positions = array([box.position for box in boxes])
        distance = _DISTANCE * sqrt(len(memory.sizes))
        for i, box in enumerate(boxes):
            if box.intervals.tobytes() in self.__descended:
                continue

            if i == 0:
                return box

            if (
                self.__is_held(box)
                and norm(positions[:i] - box.position, axis=1).min() >= distance
            ):
                share = 1 - self.__measure_skill()
                return box if self.__descent_calls < share * memory.n_calls else None

        return None

    def __is_held(self, box: Box) -> bool:
        """Return whether a bound between two boxes stops the solution of a box."""
        if box.gradient is None:
            return False

        sizes = self.__memory.sizes
        inside = box.position * sizes - box.intervals
        low = (inside <= 1e-5) & (box.gradient > 0) & (box.intervals > 0)
        high = (inside >= 1 - 1e-5) & (box.gradient < 0) & (box.intervals < sizes - 1)
        return bool((low | high).any())

    def __descend(
        self,
        master: OuterApproximationOptimizer,
        arguments: dict[str, Any],
        box: Box,
    ) -> None:
        """Run a descent and give its result to the master.

        Args:
            master: The master.
            arguments: The arguments of its mixed-integer problem.
            box: The box to start from.
        """
        memory = self.__memory
        self.__descended.add(box.intervals.tobytes())
        n_calls = memory.n_calls
        try:
            result = self.__adapter.descend(box)
        finally:
            self.__descent_calls += memory.n_calls - n_calls
        key = result.intervals.tobytes()
        self.__descended.add(key)
        if memory.boxes[key] is not result:
            return

        # The result replaces the one of its box, in the database and in the
        # histories of the master, which reads its incumbent there.
        one_hot = memory.encode(result.intervals)
        problem = master.problem
        if one_hot in problem.database:
            del problem.database[one_hot]
        self.__adapter.forget()
        memory.replayed = result.outputs
        try:
            problem.evaluate_functions(one_hot, jacobian_functions=None)
        finally:
            memory.replayed = None

        value = problem.database.get_function_value(problem.objective.name, one_hot)
        prefix = "infeasible_" if result.violation else ""
        alphas = arguments[f"{prefix}alpha_hist"]
        values = arguments[f"{prefix}fopt_hist"]
        slopes = arguments[f"{prefix}slopes_hist"]
        value = asarray(value).real
        for i, alpha in enumerate(alphas):
            if (asarray(alpha).real == one_hot).all():
                values[i] = value
                return

        alphas.append(one_hot)
        values.append(value)
        slopes.append(zeros((1, len(one_hot))))

    def __create_cuts(self, model: Any, kappa: float = 0.0) -> _Cuts:
        """Return the cuts of a model at the best boxes.

        Args:
            model: One of :data:`MODELS`.
            kappa: The number of standard deviations subtracted from the
                coefficients of the model of the boxes.
        """
        key = model, kappa
        if key in self.__cuts:
            return self.__cuts[key]

        memory = self.__memory
        boxes = self.__sort()[:_N_CUTS]
        one_hots = array([memory.encode(box.intervals) for box in boxes])
        values = array([box.value for box in boxes])
        if model == _BOXES:
            known = list(memory.boxes.values())
            slope = fit(
                array([memory.encode(box.intervals) for box in known]),
                array([box.value for box in known]),
                memory.sizes,
                kappa,
            )
            slopes = array([slope] * len(boxes))
            offsets = values - one_hots @ slope
            middles = concatenate([
                (arange(size) + 0.5) / size for size in memory.sizes
            ])
            positions = array([middles] * len(boxes))
        else:
            length, penalty = model
            centres = array([box.position for box in boxes])
            n_fits = 1 if isinf(length) else min(_N_LOCAL_FITS, len(boxes))
            fits = [
                self.__splines.fit(centre, length, penalty)
                for centre in centres[:n_fits]
            ]
            tables = [self.__splines.tabulate(coefficients) for coefficients in fits]
            nearest = [
                int(((centres[:n_fits] - centre) ** 2).sum(axis=1).argmin())
                for centre in centres
            ]
            slopes = array([tables[k][0] for k in nearest])
            positions = array([tables[k][1] for k in nearest])
            offsets = values - array([
                self.__splines.predict(fits[k], centre)
                for k, centre in zip(nearest, centres, strict=True)
            ])
        cuts = _Cuts(slopes, offsets, positions, values)
        self.__cuts[key] = cuts
        return cuts

    def __lower(self, cuts: _Cuts, factor: float) -> tuple[ndarray, ndarray]:
        """Return the cuts lowered by the Hamming distance, without the useless ones.

        Args:
            cuts: The cuts.
            factor: The part of the least correction passing below the boxes solved.

        Returns:
            The coefficients and the offsets.
        """
        memory = self.__memory
        if not factor:
            # Among cuts of the same coefficients, the highest one is enough.
            highest: dict[bytes, int] = {}
            for i, slope in enumerate(cuts.slopes):
                key = slope.tobytes()
                if key not in highest or cuts.offsets[i] > cuts.offsets[highest[key]]:
                    highest[key] = i
            kept = list(highest.values())
            return cuts.slopes[kept], cuts.offsets[kept]

        boxes = self.__sort()
        one_hots = array([memory.encode(box.intervals) for box in boxes])
        values = array([box.value for box in boxes])
        centres = one_hots[: len(cuts.slopes)]
        n = len(memory.sizes)
        distances = n - centres @ one_hots.T
        excess = cuts.offsets[:, None] + cuts.slopes @ one_hots.T - values
        ratios = (excess / distances.clip(1)) * (distances > 0)
        correction = factor * ratios.max(axis=1).clip(0)
        return cuts.slopes + correction[
            :, None
        ] * centres, cuts.offsets - n * correction

    def __sort_models(self) -> list[Any]:
        """Return the models, the one with the least error on the last boxes first."""
        errors = self.__errors
        return sorted(
            MODELS,
            key=lambda model: (
                median(errors[model][-_N_ERRORS:]) if errors[model] else 0
            ),
        )

    def __measure_skill(self) -> float:
        """Return how well the best model ranks the last boxes, between 0 and 1.

        It is the rank correlation of the values predicted and found, clipped at 0.
        """
        found = self.__found[-_N_ERRORS:]
        if len(found) < _N_FIRST_BOXES:
            return 1.0

        best = self.__sort_models()[0]
        predicted = array([predictions[best] for predictions, _ in found])
        values = array([value for _, value in found])
        if ptp(predicted) == 0 or ptp(values) == 0:
            return 0.0

        return max(0.0, float(spearmanr(predicted, values).statistic))

    def __choose_cuts(self) -> tuple[_Cuts, float]:
        """Return the cuts of the next probe and their correction factor."""
        models = self.__sort_models()
        role = self.__probe % len(_HAMMING_FACTORS)
        self.__probe += 1
        factor = _HAMMING_FACTORS[role]
        if role == 0:
            return self.__create_cuts(models[0]), factor

        if role < len(_HAMMING_FACTORS) - 1:
            return self.__create_cuts(_BOXES, float(role)), factor

        model = models[1 + self.__turn % (len(models) - 1)]
        self.__turn += 1
        return self.__create_cuts(model), factor

    def solve_milp(
        self,
        solve: Any,
        master: OuterApproximationOptimizer,
        *args: Any,
        **kwargs: Any,
    ) -> tuple[ndarray, float, bool]:
        """Return the next box to solve, no bound, and whether there is one.

        Args:
            solve: The method of the master solving its mixed-integer problem.
            master: The master.
            *args: The arguments of the method.
            **kwargs: The keyword arguments of the method.
        """
        memory = self.__memory
        arguments = dict(zip(_ARGUMENTS, args, strict=False)) | kwargs
        if len(memory.values) != self.__n_solved:
            self.__start_iteration(master, arguments)
            self.__n_solved = len(memory.values)

        cuts, factor = self.__choose_cuts()
        slopes, offsets = self.__lower(cuts, factor)
        scaled_slopes, scaled_offsets = _scale(slopes, offsets, memory.sizes)
        zero = zeros(slopes.shape[1])
        violations = self.__fit_violations(arguments)
        # The boxes solved are excluded once proposed, for the rest of the run:
        # most of them are far above the cuts and never are.
        excluded = self.__excluded
        excluded.update(self.__chosen)
        adapt = master.use_adaptative_convexification
        # The adaptive convexification would correct the fitted slopes.
        master.use_adaptative_convexification = False
        sizes = master.feasible_history_size, master.infeasible_history_size
        try:
            while True:
                solution = solve(
                    master,
                    [slope[None] for slope in scaled_slopes],
                    [zero] * len(slopes),
                    list(scaled_offsets),
                    *violations,
                    [],
                    [],
                    [],
                    list(excluded.values()),
                    [],
                    [],
                    [],
                    arguments["retained_alpha"],
                    current_step=len(memory.sizes),
                )
                if solution is None:
                    LOGGER.warning("The master problem could not be solved.")
                if solution is None or not solution[2]:
                    return asarray(arguments["retained_alpha"], float), -inf, False

                one_hot = asarray(solution[0], float)
                intervals = memory.split(one_hot)
                key = intervals.tobytes()
                if key not in memory.boxes and key not in self.__chosen:
                    break
                excluded[key] = memory.encode(intervals)
        finally:
            master.use_adaptative_convexification = adapt
            master.feasible_history_size, master.infeasible_history_size = sizes

        one_hot = memory.encode(intervals)
        active = int(argmax(cuts.offsets + cuts.slopes @ one_hot))
        if factor:
            active = int(argmax(offsets + slopes @ one_hot))
        starts = self.__ends - memory.sizes
        memory.starts[key] = cuts.positions[active][starts + intervals]
        self.__chosen[key] = one_hot
        self.__pending.append((
            key,
            {model: self.__create_cuts(model).predict(one_hot) for model in MODELS},
        ))
        return one_hot, -inf, True

    def __fit_violations(self, arguments: dict[str, Any]) -> tuple[list, list, list]:
        """Return the cuts of the violations, fitted to the boxes.

        Args:
            arguments: The arguments of the mixed-integer problem of the master.

        Returns:
            The designs, the violations and the slopes.
        """
        alphas = arguments["ineq_constr_alpha"]
        violations = arguments["ineq_constraint_violation_hist"]
        slopes = arguments["ineq_constraint_violation_jac_hist"]
        if len(arguments["eq_constr_alpha"]):
            msg = "The fitted cuts take no equality constraint in the master."
            raise NotImplementedError(msg)

        if len(alphas) < 2:  # noqa: PLR2004
            return alphas, violations, slopes

        designs = array([asarray(alpha).real.ravel() for alpha in alphas])
        if len({design.tobytes() for design in designs}) < len(designs):
            msg = "The fitted cuts take one inequality constraint in the master."
            raise NotImplementedError(msg)

        # The violations are not lowered: a box is not tried for being unknown.
        values = array([atleast_1d(asarray(v).real).ravel() for v in violations])
        fitted = array([fit(designs, v, self.__memory.sizes, 0.0) for v in values.T])
        value = (values + (designs[-1] - designs) @ fitted.T).max(axis=0)
        last = asarray(violations[-1])
        return (
            [designs[-1]],
            [value.reshape(last.shape) if last.shape else float(value[0])],
            [fitted.reshape(asarray(slopes[0]).shape)],
        )


def _scale(
    slopes: ndarray, offsets: ndarray, sizes: ndarray
) -> tuple[ndarray, ndarray]:
    """Return cuts with the same minimizers and coefficients of order one.

    The solvers of mixed-integer problems have absolute tolerances, and take a
    feasible problem for an infeasible one where the coefficients are too large.
    The variables of an interval choice add up to one, so that a mean moves from
    their coefficients to the offset of the cut.

    Args:
        slopes: The coefficients of the cuts, one per row.
        offsets: The offsets of the cuts.
        sizes: The number of intervals of each variable.

    Returns:
        The scaled coefficients and offsets.
    """
    slopes, offsets, start = slopes.copy(), offsets.copy(), 0
    for size in sizes:
        block = slice(start, start + size)
        means = slopes[:, block].mean(axis=1)
        slopes[:, block] -= means[:, None]
        offsets += means
        start += size
    offsets -= offsets.max()
    scale = abs(slopes).max()
    return (slopes / scale, offsets / scale) if scale > 0 else (slopes, offsets)


def _is_better(box: Box, other: Box, tolerance: float) -> bool:
    """Return whether a box is better than another one by a relative tolerance."""
    if box.violation or other.violation:
        return box.rank < other.rank

    return box.value < other.value - tolerance * abs(other.value)


@contextmanager
def fitted_master(adapter: Any, n_covers: int = 1) -> Iterator[None]:
    """Make the master write its cuts from models fitted to the sub-problems.

    Args:
        adapter: The adapter of the sub-problems, of
            :func:`.create_recording_adapter_class`.
        n_covers: The number of covers of the intervals by the initial boxes.

    Yields:
        Nothing.
    """
    run = FittedMaster(adapter, n_covers)
    original = OuterApproximationOptimizer.build_doe
    original_solve = OuterApproximationOptimizer._solve_milp

    def build_doe(self: OuterApproximationOptimizer, *args: Any, **kwargs: Any) -> Any:
        return run.build_doe(self, *args, **kwargs)

    def solve_milp(self: OuterApproximationOptimizer, *args: Any, **kwargs: Any) -> Any:
        return run.solve_milp(original_solve, self, *args, **kwargs)

    OuterApproximationOptimizer.build_doe = build_doe
    OuterApproximationOptimizer._solve_milp = solve_milp
    try:
        yield
    finally:
        OuterApproximationOptimizer.build_doe = original
        OuterApproximationOptimizer._solve_milp = original_solve
