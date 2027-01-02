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
"""A master with one separable spline model per constraint (variant A of ``NOTES.md``).

The master of the package is kept, its private methods included: what it learns, the
cuts of each probe, the descents and the exclusions. Only its mixed-integer problem
changes. It chooses points, a few per interval, where the objective and every
constraint are predicted.
"""

from __future__ import annotations

from contextlib import contextmanager
from time import perf_counter
from typing import TYPE_CHECKING
from typing import Any

import numpy as np
from scipy.linalg import cho_factor
from scipy.linalg import cho_solve
from scipy.optimize import Bounds
from scipy.optimize import LinearConstraint
from scipy.optimize import linprog
from scipy.optimize import milp
from scipy.sparse import csr_array

from gemseo_box_subdivision import _fitted_master as package
from gemseo_box_subdivision._surrogate_master import _ARGUMENTS

if TYPE_CHECKING:
    from collections.abc import Generator

    from benchmarks.integrated.constraints.methods import Counter

GLOBAL = package.MODELS[0]
"""The splines fitted over the whole cube."""

TIME_LIMIT = 2.0
"""The seconds of a mixed-integer problem, whose best solution is then used."""

GAP = 1e-2
"""The relative gap at which a mixed-integer problem stops."""

COPIES, SWEEPS, COLD_SWEEPS = 64, 40, 4
"""The copies annealed, their sweeps over the variables, and the last ones, greedy."""

TEMPERATURES, PENALTIES = (0.3, 0.003), (1.0, 100.0)
"""The first and last temperatures, and the range of the weights of the violation.

Each copy has its own weight, as the right one depends on the problem.
"""


def _excess(values: np.ndarray, others: np.ndarray) -> np.ndarray:
    """Return the excess of values above the median of others, in three spreads."""
    middle = np.median(others, axis=0)
    spread = middle - others.min(axis=0) + 1e-12
    return (values - middle).clip(0) / (3 * spread)


class ConstraintSplines(package.Splines):
    """The splines of the package, fitted to the objective and the constraints."""

    def __init__(self, counter: Counter) -> None:  # noqa: D107
        super().__init__(counter)
        self.counter = counter
        self.fits: dict[tuple, tuple] = {}
        self.minima: dict[bytes, np.ndarray] = {}

    def update(self) -> None:
        """Evaluate the basis functions at the points computed since."""
        super().update()
        self.fits, self.minima = {}, {}

    def fit(self, centre: np.ndarray, length: float, penalty: float) -> np.ndarray:
        """Return the coefficients of the objective, and keep those of the constraints.

        The matrix is the one of the package but for the weights, which also decrease
        with the largest excess of a constraint.
        """
        key = (centre.tobytes(), length)
        if key in self.fits:
            return self.fits[key][0]
        log = self.counter
        basis, slope_basis = self._Splines__values, self._Splines__slopes
        y, g = np.array(log.values), np.array(log.constraints)
        weights = 1 / (1 + _excess(y, y) ** 2)
        weights /= 1 + _excess(g, g).max(axis=1) ** 2
        slope_weights = np.array(log.gradient_constraints).reshape(-1, log.m)
        slope_weights = 1 / (1 + _excess(slope_weights, g).max(axis=1) ** 2)
        if np.isfinite(length):
            squares = ((np.array(log.positions) - centre) ** 2).mean(axis=1)
            others = ((np.array(log.gradient_positions) - centre) ** 2).mean(axis=1)
            least = min(squares.min(), others.min())
            weights *= np.exp(-(squares - least) / 2 / length**2) + 1e-6
            slope_weights *= np.exp(-(others - least) / 2 / length**2) + 1e-6
        outputs = np.c_[y, g]
        slopes = np.concatenate(
            [np.array(log.gradients)[:, None], np.array(log.jacobians)], axis=1
        )
        total = weights.sum()
        means = weights @ outputs / total
        centres = weights @ basis / total
        centred = basis - centres
        # The solution is linear in the targets: no scale is needed.
        matrix = (centred * weights[:, None]).T @ centred
        target = centred.T @ (weights[:, None] * (outputs - means))
        for j, block in enumerate(self._Splines__blocks):
            width = block.stop - block.start
            second = np.diff(np.eye(width), 2, axis=0)
            part = slope_basis[:, block]
            weighted = part * slope_weights[:, None]
            matrix[block, block] += (
                penalty * second.T @ second + 1e-4 * np.eye(width) + weighted.T @ part
            )
            target[block] += weighted.T @ slopes[:, :, j] / log.sizes[j]
        factor = cho_factor(matrix, check_finite=False)
        coefficients = cho_solve(factor, target, check_finite=False)
        constants = means - centres @ coefficients
        self.fits[key] = coefficients[:, 0], coefficients[:, 1:], constants[1:]
        return coefficients[:, 0]

    def tabulate(self, coefficients: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Return the minima, and remember the splines they are those of."""
        minima, positions = super().tabulate(coefficients)
        self.minima[minima.tobytes()] = coefficients
        return minima, positions

    def evaluate(self, coefficients: np.ndarray, cells: int) -> np.ndarray:
        """Return splines at points, by variable, interval, point (and output)."""
        points = (np.arange(10 * cells) + 0.5) / (10 * cells)
        table = [
            bases[0](points) @ coefficients[block]
            for bases, block in zip(
                self._Splines__bases, self._Splines__blocks, strict=True
            )
        ]
        return np.array(table).reshape(-1, 10, cells, *coefficients.shape[1:])

    def predict_constraints(
        self, model: tuple, centre: np.ndarray, positions: np.ndarray, anchor: bool
    ) -> np.ndarray:
        """Return the constraints predicted at positions."""
        self.fit(centre, *model)
        _, coefficients, constants = self.fits[centre.tobytes(), model[0]]
        values = self._Splines__evaluate(positions, 0) @ coefficients + constants
        return values + (self.error(model, centre) if anchor else 0.0)

    def error(self, model: tuple, centre: np.ndarray) -> np.ndarray:
        """Return the computed constraints less the predicted ones at the centre."""
        positions = np.array(self.counter.positions)
        i = int(((positions - centre) ** 2).sum(axis=1).argmin())
        predicted = self.predict_constraints(model, centre, positions[i][None], False)
        return self.counter.constraints[i] - predicted[0]


def normalize(table: np.ndarray, constants: np.ndarray) -> tuple:
    """Return rows of order one: a mean per variable moves to the constant of a row.

    Args:
        table: The values by row, variable, interval and point.
        constants: The constant of each row.
    """
    means = table.mean(axis=(2, 3), keepdims=True)
    table = table - means
    constants = constants + means.sum(axis=(1, 2, 3))
    scale = np.maximum(abs(table).max(axis=(1, 2, 3)), 1e-12)
    return table / scale[:, None, None, None], constants / scale


class PointsMaster(package.FittedMaster):
    """The master of the package, choosing points."""

    def __init__(self, adapter: Any, n_covers: int, counter: Counter, options: dict):  # noqa: D107, ANN204
        super().__init__(adapter, n_covers)
        self.splines = self._FittedMaster__splines = ConstraintSplines(counter)
        self.cells = int(options.get("cells", 6))
        self.length = float(options.get("con", "inf"))
        self.anchor = bool(int(options.get("anchor", 0)))
        self.choose = search if options.get("solver") == "local" else choose
        self.statistics = {"masters": 0, "relaxed": 0, "stopped": 0, "t_master": 0.0}

    def _tabulate(self, cuts: Any, factor: float) -> tuple:
        """Return the cuts at the points, by cut, variable, interval and point."""
        n = len(self.splines.counter.sizes)
        slopes, offsets = self._FittedMaster__lower(cuts, factor)
        sources = cuts.slopes if factor else slopes
        shapes, default = {}, None
        rows = []
        for source, slope in zip(sources, slopes, strict=True):
            key = source.tobytes()
            if key not in self.splines.minima:
                # The model of the boxes has the shape of the global splines.
                if default is None:
                    centre = self._FittedMaster__sort()[0].position
                    default = self.splines.fit(centre, *GLOBAL)
                key, coefficients = b"", default
            else:
                coefficients = self.splines.minima[key]
            if key not in shapes:
                table = self.splines.evaluate(coefficients, self.cells)
                shapes[key] = table - table.min(axis=2, keepdims=True)
            rows.append(slope.reshape(n, 10, 1) + shapes[key])
        return np.array(rows), offsets

    def _tabulate_constraints(self) -> tuple:
        """Return the constraints at the points, and their constants."""
        centre = self._FittedMaster__sort()[0].position
        model = next(m for m in package.MODELS if m[0] == self.length)
        self.splines.fit(centre, *model)
        _, coefficients, constants = self.splines.fits[centre.tobytes(), model[0]]
        if self.anchor:
            constants = constants + self.splines.error(model, centre)
        table = self.splines.evaluate(coefficients, self.cells)
        return np.moveaxis(table, -1, 0), constants

    def solve_milp(self, solve: Any, master: Any, *args: Any, **kwargs: Any) -> tuple:  # noqa: ARG002
        """Return the next box to solve, no bound, and whether there is one."""
        memory = self._FittedMaster__memory
        arguments = dict(zip(_ARGUMENTS, args, strict=False)) | kwargs
        if len(memory.values) != self._FittedMaster__n_solved:
            self._FittedMaster__start_iteration(master, arguments)
            self._FittedMaster__n_solved = len(memory.values)
        cuts, factor = self._FittedMaster__choose_cuts()
        table, offsets = self._tabulate(cuts, factor)
        limits, constants = self._tabulate_constraints()
        chosen, excluded = self._FittedMaster__chosen, self._FittedMaster__excluded
        excluded.update(chosen)
        begin = perf_counter()
        relaxed = False
        while True:
            result = self.choose(table, offsets, limits, constants, excluded, relaxed)
            self.statistics["masters"] += 1
            self.statistics["stopped"] += result[1]
            if result[0] is None:
                if relaxed:
                    return (
                        np.asarray(arguments["retained_alpha"], float),
                        -np.inf,
                        False,
                    )
                relaxed = True
                self.statistics["relaxed"] += 1
                continue
            points = result[0]
            intervals = np.array(points // self.cells, dtype=np.int64)
            key = intervals.tobytes()
            if key not in memory.boxes and key not in chosen:
                break
            excluded[key] = memory.encode(intervals)
        self.statistics["t_master"] += perf_counter() - begin
        one_hot = memory.encode(intervals)
        memory.starts[key] = (points + 0.5) / (10 * self.cells)
        chosen[key] = one_hot
        create = self._FittedMaster__create_cuts
        predictions = {m: create(m).predict(one_hot) for m in package.MODELS}
        self._FittedMaster__pending.append((key, predictions))
        return one_hot, -np.inf, True


def choose(
    table: np.ndarray,
    offsets: np.ndarray,
    limits: np.ndarray,
    constants: np.ndarray,
    excluded: dict,
    relaxed: bool,
) -> tuple[np.ndarray | None, bool]:
    """Return the point chosen for each variable, and whether HiGHS was stopped.

    Args:
        table: The cuts at the points, by cut, variable, interval and point.
        offsets: The constants of the cuts.
        limits: The constraints at the points, in the same way.
        constants: The constants of the constraints.
        excluded: The one-hot vectors of the boxes excluded.
        relaxed: Whether to minimize the largest violation instead of the cuts.
    """
    _, n, size, cells = table.shape
    # A point worse than another one of its interval for all the outputs is useless.
    features = limits if relaxed else np.concatenate([np.unique(table, axis=0), limits])
    other, one = features[:, :, :, :, None], features[:, :, :, None, :]
    worse = (other <= one).all(axis=0) & (
        (other < one).any(axis=0) | np.tri(cells, k=-1, dtype=bool).T
    )
    kept = np.flatnonzero(~worse.any(axis=2).ravel())
    limits, constants = normalize(limits, constants)
    # A cut is divided by the scale common to all of them.
    means = table.mean(axis=(2, 3), keepdims=True)
    table = table - means
    offsets = offsets + means.sum(axis=(1, 2, 3))
    scale = max(abs(table).max(), 1e-12)
    table, offsets = table / scale, (offsets - offsets.max()) / scale
    variables = kept // (size * cells)
    intervals = kept // cells
    k = len(kept)
    one = np.zeros((n, k + 1))
    one[variables, np.arange(k)] = 1
    rows = [LinearConstraint(csr_array(one), 1, 1)]
    limit = np.c_[limits.reshape(len(limits), -1)[:, kept], np.zeros(len(limits))]
    bounds = Bounds(np.r_[np.zeros(k), -np.inf], np.r_[np.ones(k), np.inf])
    cost = np.r_[np.zeros(k), 1.0]
    if relaxed:
        limit[:, -1] = -1
    elif len(table) == 1:
        cost = np.r_[table[0].ravel()[kept], 0.0]
        bounds = Bounds(np.zeros(k + 1), np.r_[np.ones(k), 0.0])
    else:
        cut = np.c_[table.reshape(len(table), -1)[:, kept], -np.ones(len(table))]
        rows.append(LinearConstraint(cut, -np.inf, -offsets))
    rows.append(LinearConstraint(limit, -np.inf, -constants))
    if excluded:
        cut = np.c_[
            np.array(list(excluded.values()))[:, intervals], np.zeros(len(excluded))
        ]
        rows.append(LinearConstraint(csr_array(cut), -np.inf, n - 1))
    result = milp(
        cost,
        integrality=np.r_[np.ones(k), 0],
        bounds=bounds,
        constraints=rows,
        options={"time_limit": TIME_LIMIT, "mip_rel_gap": GAP},
    )
    if result.x is None:
        return None, result.status == 1
    selected = kept[result.x[:k] > 0.5]
    return selected - np.arange(n) * size * cells, result.status == 1


def search(
    table: np.ndarray,
    offsets: np.ndarray,
    limits: np.ndarray,
    constants: np.ndarray,
    excluded: dict,
    relaxed: bool,
) -> tuple[np.ndarray | None, bool]:
    """Return what ``choose`` returns, by annealing instead of HiGHS.

    Copies of the point are moved one variable at a time, all its points being compared
    at once. Nothing is proven: no feasible point found is read as no feasible point.

    Args:
        table: The cuts at the points, by cut, variable, interval and point.
        offsets: The constants of the cuts.
        limits: The constraints at the points, in the same way.
        constants: The constants of the constraints.
        excluded: The one-hot vectors of the boxes excluded.
        relaxed: Whether to minimize the largest violation instead of the cuts.
    """
    _, n, size, cells = table.shape
    rng = np.random.default_rng(len(excluded))
    limits, constants = normalize(limits, constants)
    means = table.mean(axis=(2, 3), keepdims=True)
    table = table - means
    offsets = offsets + means.sum(axis=(1, 2, 3))
    scale = max(abs(table).max(), 1e-12)
    table, offsets = table / scale, (offsets - offsets.max()) / scale
    c = len(table)
    rows = np.concatenate([table, limits]).reshape(c + len(limits), n, -1)
    shift = np.r_[offsets, constants]
    boxes = np.array(list(excluded.values())).reshape(-1, n, size).argmax(axis=2)
    x = rng.integers(size * cells, size=(COPIES, n))
    variables = np.arange(n)
    total = shift + rows[:, variables, x].sum(axis=2).T
    matches = (x[:, None] // cells == boxes).sum(axis=2)
    temperatures = np.r_[np.geomspace(*TEMPERATURES, SWEEPS), np.zeros(COLD_SWEEPS)]

    weights = np.geomspace(*PENALTIES, COPIES)[:, None]
    best, least = None, np.inf

    def measure(values: np.ndarray) -> np.ndarray:
        violation = values[:, c:].max(axis=1)
        if relaxed:
            return violation
        return values[:, :c].max(axis=1) + weights * violation.clip(0)

    for temperature in temperatures:
        if not temperature:
            weights = np.full_like(weights, PENALTIES[1])
        for j in rng.permutation(n):
            total -= rows[:, j, x[:, j]].T
            merit = measure(total[:, :, None] + rows[:, j])
            matches -= x[:, j, None] // cells == boxes[:, j]
            copy, box = np.nonzero(matches == n - 1)
            merit.reshape(COPIES, size, cells)[copy, boxes[box, j]] = np.inf
            if temperature:
                merit += temperature * np.log(rng.exponential(size=merit.shape))
            x[:, j] = merit.argmin(axis=1)
            total += rows[:, j, x[:, j]].T
            matches += x[:, j, None] // cells == boxes[:, j]
            violation = total[:, c:].max(axis=1)
            value = violation if relaxed else total[:, :c].max(axis=1)
            value = np.where((matches == n).any(axis=1), np.inf, value)
            if not relaxed:
                value[violation > 1e-9] = np.inf
            copy = value.argmin()
            if value[copy] < least:
                best, least = x[copy].copy(), value[copy]
    return best, False


def least_violation(
    limits: np.ndarray, constants: np.ndarray, intervals: np.ndarray
) -> float:
    """Return the least largest constraint a mixture of points of a box reaches.

    Args:
        limits: The constraints by constraint, variable, interval and point.
        constants: The constants of the constraints.
        intervals: The interval of each variable.
    """
    m, n, _, cells = limits.shape
    inside = limits[:, np.arange(n), intervals].reshape(m, -1)
    one = np.repeat(np.eye(n), cells, axis=1)
    result = linprog(
        np.r_[np.zeros(n * cells), 1],
        A_ub=np.c_[inside, -np.ones(m)],
        b_ub=-constants,
        A_eq=np.c_[one, np.zeros(n)],
        b_eq=np.ones(n),
        bounds=[(0, 1)] * (n * cells) + [(None, None)],
    )
    return float(result.fun)


@contextmanager
def points_master(counter: Counter, options: dict) -> Generator[dict]:
    """Make the package use this master.

    Args:
        counter: The problem, which records the constraints.
        options: The options of the master, as text.

    Yields:
        The statistics of the master.
    """
    original, statistics = package.FittedMaster, {}

    def create(adapter: Any, n_covers: int) -> PointsMaster:
        run = PointsMaster(adapter, n_covers, counter, options)
        statistics.update(run.statistics)
        run.statistics = statistics
        return run

    package.FittedMaster = create
    try:
        yield statistics
    finally:
        package.FittedMaster = original
