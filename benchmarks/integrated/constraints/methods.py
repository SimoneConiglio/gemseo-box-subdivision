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
"""The methods compared, with one count of the calls and one record of the results.

Usage: ``methods.py <file> <method> <problem> <seed>``, the method being ``oa_main``,
``oa_sub``, ``oa_elastic``, ``points`` with options (``points,cells=6``),
``multistart`` or ``coordinate``.
"""

from __future__ import annotations

import json
import logging
import sys
import time
import warnings
from contextlib import suppress
from pathlib import Path

import numpy as np
from benchmarks.integrated.constraints.problems import get
from gemseo.algos.design_space import DesignSpace
from gemseo.algos.opt.factory import OptimizationLibraryFactory
from gemseo.algos.optimization_problem import OptimizationProblem
from gemseo.core.discipline.discipline import Discipline
from gemseo.core.mdo_functions.mdo_function import MDOFunction
from scipy.optimize import minimize_scalar

from gemseo_box_subdivision import BoxSubdivisionScenario
from gemseo_box_subdivision import BoxSubdivisionSettings

RHO = 10.0
"""The cost of a unit of violation, for the methods with a penalty."""

FEASIBLE = 1e-6


class Stop(BaseException):
    """The budget is spent."""


class Counter:
    """A problem with its budget, and everything computed."""

    def __init__(self, name: str, budget: int = 0) -> None:  # noqa: D107
        self.problem = get(name)
        self.n, self.m = self.problem.n, self.problem.m
        self.budget, self.cost = budget or self.problem.budget, 0
        self.best, self.x, self.history = np.inf, None, []
        self.last = {"values": (None, None), "derivatives": (None, None)}
        # The names are those the splines of the package read.
        self.sizes = np.full(self.n, 10)
        self.positions, self.values, self.constraints = [], [], []
        self.gradient_positions, self.gradients, self.jacobians = [], [], []
        self.gradient_constraints = []

    def _get(self, kind: str, x: np.ndarray, cost: int) -> tuple:
        x = np.clip(np.asarray(x).real.astype(float), 0, 1)
        last, outputs = self.last[kind]
        if last is None or not np.array_equal(x, last):
            if self.cost + cost > self.budget:
                raise Stop
            self.cost += cost
            outputs = getattr(self.problem, kind)(x)
            self.last[kind] = x, outputs
            self._record(kind, x, outputs)
        return outputs

    def _record(self, kind: str, x: np.ndarray, outputs: tuple) -> None:
        if kind == "derivatives":
            self.gradient_positions.append(x)
            self.gradients.append(outputs[0])
            self.jacobians.append(outputs[1])
            # Every method computes the values first, the last ones in general.
            g = self.last["values"][1][1] if len(self.values) else np.zeros(self.m)
            self.gradient_constraints.append(g)
            return
        f, g = outputs
        self.positions.append(x)
        self.values.append(f)
        self.constraints.append(g)
        if g.max() <= FEASIBLE and f < self.best:
            self.best, self.x = f, x
            self.history.append((self.cost, f))

    def f(self, x: np.ndarray) -> float:
        """Return the objective."""
        return self._get("values", x, 1)[0]

    def g(self, x: np.ndarray) -> np.ndarray:
        """Return the constraints."""
        return self._get("values", x, 1)[1]

    def df(self, x: np.ndarray) -> np.ndarray:
        """Return the gradient of the objective."""
        return self._get("derivatives", x, self.problem.gradient_cost)[0]

    def dg(self, x: np.ndarray) -> np.ndarray:
        """Return the Jacobian of the constraints."""
        return self._get("derivatives", x, self.problem.gradient_cost)[1]


class Model(Discipline):
    """The objective and the constraints, for the package."""

    def __init__(self, counter: Counter, elastic: bool) -> None:  # noqa: D107
        super().__init__()
        self.counter, self.elastic = counter, elastic
        data = {"x": np.zeros(counter.n)} | ({"s": np.zeros(1)} if elastic else {})
        self.io.input_grammar.update_from_data(data)
        self.default_input_data = data
        self.io.output_grammar.update_from_data({
            "f": np.zeros(1),
            "g": np.zeros(counter.m),
        })

    def _run(self, input_data):  # noqa: ANN001, ANN202
        x = input_data["x"]
        f, g = self.counter.f(x), self.counter.g(x)
        if self.elastic:
            s = float(input_data["s"].real[0])
            return {"f": np.array([f + RHO * s]), "g": g - s}
        return {"f": np.array([f]), "g": g.copy()}

    def _compute_jacobian(self, input_names=(), output_names=()) -> None:  # noqa: ANN001
        self._init_jacobian(input_names, output_names)
        x = self.io.data["x"]
        self.jac["f"]["x"] = self.counter.df(x)[None].copy()
        self.jac["g"]["x"] = self.counter.dg(x).copy()
        if self.elastic:
            self.jac["f"]["s"] = np.array([[RHO]])
            self.jac["g"]["s"] = -np.ones((self.counter.m, 1))


def _space(start: np.ndarray) -> DesignSpace:
    space = DesignSpace()
    space.add_variable("x", len(start), lower_bound=0.0, upper_bound=1.0, value=start)
    return space


def create_scenario(
    counter: Counter, seed: int, variant: str
) -> BoxSubdivisionScenario:
    """Return the run of the package, with the settings tested by ``PROTOCOL2.md``."""
    elastic = variant == "oa_elastic"
    space = _space(np.random.default_rng(seed).uniform(size=counter.n))
    if elastic:
        space.add_variable("s", lower_bound=0.0, upper_bound=10.0, value=1.0)
    scenario = BoxSubdivisionScenario(
        [Model(counter, elastic)],
        "f",
        space,
        n_subdivisions={"x": 10},
        settings=BoxSubdivisionSettings(
            adaptive_correction="fitted",
            n_parallel_points=4,
            sub_problem_max_iter=6,
            max_iter=100000,
            stall_before_stop=10**6,
        ),
    )
    scenario.add_constraint(
        "g", constraint_type="ineq", main_level=variant == "oa_main"
    )
    return scenario


def outer_approximation(counter: Counter, seed: int, variant: str) -> dict:
    """Run the package, with or without the models of the constraints."""
    scenario = create_scenario(counter, seed, variant)
    memory = scenario.formulation.sub_problem_scenario_adapter.memory
    extra = {}
    if variant.startswith("points"):
        from benchmarks.integrated.constraints.points import points_master  # noqa: PLC0415

        options = dict(o.split("=") for o in variant.split(",")[1:])
        with points_master(counter, options) as extra, suppress(Stop):
            scenario.execute()
    else:
        with suppress(Stop):
            scenario.execute()
    boxes = list(memory.boxes.values())
    return {
        "boxes": len(boxes),
        "feasible": sum(not b.violation for b in boxes),
    } | extra


def descend(counter: Counter, start: np.ndarray) -> np.ndarray:
    """Run the constrained SLSQP of the other methods without bounds of boxes."""
    problem = OptimizationProblem(_space(start))
    problem.objective = MDOFunction(counter.f, "f", jac=counter.df)
    problem.add_constraint(
        MDOFunction(counter.g, "g", jac=counter.dg), constraint_type="ineq"
    )
    result = OptimizationLibraryFactory().execute(
        problem, algo_name="SLSQP", max_iter=1000
    )
    return np.clip(result.x_opt.real, 0, 1)


def multistart(counter: Counter, seed: int) -> dict:
    """Run descents from random points."""
    rng, starts = np.random.default_rng(seed), 0
    with suppress(Stop):
        while True:
            starts += 1
            descend(counter, rng.uniform(size=counter.n))
    return {"starts": starts}


def coordinate(counter: Counter, seed: int) -> dict:
    """Run ``coordinate.py`` on the exact penalty, with the constrained descent."""
    rng, n, m, starts = np.random.default_rng(seed), counter.n, 10, 1

    def merit(x: np.ndarray) -> float:
        return counter.f(x) + RHO * max(0.0, counter.g(x).max())

    with suppress(Stop):
        x, idle = rng.uniform(size=n), 0
        f = merit(x)
        while True:
            before = f
            for i in rng.permutation(n):

                def line(t: float, x: np.ndarray = x, i: int = i) -> float:
                    point = x.copy()
                    point[i] = t
                    return merit(point)

                samples = (np.arange(m) + rng.uniform()) / m
                k = int(np.argmin([line(t) for t in samples]))
                bounds = max(0, samples[k] - 1 / m), min(1, samples[k] + 1 / m)
                result = minimize_scalar(
                    line, bounds=bounds, method="bounded", options={"maxiter": 10}
                )
                if result.fun < f:
                    x[i], f = result.x, result.fun
            y = descend(counter, x)
            value = merit(y)
            if value < f:
                x, f = y, value
            idle = 0 if f < before - 1e-9 * max(1, abs(before)) else idle + 1
            if idle == 2:
                starts += 1
                x, idle = rng.uniform(size=n), 0
                f = merit(x)
    return {"starts": starts}


def run(method: str, name: str, seed: int, budget: int = 0) -> tuple[dict, Counter]:
    """Run a method and return its record."""
    logging.disable(logging.CRITICAL)
    warnings.filterwarnings("ignore")
    counter, begin = Counter(name, budget), time.time()
    if method in {"multistart", "coordinate"}:
        extra = globals()[method](counter, seed)
    else:
        extra = outer_approximation(counter, seed, method)
    return {
        "method": method,
        "problem": name,
        "seed": seed,
        "best": counter.best,
        "cost": counter.cost,
        "budget": counter.budget,
        "t": round(time.time() - begin, 1),
        **extra,
        "x": None if counter.x is None else counter.x.tolist(),
        "history": counter.history,
    }, counter


if __name__ == "__main__":
    row, _ = run(sys.argv[2], sys.argv[3], int(sys.argv[4]), *map(int, sys.argv[5:6]))
    with Path(sys.argv[1]).open("a") as file:
        file.write(json.dumps(row) + "\n")
    del row["history"], row["x"]
    print(row)
