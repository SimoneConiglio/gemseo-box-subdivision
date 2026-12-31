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
"""The outer approximation of the package on the domes, with their frequency constraints.

The constraints are given to GEMSEO as they are, where the other methods of
``benchmarks/release/dome.py`` share an exact penalty. The budget, the count of the analyses
and the score, the best penalized mass, are those of that module. ``multistart_plain`` is a
multistart with the same constrained SLSQP as the outer approximation.

Usage: ``dome_trial.py <file> <variant> <case> <seed> [<budget>]``, the variant being
``oa_main`` (violation cuts in the master), ``oa_sub`` (constraints in the sub-problems
only), ``oa_elastic`` (the formulation of the other methods: the violation is a variable, not
subdivided, whose cost is the penalty) or ``multistart_plain``.
"""

from __future__ import annotations

import json
import logging
import sys
import time
from contextlib import suppress
from pathlib import Path

import numpy as np
from gemseo.algos.design_space import DesignSpace
from gemseo.algos.opt.factory import OptimizationLibraryFactory
from gemseo.algos.optimization_problem import OptimizationProblem
from gemseo.core.discipline.discipline import Discipline
from gemseo.core.mdo_functions.mdo_function import MDOFunction

from benchmarks.release.dome import BUDGET
from benchmarks.release.dome import RHO
from benchmarks.release.dome import Model
from benchmarks.release.dome import Stop
from gemseo_box_subdivision import BoxSubdivisionScenario
from gemseo_box_subdivision import BoxSubdivisionSettings


class Dome(Discipline):
    """The mass, in units of 100 kg, and the constraints of a dome."""

    def __init__(self, model: Model, elastic: bool = False) -> None:  # noqa: D107
        super().__init__()
        self.elastic = elastic
        self.model, self.last = model, (None, None)
        x = np.zeros(model.n)
        self.io.input_grammar.update_from_data({"x": x})
        m = len(model.truss.limits)
        self.io.output_grammar.update_from_data({"f": np.zeros(1), "g": np.zeros(m)})
        self.default_input_data = {"x": x}
        if elastic:
            self.io.input_grammar.update_from_data({"s": np.zeros(1)})
            self.default_input_data = {"x": x, "s": np.zeros(1)}

    def analyse(self, x: np.ndarray) -> tuple:
        """Return an analysis, counted once for its values and gradients."""
        x = np.clip(np.asarray(x).real.astype(float), 0, 1)
        if self.last[0] is None or not np.array_equal(x, self.last[0]):
            self.last = x, self.model.analyse(x)
        return self.last[1]

    def _run(self, input_data):  # noqa: ANN001, ANN202
        _, mass, _, g, _ = self.analyse(input_data["x"])
        if self.elastic:
            s = float(input_data["s"].real[0])
            return {"f": np.array([mass + RHO * s]), "g": g - s}
        return {"f": np.array([mass]), "g": g}

    def _compute_jacobian(self, input_names=(), output_names=()) -> None:  # noqa: ANN001
        self._init_jacobian(input_names, output_names)
        _, _, slope, _, jacobian = self.analyse(self.io.data["x"])
        self.jac["f"]["x"] = slope[None].copy()
        self.jac["g"]["x"] = jacobian.copy()
        if self.elastic:
            self.jac["f"]["s"] = np.array([[RHO]])
            self.jac["g"]["s"] = -np.ones((len(jacobian), 1))


def _space(n: int, start: np.ndarray) -> DesignSpace:
    space = DesignSpace()
    space.add_variable("x", n, lower_bound=0.0, upper_bound=1.0, value=start)
    return space


def outer_approximation(model: Model, seed: int, variant: str) -> dict:
    """Run the version of the package tested by ``PROTOCOL2.md``, with its settings."""
    start = np.random.default_rng(seed).uniform(size=model.n)
    elastic, space = variant == "oa_elastic", _space(model.n, start)
    if elastic:
        space.add_variable("s", lower_bound=0.0, upper_bound=10.0, value=1.0)
    scenario = BoxSubdivisionScenario(
        [Dome(model, elastic)],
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
    scenario.add_constraint("g", constraint_type="ineq", main_level=variant == "oa_main")
    memory = scenario.formulation.sub_problem_scenario_adapter.memory
    with suppress(Stop):
        scenario.execute()
    boxes = list(memory.boxes.values())
    return {"boxes": len(boxes), "feasible": sum(not b.violation for b in boxes)}


def multistart(model: Model, seed: int) -> dict:
    """Run constrained SLSQP from the random starts of the other multistart."""
    rng, starts = np.random.default_rng(seed), 0
    with suppress(Stop):
        while True:
            starts += 1
            dome = Dome(model)
            problem = OptimizationProblem(_space(model.n, rng.uniform(size=model.n)))
            problem.objective = MDOFunction(
                lambda x, d=dome: d.analyse(x)[1], "f", jac=lambda x, d=dome: d.analyse(x)[2]
            )
            problem.add_constraint(
                MDOFunction(
                    lambda x, d=dome: d.analyse(x)[3],
                    "g",
                    jac=lambda x, d=dome: d.analyse(x)[4],
                ),
                constraint_type="ineq",
            )
            OptimizationLibraryFactory().execute(
                problem, algo_name="SLSQP", max_iter=1000
            )
    return {"starts": starts}


def run(variant: str, case: str, seed: int, budget: int = 0) -> dict:
    """Run a variant and return its score."""
    logging.disable(logging.CRITICAL)
    begin, model = time.time(), Model(case, budget or BUDGET[case])
    if variant == "multistart_plain":
        extra = multistart(model, seed)
    else:
        extra = outer_approximation(model, seed, variant)
    mass, _, g, _ = model.truss(model.x)
    step = max(1, len(model.history) // 40)
    return {
        "variant": variant,
        "case": case,
        "seed": seed,
        "best": 100 * model.best,
        "mass": mass,
        "violation": float(g.max()),
        "cost": model.cost,
        **extra,
        "history": [(c, round(100 * v, 4)) for c, v in model.history[::step]],
        "t": round(time.time() - begin, 1),
    }


if __name__ == "__main__":
    row = run(sys.argv[2], sys.argv[3], int(sys.argv[4]), *map(int, sys.argv[5:6]))
    with Path(sys.argv[1]).open("a") as file:
        file.write(json.dumps(row) + "\n")
    row.pop("history")
    print(row)
