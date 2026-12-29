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
"""Local optima of GGP problems with constraints: MMA from random poses of the bars.

The complete pipeline of GGP is used, with the void of the bracket and the stress
constraint, whose allowable is fixed so that the constraint is a function of the
design only.

Usage, from the GGP repository:
    python screen_stress.py <preset> <limit or 0> <first> <last> <iterations> <out>
        [<designs optimized without the constraint>]
"""

from __future__ import annotations

import dataclasses
import importlib
import json
import sys
import time
from pathlib import Path

import numpy as np
from ggp.optimization import pipeline
from ggp.problem.loader import load_problem

sys.path[:0] = [str(Path(__file__).resolve().parents[1] / "cantilever")]

preset, limit, first, last, max_iter, out, *designs = sys.argv[1:]
limit = float(limit)
importlib.import_module("fast_mma").install()
spec = load_problem(f"ggp/cli/presets/{preset}.yaml")
constraints = []
for constraint in spec.constraints:
    if constraint.name == "stress":
        if not limit:
            continue
        params = {**constraint.params, "sigma_limit": limit, "adaptive": False}
        constraint = dataclasses.replace(constraint, params=params)
    constraints.append(constraint)
spec = dataclasses.replace(
    spec,
    constraints=constraints,
    solver=dataclasses.replace(
        spec.solver, max_iter=int(max_iter), fem_solver="direct"
    ),
)
stored = {}
if designs:
    # The recipe of GGP: the design optimized without the constraint is the starting
    # point, and the step of MMA is halved.
    for text in Path(designs[0]).read_text().splitlines():
        item = json.loads(text)
        if not item["limit"]:
            stored[item["start"]] = item["x"]
    options = {
        **spec.solver.options,
        "max_optimization_step": 0.005,
        "initial_asymptotes_distance": 0.005,
        "max_asymptote_distance": 0.005,
    }
    spec = dataclasses.replace(
        spec, solver=dataclasses.replace(spec.solver, options=options)
    )


def implicit_term(physics, adjoint):
    """Return the implicit term of the gradient, null in the void of the bracket.

    The method of GGP leaves it nonzero in the void, whose stiffness does not depend
    on the design.
    """
    dofs = np.asarray(physics.cell_dofs)
    u, v = physics.last_u[dofs], adjoint[dofs]
    out = -physics.dE_drho * np.einsum("ei,ij,ej->e", v, physics.ke_ref, u)
    out[physics.empty_elements] = 0.0
    return out


pipeline.GGPPhysicsDiscipline.dstiffness_sensitivity = implicit_term
scenarios = []
create = pipeline.create_scenario


def record(*args, **kwargs):
    """Keep the scenario."""
    scenarios.append(create(*args, **kwargs))
    return scenarios[-1]


pipeline.create_scenario = record
default_init = pipeline.GGPPipeline._make_init


def random_init(*args, **kwargs):
    """Draw the poses of the bars."""
    x0 = default_init(*args, **kwargs)
    for slot in (0, 1, 4):
        x0[slot::6] = rng.uniform(size=x0[slot::6].size)
    return x0


pipeline.GGPPipeline._make_init = staticmethod(random_init)
for start in range(int(first), int(last)):
    rng = np.random.default_rng(start)
    begin = time.time()
    pipeline.GGPPipeline(spec, x0=stored.get(start), overrides={"Emin": 1e-6}).run()
    optimum = scenarios[-1].formulation.optimization_problem
    solution = optimum.solution
    history = []
    for values in optimum.database.values():
        value = values.get(optimum.standardized_objective_name)
        worst = max(np.max(values.get(c.name, np.inf)) for c in optimum.constraints)
        value = (
            float(np.ravel(value)[0]) if value is not None and worst <= 1e-2 else np.inf
        )
        history.append(min([value, *history[-1:]]))
    half = history[len(history) // 2]
    line = {
        "half": float(np.exp(half) - 1) if np.isfinite(half) else None,
        "preset": preset,
        "limit": limit,
        "start": start,
        "C": float(np.exp(solution.f_opt) - 1),
        "feasible": bool(solution.is_feasible),
        "constraints": {
            k: float(np.max(v)) for k, v in solution.constraint_values.items()
        },
        "designs": len(optimum.database),
        "seconds": time.time() - begin,
        "x": np.round(solution.x_opt, 4).tolist(),
    }
    with Path(out).open("a") as stream:
        stream.write(json.dumps(line) + "\n")
    print("START", {k: v for k, v in line.items() if k != "x"}, flush=True)
