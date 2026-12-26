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
"""Compare the encodings of the intervals, one run per process.

Usage:
    python -m benchmarks.compare_encodings run <method> <problem> <dim> <seed>
    python -m benchmarks.compare_encodings all <out.jsonl> <dim> <methods> [<problems>]

``all`` skips the runs already in the file, so that it resumes. The methods are
``thermometer`` (ten intervals, bit k being one from interval k on),
``multires_8`` and ``multires_16`` (three and four binary levels),
``onehot_highs`` (ten intervals, one-hot, with the solver of the thermometer)
and any name of ``benchmarks.variants``.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

SEEDS = (
    11, 101, 202, 303, 404, 505, 606, 707, 808, 909,
    1010, 1111, 1212, 1313, 1414, 1515, 1616, 1717, 1818, 1919,
)  # fmt: skip
PROBLEM_NAMES = ("rastrigin", "ackley", "styblinski_tang", "griewank")
HIGHS = {
    "master_milp_solver": "highs",
    "master_node_limit": 1000,
    "master_time_limit": 600_000,
}
M = 10


def install_thermometer() -> None:
    """Make the levels of the multi-resolution encoding the bits of a thermometer."""
    import gemseo
    import numpy as np
    from gemseo.core.mdo_functions.mdo_function import MDOFunction
    from gemseo.core.mdo_functions.mdo_linear_function import MDOLinearFunction
    from gemseo_bilevel_outer_approximation.algos.opt.core import (
        outer_approximation_optimizer as core,
    )

    from gemseo_box_subdivision import scenario
    from gemseo_box_subdivision.subdivisions.multi_resolution import MultiResolution

    class Thermometer(MultiResolution):
        """Bit k of a component is one when its interval is k or beyond."""

        def __init__(self, lower_bounds, upper_bounds, branching, levels) -> None:
            super().__init__(lower_bounds, upper_bounds, 2, M - 1)
            self._lb = {n: np.atleast_1d(b) for n, b in lower_bounds.items()}
            self._ub = {n: np.atleast_1d(b) for n, b in upper_bounds.items()}

        @property
        def resolution(self) -> int:
            return M

        def get_digit_values(self, level):
            return np.array([0.0, 1.0 / M])

        def compute_bounds(self, name, one_hots):
            lower, width = self._lb[name], self._ub[name] - self._lb[name]
            count = sum(
                np.asarray(o).reshape(lower.size, 2) @ self.get_digit_values(1)
                for o in one_hots
            )
            bound = lower + width * count
            return bound, bound + width / M

        def locate(self, name, value):
            lower, width = self._lb[name], self._ub[name] - self._lb[name]
            index = ((np.asarray(value) - lower) / width * M).astype(int)
            index = index.clip(0, M - 1)
            codes = []
            for k in range(1, M):
                one_hot = np.zeros((lower.size, 2))
                one_hot[np.arange(lower.size), (index >= k).astype(int)] = 1.0
                codes.append(one_hot.ravel())
            return codes

    scenario.MultiResolution = Thermometer
    build = core.OuterApproximationOptimizer._build_milp_problem

    def monotone(self, *args, **kwargs):
        problem = build(self, *args, **kwargs)
        size = problem.design_space.get_size("alpha")
        n = size // (2 * (M - 1))
        for k in range(1, M - 1):
            for j in range(n):
                row = np.zeros(size + 1)
                row[k * 2 * n + 2 * j + 1] = 1.0
                row[(k - 1) * 2 * n + 2 * j + 1] = -1.0
                problem.add_constraint(
                    MDOLinearFunction(
                        row,
                        f"monotone bits {k} {j}",
                        input_names=["alpha", "eta"],
                        expr="",
                    ),
                    value=0.0,
                    constraint_type=MDOFunction.ConstraintType.INEQ,
                )
        return problem

    core.OuterApproximationOptimizer._build_milp_problem = monotone
    compute_doe = gemseo.compute_doe

    def monotone_doe(*args, **kwargs):
        # Uniform over the intervals: random bits would favour the central ones.
        out = np.array(compute_doe(*args, **kwargs))
        n = out.shape[1] // (M - 1)
        rng = np.random.default_rng(kwargs.get("seed", 0))
        index = rng.integers(0, M, (len(out), n))
        codes = np.arange(1, M)[None, :, None] <= index[:, None, :]
        return codes.astype(out.dtype).reshape(len(out), -1)

    gemseo.compute_doe = monotone_doe


def run(method: str, problem_name: str, dimension: int, seed: int) -> dict:
    """Return the outcome of one run."""
    from benchmarks import variants
    from benchmarks.problems import PROBLEMS

    problem = PROBLEMS[problem_name]
    budget = {2: 1000, 5: 2500, 10: 2500}[dimension]
    begin = time.time()
    if method == "thermometer":
        install_thermometer()
        settings = {"n_subdivisions": 2, "levels": M - 1, "sweep": HIGHS}
    elif method in {"multires_8", "multires_16"}:
        settings = {"n_subdivisions": 2, "levels": 3 if method.endswith("8") else 4}
    elif method == "onehot_highs":
        settings = {"n_subdivisions": M, "sweep": HIGHS}
    else:
        settings = None
    if settings is None:
        result = variants.run(method, problem, dimension, seed, budget)
    else:
        result = variants.run_swept(
            method, problem, dimension, seed, budget, **settings
        )
    return {
        "method": method,
        "problem": problem_name,
        "dimension": dimension,
        "seed": seed,
        "best": float(result.best),
        "cost": int(result.cost_adjoint),
        "history": [float(v) for v in result.history],
        "time_s": time.time() - begin,
    }


def run_all(out: str, dimension: str, methods: str, problems: str = "") -> None:
    """Run every missing run, one process each, on all the processors."""
    path = Path(out)
    path.parent.mkdir(parents=True, exist_ok=True)
    done = set()
    if path.exists():
        for line in path.read_text().splitlines():
            r = json.loads(line)
            done.add((r["method"], r["problem"], r["seed"]))
    names = problems.split(",") if problems else PROBLEM_NAMES
    tasks = [
        (m, p, s)
        for m in methods.split(",")
        for s in SEEDS
        for p in names
        if (m, p, s) not in done
    ]
    environment = {**os.environ, "OMP_NUM_THREADS": "1", "PYTHONPATH": "src:."}

    def launch(task) -> None:
        m, p, s = task
        command = [sys.executable, "-m", "benchmarks.compare_encodings", "run"]
        process = subprocess.run(
            [*command, m, p, dimension, str(s)],
            env=environment, capture_output=True, text=True, check=False,
        )  # fmt: skip
        lines = [x for x in process.stdout.splitlines() if x.startswith("RESULT ")]
        if not lines:
            print("FAILED", task, process.stderr[-500:], flush=True)
            return
        with path.open("a") as file:
            file.write(lines[0].removeprefix("RESULT ") + "\n")
        r = json.loads(lines[0].removeprefix("RESULT "))
        print(m, p, s, round(r["best"], 3), f"{r['time_s']:.0f}s", flush=True)

    with ThreadPoolExecutor(os.cpu_count()) as pool:
        list(pool.map(launch, tasks))
    print("ALL DONE", len(path.read_text().splitlines()), "runs in", out)


if __name__ == "__main__":
    if sys.argv[1] == "run":
        outcome = run(sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]))
        print("\nRESULT " + json.dumps(outcome), flush=True)
    else:
        run_all(*sys.argv[2:])
