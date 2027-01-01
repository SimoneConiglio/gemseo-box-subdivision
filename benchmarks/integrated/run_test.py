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
"""Run the test of PROTOCOL.md: ``run_test.py <out> <method>...``, resumable.

The package under test is the one on ``PYTHONPATH``; the environment variable ``J`` sets
the number of runs at a time.
"""

from __future__ import annotations

import contextlib
import dataclasses
import json
import logging
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from benchmarks.integrated import bbob
from benchmarks.problems import PROBLEMS

BUDGET = 2500
GP = "gp,share=.5,dist=.25,ad=1,pts=10,reserve=10,loc=1"
METHODS = ("oa", "gp", "multistart", "dirmin_paired", "ipop_cmaes")
BEAMS = (
    ("beam_simple_1.5", 10),
    ("beam_clamped_3", 10),
    ("beam_clamped_1.5", 20),
    ("beam_clamped_3", 20),
)
RUNS = [
    *(
        (f"bbob_f{k}_i{i}", n, 9300 + i)
        for i in range(1, 6)
        for n in (10, 20)
        for k in bbob.FUNCTIONS
    ),
    *((name, n, seed) for seed in range(9301, 9306) for name, n in BEAMS),
]


class Over(BaseException):
    """The budget is spent."""


def run_one(method: str, name: str, n: int, seed: int) -> None:
    """Run a method and print the history of its best values."""
    logging.disable(logging.CRITICAL)
    bbob.register(range(1, 6))
    problem = PROBLEMS[name]
    begin = time.time()
    history, cost = [], [0]

    def objective(x):  # noqa: ANN001, ANN202
        if method.startswith("oa") and cost[0] >= BUDGET:
            raise Over
        cost[0] += 1
        value = float(problem.objective(x))
        if cost[0] <= BUDGET and (not history or value < history[-1][1]):
            history.append((cost[0], value))
        return value

    def gradient(x):  # noqa: ANN001, ANN202
        if method.startswith("oa") and cost[0] >= BUDGET:
            raise Over
        cost[0] += 1
        return problem.gradient(x)

    counted = dataclasses.replace(problem, objective=objective, gradient=gradient)
    PROBLEMS[name] = counted
    if method.startswith("oa"):
        run_oa(counted, n, seed, int(method.removeprefix("oa") or 6))
    elif method == "gp":
        from benchmarks.release import algorithm  # noqa: PLC0415

        algorithm.run(GP, name, n, seed)
    else:
        from benchmarks import baselines  # noqa: PLC0415

        baselines.run(method, counted, n, seed, BUDGET)
    row = {"v": method, "p": name, "n": n, "s": seed, "best": history[-1][1]}
    row |= {"h": history, "t": round(time.time() - begin, 1), "used": cost[0]}
    print("R " + json.dumps(row))


def run_oa(problem, n: int, seed: int, iterations: int = 6) -> None:  # noqa: ANN001
    """Run the outer approximation of the package, ``oa<iterations>``."""
    from benchmarks.baselines import BudgetedCounter  # noqa: PLC0415
    from benchmarks.baselines import Objective  # noqa: PLC0415
    from benchmarks.baselines import _design_space  # noqa: PLC0415
    from benchmarks.baselines import _starting_point  # noqa: PLC0415

    from gemseo_box_subdivision import BoxSubdivisionScenario  # noqa: PLC0415
    from gemseo_box_subdivision import BoxSubdivisionSettings  # noqa: PLC0415

    scenario = BoxSubdivisionScenario(
        [Objective(BudgetedCounter(problem, n, 10**9, True), n)],
        "f",
        _design_space(problem, n, _starting_point(problem, n, seed)),
        n_subdivisions=10,
        settings=BoxSubdivisionSettings(
            adaptive_correction="fitted",
            n_parallel_points=4,
            sub_problem_max_iter=iterations,
            max_iter=10000,
            stall_before_stop=10**6,
        ),
    )
    with contextlib.suppress(Over):
        scenario.execute()


def main(out: Path, methods: list[str]) -> None:
    """Run what is missing from the file."""
    rows = [json.loads(line) for line in out.open()] if out.exists() else []
    done = {(r["v"], r["p"], r["n"], r["s"]) for r in rows}
    todo = [(m, *run) for run in RUNS for m in methods if (m, *run) not in done]

    def launch(task) -> None:  # noqa: ANN001
        command = [sys.executable, "-W", "ignore", __file__, "one", *map(str, task)]
        try:
            result = subprocess.run(  # noqa: S603
                command, capture_output=True, text=True, timeout=1500, check=False
            )
        except subprocess.TimeoutExpired:
            print("TIMEOUT", task, flush=True)
            return
        lines = [x[2:] for x in result.stdout.splitlines() if x.startswith("R ")]
        if lines:
            with out.open("a") as file:
                file.write(lines[0] + "\n")
        else:
            print("FAILED", task, result.stderr[-400:], flush=True)

    with ThreadPoolExecutor(int(os.environ.get("J", "4"))) as pool:
        list(pool.map(launch, todo))
    print("DONE", len(todo))


if __name__ == "__main__":
    if sys.argv[1] == "one":
        run_one(sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]))
    else:
        main(Path(sys.argv[1]), sys.argv[2:] or list(METHODS))
