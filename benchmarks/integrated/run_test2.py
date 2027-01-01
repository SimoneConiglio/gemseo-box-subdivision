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
"""Run ``PROTOCOL2.md``: ``run_test2.py <file> <method:mode>...``.

The mode is that of SLSQP: ``raw``, or ``always`` with the objective scaled by its first
gradient. The runs in the file are not repeated, so that a stopped test resumes.

Environment: ``PROBLEMS`` (``families`` for those of ``PROTOCOL3.md``), ``NMAX`` (largest dimension), ``SEEDS`` (such as ``9401,9402``), ``PART``
(``AB`` leaves out the problems turned by an angle), ``MOST`` (runs before the script
ends), ``LIMIT`` (seconds of a run), ``TRIES`` and ``J`` (runs at the same time).
"""

from __future__ import annotations

import contextlib
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from benchmarks.integrated import unseen

if os.environ.get("PROBLEMS") == "families":
    from benchmarks.integrated import families as unseen

LIMIT = int(os.environ.get("LIMIT", "1500"))
"""The seconds of a run, tried twice."""


def one(method: str, mode: str, name: str, n: int, seed: int) -> None:
    """Run a method and print its history."""
    from benchmarks.integrated import scaled_slsqp  # noqa: PLC0415
    from benchmarks.integrated.run_test import run_one  # noqa: PLC0415

    if mode != "raw":
        scaled_slsqp.install(mode)
    unseen.register()
    if method.startswith("coordinate"):
        run_coordinate(method, name, n, seed)
        return
    if method.startswith("pilot-"):
        run_pilot(method.removeprefix("pilot-"), name, n, seed)
        return
    run_one(method, name, n, seed)


def run_coordinate(method: str, name: str, n: int, seed: int) -> None:
    """Run the search one variable at a time, ``coordinate<samples>``."""
    from benchmarks.baselines import _starting_point  # noqa: PLC0415
    from benchmarks.integrated.coordinate import search  # noqa: PLC0415
    from benchmarks.integrated.run_test import BUDGET  # noqa: PLC0415
    from benchmarks.integrated.run_test import Over  # noqa: PLC0415
    from benchmarks.problems import PROBLEMS  # noqa: PLC0415

    problem, begin = PROBLEMS[name], time.time()
    history, cost = [], [0]

    def count() -> None:
        if cost[0] >= BUDGET:
            raise Over
        cost[0] += 1

    def objective(x):  # noqa: ANN001, ANN202
        count()
        value = float(problem.objective(x))
        if not history or value < history[-1][1]:
            history.append((cost[0], value))
        return value

    def gradient(x):  # noqa: ANN001, ANN202
        count()
        return problem.gradient(x)

    with contextlib.suppress(Over):
        search(
            objective,
            gradient,
            problem.lower_bound,
            problem.upper_bound,
            _starting_point(problem, n, seed),
            seed,
            int(method.removeprefix("coordinate")),
        )
    row = {"v": method, "p": name, "n": n, "s": seed, "best": history[-1][1]}
    row |= {"h": history, "t": round(time.time() - begin, 1), "used": cost[0]}
    print("R " + json.dumps(row))


def run_pilot(pilot: str, name: str, n: int, seed: int) -> None:
    """Run the common algorithm of ``pilots.py`` with a pilot."""
    from benchmarks.integrated import algorithm  # noqa: PLC0415
    from benchmarks.integrated import pilots  # noqa: PLC0415
    from benchmarks.integrated.run_test import BUDGET  # noqa: PLC0415

    begin, problem = time.time(), algorithm.Problem(name, n, BUDGET)
    extra = pilots.run(pilot, problem, seed)
    row = {"p": name, "n": n, "s": seed, "best": problem.best, "h": problem.h}
    row |= {"t": round(time.time() - begin, 1), "used": problem.c, **extra}
    print("\nR " + json.dumps(row), flush=True)
    os._exit(0)


def main(out: Path, variants: list[str]) -> None:
    """Run what is missing from the file."""
    rows = [json.loads(line) for line in out.open()] if out.exists() else []
    done = {(r["v"], r["p"], r["n"], r["s"]) for r in rows}
    largest = int(os.environ.get("NMAX", "1000"))
    runs = [r for r in unseen.RUNS if r[1] <= largest]
    if "SEEDS" in os.environ:
        runs = [r for r in runs if str(r[2]) in os.environ["SEEDS"].split(",")]
    if os.environ.get("PART") == "AB":
        runs = [r for r in runs if r[0] not in unseen.TURNED]
    todo = [(v, *r) for r in runs for v in variants if (v, *r) not in done]
    left = len(todo)
    todo = todo[: int(os.environ.get("MOST", "100000"))]

    def launch(task: tuple) -> None:
        variant, name, n, seed = task
        command = [sys.executable, "-W", "ignore", __file__, "one"]
        command += [*variant.split(":"), name, str(n), str(seed)]
        for _ in range(int(os.environ.get("TRIES", "2"))):
            try:
                result = subprocess.run(  # noqa: S603
                    command, capture_output=True, text=True, timeout=LIMIT, check=False
                )
            except subprocess.TimeoutExpired:
                print("TIMEOUT", task, flush=True)
                continue
            lines = [x[2:] for x in result.stdout.splitlines() if x.startswith("R ")]
            if not lines:
                print("FAILED", task, result.stderr[-500:], flush=True)
                return
            row = json.loads(lines[0]) | {"v": variant}
            break
        else:
            row = {"v": variant, "p": name, "n": n, "s": seed, "best": None}
            row |= {"h": [], "t": LIMIT, "used": 0}
        with out.open("a") as file:
            file.write(json.dumps(row) + "\n")

    with ThreadPoolExecutor(int(os.environ.get("J", "4"))) as pool:
        list(pool.map(launch, todo))
    print("DONE", len(todo), "LEFT AT THE START", left)


if __name__ == "__main__":
    if sys.argv[1] == "one":
        one(*sys.argv[2:5], int(sys.argv[5]), int(sys.argv[6]))
    else:
        main(Path(sys.argv[1]), sys.argv[2:])
