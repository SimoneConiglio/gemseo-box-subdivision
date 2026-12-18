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
"""Compare the method with the baselines on problems kept hard for a local solver.

The Ackley and Griewank functions become easier for a gradient-based local solver
as the dimension grows, and the Rastrigin and Styblinski-Tang functions are
separable, a structure aligned with the boxes of the subdivision. Six problems
are added, from the same twenty starting points:

- separable: the Schwefel 2.26 and Michalewicz functions;
- not separable: the Levy function in the form of Levy and Montalvo, the Lunacek
  bi-Rastrigin function, and the Rastrigin and Styblinski-Tang functions rotated
  about their minimizer by a random orthogonal matrix.

They are solved in five, ten and twenty dimensions with a budget of $2500$
equivalent evaluations, by the configurations of the method and by the
baselines of :mod:`benchmarks.run_dimensions` (and EGO with its $500$
evaluations, and the multistart algorithm with ten starting points, in five
dimensions). A single local optimization from the starting point (``local``)
measures how easy each problem is for a local solver; it is also run on the
four problems of the other studies, in two to twenty dimensions. A problem is
*locally easy* in a dimension when this run reaches the optimum from at least
half of the starting points.

The targets of the data profiles are generated from the runs of all the methods
on each problem and dimension. The method is compared with each other one by
the tests of :mod:`benchmarks.statistics`, the Holm correction running over the
problems and the other methods, and the areas are pooled by class of problems.

Each run is made in a process of its own group of twenty, which CBC may abort;
the runs of an aborted group are made again one per process, and a run aborting
again counts as a failure. The runs are kept in ``benchmarks/shards/problems``,
the summaries in ``docs/_static/problems.json``.

```shell
OMP_NUM_THREADS=1 BENCHMARK_COMPACT_HISTORY=1 python -m benchmarks.run_problems
```
"""

from __future__ import annotations

import json
import os
import signal
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from statistics import median

from benchmarks import data_profiles
from benchmarks.problems import PROBLEMS
from benchmarks.run_statistics import SEEDS
from benchmarks.statistics import compare
from benchmarks.statistics import compare_areas
from benchmarks.statistics import run_area

NEW_PROBLEMS = (
    "schwefel",
    "michalewicz",
    "levy",
    "lunacek",
    "rastrigin_rotated",
    "styblinski_tang_rotated",
)
"""The problems added here."""

SEPARABLE = ("schwefel", "michalewicz", "rastrigin", "styblinski_tang")
"""The separable problems."""

DIMENSIONS = (5, 10, 20)
"""The numbers of design variables of the added problems."""

LOCAL_DIMENSIONS = (2, 5, 10, 20)
"""The numbers of design variables of the local runs on the other problems."""

BUDGET = 2500
"""The budget of every method but EGO."""

BASELINES = (
    "multistart",
    "multistart_10",
    "cmaes",
    "ipop_cmaes",
    "direct",
    "direct_global",
    "mlsl",
    "tunneling",
)
"""The baselines run in every dimension."""

METHODS = {
    5: ("density_10", "swept", *BASELINES, "egobox", "local"),
    10: ("swept", "density_10", *BASELINES, "local"),
    20: ("swept", "density_10", *BASELINES, "local"),
}
"""The methods, by dimension, the reference first; the local run measures the
difficulty of the problems and is not compared with the others."""

EASY_FRACTION = 0.5
"""The fraction of the starting points from which the local run reaches the
optimum above which a problem is locally easy."""

SHARDS = Path(__file__).parent / "shards" / "problems"
"""The directory of the runs, one file per dimension, method and problem."""

ABORTS = SHARDS / "aborts.json"
"""The runs aborted twice or stopped at the time limit, counted as failures."""

RUN_TIMEOUT = 7200.0
"""The wall time after which a group of runs is stopped, in seconds."""

OUTPUT = data_profiles.OUTPUT.with_name("problems.json")
"""The file of the summaries."""


def _budget(method: str, dimension: int = 5) -> int:
    """Return the budget of a method, $500n$ up to five variables, $2500$ above."""
    if method == "egobox":
        return data_profiles.EGO_BUDGET
    return min(BUDGET, data_profiles.budget_of(method, dimension))


def _shard(dimension: int, method: str, problem: str) -> Path:
    """Return the file of the runs of a method on a problem."""
    return SHARDS / f"{dimension}-{method}-{problem}.jsonl"


def _collect(
    dimension: int, method: str, problem: str, seeds: tuple[int, ...]
) -> int | None:
    """Make some runs in a process of their own.

    Returns:
        The return code of the process,
        or ``None`` if it was stopped at :data:`RUN_TIMEOUT`.
    """
    code = (
        "from benchmarks import data_profiles;"
        "from pathlib import Path;"
        f"data_profiles.collect({dimension}, ({method!r},),"
        f" problem_names=({problem!r},), seeds={seeds!r},"
        f" max_workers=1, cache=Path({str(_shard(dimension, method, problem))!r}),"
        f" budget={_budget(method, dimension)})"
    )
    with subprocess.Popen(  # noqa: S603
        [sys.executable, "-c", code],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        start_new_session=True,
    ) as process:
        try:
            return process.wait(timeout=RUN_TIMEOUT * len(seeds))
        except subprocess.TimeoutExpired:
            os.killpg(process.pid, signal.SIGKILL)
            process.wait()
            return None


def _done(dimension: int, method: str, problem: str) -> set[int]:
    """Return the seeds of the finished runs."""
    path = _shard(dimension, method, problem)
    if not path.exists():
        return set()
    return {json.loads(line)["seed"] for line in path.read_text().splitlines()}


def _aborts() -> list[list]:
    """Return the runs counted as failures."""
    return json.loads(ABORTS.read_text()) if ABORTS.exists() else []


def _group(task: tuple[int, str, str]) -> list[list]:
    """Make the missing runs of a method on a problem.

    A group whose process fails is made again one run per process, and a run
    failing again or stopped at the time limit is counted as a failure.

    Returns:
        The runs counted as failures, as dimension, method, problem and seed.
    """
    dimension, method, problem = task
    known = [a[3] for a in _aborts() if a[:3] == [dimension, method, problem]]
    missing = tuple(
        s
        for s in SEEDS
        if s not in _done(dimension, method, problem) and s not in known
    )
    if not missing or _collect(dimension, method, problem, missing) == 0:
        return [[dimension, method, problem, seed] for seed in known]
    aborts = [[dimension, method, problem, seed] for seed in known]
    for seed in missing:
        if seed not in _done(dimension, method, problem):
            if _collect(dimension, method, problem, (seed,)) != 0:
                aborts.append([dimension, method, problem, seed])
            print("aborted", dimension, method, problem, seed, flush=True)  # noqa: T201
    return aborts


def _tasks() -> list[tuple[int, str, str]]:
    """Return the groups of runs, the cheapest first."""
    tasks = [
        (dimension, "local", problem)
        for dimension in LOCAL_DIMENSIONS
        for problem in (*data_profiles.PROBLEM_NAMES, *NEW_PROBLEMS)
    ]
    tasks += [
        (dimension, method, problem)
        for dimension in DIMENSIONS
        for method in METHODS[dimension]
        for problem in NEW_PROBLEMS
        if method != "local"
    ]
    return tasks


def _runs(dimension: int, methods: tuple[str, ...], problems: tuple[str, ...]):  # noqa: ANN202
    """Return the finished runs, as results of :mod:`benchmarks.data_profiles`."""
    results = {}
    for method in methods:
        for problem in problems:
            path = _shard(dimension, method, problem)
            if path.exists():
                results.update(data_profiles._read_cache(path))
    return list(results.values())


def _table(  # noqa: ANN001
    results, aborts: list[list], dimension: int, areas: bool = True
) -> tuple[dict, dict]:
    """Return the outcome of every run and the targets of each problem.

    The areas are computed only when ``areas`` is true, the histories of the
    local runs being too short to generate the targets from.
    """
    targets = data_profiles.compute_targets(results) if areas else {}
    table = {}
    for result in results:
        optimum = PROBLEMS[result.problem].optimum(dimension)
        gap = result.best - optimum
        table[result.method, result.problem, result.seed] = {
            "gap": gap,
            "cost": result.cost_adjoint,
            "reached": gap <= data_profiles.TOLERANCE * max(1.0, abs(optimum)),
            "area": run_area(
                list(result.history),
                targets[result.problem],
                _budget(result.method, dimension),
            )
            if areas
            else 0.0,
        }
    for d, method, problem, seed in aborts:
        if d == dimension:
            table[method, problem, seed] = {
                "gap": float("inf"),
                "cost": _budget(method, dimension),
                "reached": False,
                "area": 0.0,
            }
    return table, targets


def _summary(table: dict, methods: tuple[str, ...], problems: tuple[str, ...]) -> dict:
    """Return the successes, median distances, costs and areas of the methods."""
    return {
        method: {
            problem: {
                "reached": sum(table[method, problem, s]["reached"] for s in SEEDS),
                "median_gap": median(table[method, problem, s]["gap"] for s in SEEDS),
                "median_cost": median(table[method, problem, s]["cost"] for s in SEEDS),
                "area": sum(table[method, problem, s]["area"] for s in SEEDS)
                / len(SEEDS),
            }
            for problem in problems
            if all((method, problem, s) in table for s in SEEDS)
        }
        for method in methods
    }


def _local(aborts: list[list]) -> dict:
    """Return the number of starting points from which the local run succeeds."""
    output = {}
    for dimension in LOCAL_DIMENSIONS:
        problems = (*data_profiles.PROBLEM_NAMES, *NEW_PROBLEMS)
        table, _ = _table(
            _runs(dimension, ("local",), problems), aborts, dimension, areas=False
        )
        output[str(dimension)] = {
            problem: sum(table["local", problem, s]["reached"] for s in SEEDS)
            for problem in problems
        }
    return output


def main() -> None:
    """Make the runs and write their summaries."""
    SHARDS.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(4) as executor:
        aborts = [a for group in executor.map(_group, _tasks()) for a in group]
    ABORTS.write_text(json.dumps(aborts) + "\n")
    local = _local(aborts)
    output = {"local": local, "aborts": aborts, "dimensions": {}}
    for dimension in DIMENSIONS:
        methods = tuple(m for m in METHODS[dimension] if m != "local")
        table, targets = _table(
            _runs(dimension, methods, NEW_PROBLEMS), aborts, dimension
        )
        reference, others = methods[0], methods[1:]
        hard = tuple(
            p for p in NEW_PROBLEMS if local[str(dimension)][p] < EASY_FRACTION * 20
        )
        classes = {
            "all": NEW_PROBLEMS,
            "hard": hard,
            "separable": tuple(p for p in hard if p in SEPARABLE),
            "not_separable": tuple(p for p in hard if p not in SEPARABLE),
        }
        output["dimensions"][str(dimension)] = {
            "targets": targets,
            "summary": _summary(table, methods, NEW_PROBLEMS),
            "tests": compare(table, reference, others, NEW_PROBLEMS),
            "areas": {
                name: compare_areas(table, reference, others, problems)
                for name, problems in classes.items()
                if problems
            },
            "classes": classes,
        }
        print(dimension, json.dumps(output["dimensions"][str(dimension)]["summary"]))  # noqa: T201
    OUTPUT.write_text(json.dumps(output, indent=1) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
