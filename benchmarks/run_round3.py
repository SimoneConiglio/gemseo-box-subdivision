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
"""The runs of the third review round of the paper.

- ``restarted``: the configuration compared with the baselines, run again from
  random points until the budget is spent, on the ten problems of
  :mod:`benchmarks.run_problems` in five, ten and twenty dimensions. The first
  of these runs is that of the configuration, so that its outcome and the
  evaluations it uses are read off the same runs.
- ``seeded``: the configuration with its initial boxes drawn with the seed of the
  starting point, on the added problems in five dimensions.
- the Rastrigin, Ackley, Styblinski-Tang and Griewank functions with bounds
  shifted so that their minimizer lies neither near a face nor near the centre
  of its box (suffix ``_shifted``), in five dimensions, by the two
  configurations, the baselines but EGO, and the local run.

The runs are kept in ``benchmarks/shards/problems``, the summaries in
``docs/_static/round3.json``. The runs of :mod:`benchmarks.run_problems` are
made first, and its summaries written.

```shell
OMP_NUM_THREADS=1 BENCHMARK_COMPACT_HISTORY=1 python -m benchmarks.run_round3
```
"""

from __future__ import annotations

import json
from concurrent.futures import ThreadPoolExecutor
from statistics import median

from benchmarks import data_profiles
from benchmarks import run_problems
from benchmarks.problems import PROBLEMS
from benchmarks.run_statistics import SEEDS
from benchmarks.statistics import compare
from benchmarks.statistics import compare_areas
from benchmarks.statistics import holm
from benchmarks.statistics import mcnemar

ORIGINAL = tuple(data_profiles.PROBLEM_NAMES)
"""The problems used to select the settings of the method."""

ALL = (*ORIGINAL, *run_problems.NEW_PROBLEMS)
"""The ten problems of the comparison."""

SHIFTED = tuple(f"{name}_shifted" for name in ORIGINAL)
"""The problems used to select the settings, with shifted bounds."""

SHIFTED_METHODS = ("density_10", "swept", *run_problems.BASELINES)
"""The methods run on the shifted problems, the reference first."""

ABORTS = run_problems.SHARDS / "aborts-round3.json"
"""The runs of this study aborted twice or stopped at the time limit."""

OUTPUT = data_profiles.OUTPUT.with_name("round3.json")
"""The file of the summaries."""


def _tasks() -> list[tuple[int, str, str]]:
    """Return the groups of runs, the cheapest first."""
    tasks = [(5, "local", problem) for problem in SHIFTED]
    tasks += [(5, m, p) for m in SHIFTED_METHODS for p in SHIFTED]
    tasks += [(5, "seeded", problem) for problem in run_problems.NEW_PROBLEMS]
    tasks += [
        (dimension, "restarted", problem)
        for dimension in run_problems.DIMENSIONS
        for problem in ALL
    ]
    return tasks


def _reached(problem: str, dimension: int, value: float) -> bool:
    """Return whether a value reaches the optimum of a problem."""
    optimum = PROBLEMS[problem].optimum(dimension)
    return value - optimum <= data_profiles.TOLERANCE * max(1.0, abs(optimum))


def _restarted(aborts: list[list]) -> dict:
    """Compare the restarted configuration with its first run and the baselines.

    The first run of the restarted configuration is the configuration: its
    outcome is the best value after the evaluations it used.
    """
    output = {}
    for dimension in run_problems.DIMENSIONS:
        runs = {
            (r.problem, r.seed): r
            for r in run_problems._runs(dimension, ("restarted",), ALL)
        }
        problems = tuple(p for p in ALL if all((p, s) in runs for s in SEEDS))
        rows = {}
        for problem in problems:
            results = [runs[problem, seed] for seed in SEEDS]
            first = [
                _reached(
                    problem, dimension, r.history[min(r.ends[0], len(r.history)) - 1]
                )
                for r in results
            ]
            restarted = [_reached(problem, dimension, r.best) for r in results]
            only_restarted, only_first, p_value = mcnemar(restarted, first)
            rows[problem] = {
                "reached_configuration": sum(first),
                "reached_restarted": sum(restarted),
                "median_evaluations_configuration": median(r.ends[0] for r in results),
                "median_runs": median(len(r.ends) for r in results),
                "only_restarted": only_restarted,
                "only_configuration": only_first,
                "p_success": p_value,
            }
        for row, corrected in zip(
            rows.values(),
            holm([row["p_success"] for row in rows.values()]),
            strict=True,
        ):
            row["p_success_holm"] = corrected
        baselines = tuple(
            m for m in run_problems.METHODS[dimension][1:] if m != "local"
        )
        new = tuple(p for p in run_problems.NEW_PROBLEMS if p in problems)
        table, _ = run_problems._table(
            run_problems._runs(dimension, ("restarted", *baselines), new),
            aborts,
            dimension,
            areas=False,
        )
        output[str(dimension)] = {
            "problems": rows,
            "tests": compare(table, "restarted", baselines, new),
        }
    return output


def _seeded(aborts: list[list]) -> dict:
    """Compare the seeded configuration with the configuration and the baselines."""
    others = tuple(m for m in run_problems.METHODS[5] if m != "local")
    problems = run_problems.NEW_PROBLEMS
    table, _ = run_problems._table(
        run_problems._runs(5, ("seeded", *others), problems), aborts, 5, areas=False
    )
    return {
        "summary": run_problems._summary(table, ("seeded", *others), problems),
        "tests_configuration": compare(table, "seeded", others[:1], problems),
        "tests": compare(table, "seeded", others[1:], problems),
    }


def _shifted(aborts: list[list]) -> dict:
    """Compare the configuration with the baselines on the shifted problems."""
    table, targets = run_problems._table(
        run_problems._runs(5, SHIFTED_METHODS, SHIFTED), aborts, 5
    )
    local, _ = run_problems._table(
        run_problems._runs(5, ("local",), SHIFTED), aborts, 5, areas=False
    )
    reference, others = SHIFTED_METHODS[0], SHIFTED_METHODS[1:]
    return {
        "local": {
            p: sum(local["local", p, s]["reached"] for s in SEEDS) for p in SHIFTED
        },
        "summary": run_problems._summary(table, SHIFTED_METHODS, SHIFTED),
        "tests": compare(table, reference, others, SHIFTED),
        "areas": compare_areas(table, reference, others, SHIFTED),
        "targets": targets,
    }


def main() -> None:
    """Make the runs and write their summaries."""
    run_problems.main()
    known = json.loads(ABORTS.read_text()) if ABORTS.exists() else []
    with ThreadPoolExecutor(4) as executor:
        aborts = [
            a for group in executor.map(run_problems._group, _tasks()) for a in group
        ]
    aborts = [list(a) for a in {tuple(a) for a in known + aborts}]
    ABORTS.write_text(json.dumps(sorted(aborts)) + "\n")
    aborts += json.loads(run_problems.ABORTS.read_text())
    output = {
        "aborts": aborts,
        "restarted": _restarted(aborts),
        "seeded": _seeded(aborts),
        "shifted": _shifted(aborts),
    }
    OUTPUT.write_text(json.dumps(output, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(output["restarted"], indent=1)[:3000])  # noqa: T201


if __name__ == "__main__":
    main()
