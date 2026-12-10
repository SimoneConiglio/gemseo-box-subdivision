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
r"""Run the studies of the second round of review.

- ``seeded``: the configuration compared with the baselines, its initial boxes
  drawn with the seed of the starting point instead of the default seed of
  GEMSEO, so that the twenty runs no longer share all but one initial box. It is
  compared with the configuration and with the baselines of
  :mod:`benchmarks.run_statistics`, from the same twenty starting points.
- The Rastrigin function multiplied by $10^{-3}$ and by $10^3$, solved by the
  configuration, whose convexity is swept relative to the spread of the
  objective, and by the calibrated margin $\\delta = 100$, expressed in the units
  of the unscaled function. A run reaches the optimum when its distance is below
  the tolerance of the benchmark multiplied by the factor, i.e. the same
  relative accuracy as on the unscaled function.

The runs are kept in ``benchmarks/.statistics/round2-{n}.jsonl``, the summaries
in ``docs/_static/round2.json``.

```shell
OMP_NUM_THREADS=1 python -m benchmarks.run_round2
```
"""

from __future__ import annotations

import json
import logging
import warnings
from statistics import median

from benchmarks import data_profiles
from benchmarks.problems import PROBLEMS
from benchmarks.problems import RASTRIGIN_SCALES
from benchmarks.run_review import _table
from benchmarks.run_statistics import CACHE
from benchmarks.run_statistics import COMPARED
from benchmarks.run_statistics import SEEDS
from benchmarks.statistics import compare
from benchmarks.statistics import compare_areas

CALIBRATED = {2: "margin_100", 5: "density_10_margin_100"}
"""The calibrated margin at the density of the configuration, by dimension."""

SCALED = tuple(f"rastrigin_{label}" for label in RASTRIGIN_SCALES)
"""The scaled Rastrigin functions."""

STATISTICS = data_profiles.OUTPUT.with_name("statistics.json")
"""The per-run results of the comparison with the baselines."""

OUTPUT = data_profiles.OUTPUT.with_name("round2.json")
"""The file of the summaries."""


def _summary(table: dict, methods: tuple[str, ...], problems: tuple[str, ...]) -> dict:
    """Return the successes, median distances and costs of some methods.

    Args:
        table: The outcome of each run, by method, problem and seed.
        methods: The methods.
        problems: The problems.

    Returns:
        The summary, by method and problem.
    """
    return {
        name: {
            problem: {
                "reached": sum(table[name, problem, s]["reached"] for s in SEEDS),
                "median_gap": median(table[name, problem, s]["gap"] for s in SEEDS),
                "median_cost": median(table[name, problem, s]["cost"] for s in SEEDS),
            }
            for problem in problems
        }
        for name in methods
    }


def _seeded(dimension: int, published: dict, statistics: dict) -> dict:
    """Compare the seeded configuration with the configuration and the baselines.

    Args:
        dimension: The number of design variables.
        published: The published data profiles, with their targets.
        statistics: The per-run results of the comparison with the baselines.

    Returns:
        The summary, the tests and the areas.
    """
    problems = data_profiles.PROBLEM_NAMES
    targets = published["dimensions"][str(dimension)]["targets"]
    cache = CACHE / f"round2-{dimension}.jsonl"
    data_profiles.collect(dimension, ("seeded",), problems, SEEDS, cache=cache)
    runs = [json.loads(line) for line in cache.read_text().splitlines()]
    table = _table(
        [r for r in runs if r["method"] == "seeded" and r["problem"] in problems],
        targets,
        dimension,
    )
    entry = statistics["dimensions"][str(dimension)]
    method = COMPARED[dimension]
    baselines = tuple(sorted({test["baseline"] for test in entry["tests"]}))
    for run in entry["runs"]:
        if run["method"] in {method, *baselines}:
            table[run["method"], run["problem"], run["seed"]] = run
    return {
        "summary": _summary(table, ("seeded", method), problems),
        "tests_configuration": compare(table, "seeded", (method,), problems),
        "areas_configuration": compare_areas(table, "seeded", (method,), problems),
        "tests": compare(table, "seeded", baselines, problems),
        "areas": compare_areas(table, "seeded", baselines, problems),
    }


def _scaled(dimension: int) -> dict:
    """Solve the scaled Rastrigin functions with the swept and calibrated margins.

    Args:
        dimension: The number of design variables.

    Returns:
        The successes, median distances relative to the factor, and costs.
    """
    methods = (COMPARED[dimension], CALIBRATED[dimension])
    cache = CACHE / f"round2-{dimension}.jsonl"
    data_profiles.collect(dimension, methods, SCALED, SEEDS, cache=cache)
    runs = [json.loads(line) for line in cache.read_text().splitlines()]
    summary = {}
    for name in methods:
        summary[name] = {}
        for problem, scale in zip(SCALED, RASTRIGIN_SCALES.values(), strict=True):
            mine = [r for r in runs if r["method"] == name and r["problem"] == problem]
            gaps = [
                (r["best"] - PROBLEMS[problem].optimum(dimension)) / scale for r in mine
            ]
            summary[name][problem] = {
                "runs": len(mine),
                "reached": sum(g <= data_profiles.TOLERANCE for g in gaps),
                "median_gap": median(gaps),
                "median_cost": median(r["cost_adjoint"] for r in mine),
            }
    return summary


def main() -> None:
    """Run the studies and write their summaries."""
    logging.disable(logging.CRITICAL)
    warnings.simplefilter("ignore")
    published = json.loads(data_profiles.OUTPUT.read_text(encoding="utf-8"))
    statistics = json.loads(STATISTICS.read_text(encoding="utf-8"))
    output = {}
    for dimension in data_profiles.DIMENSIONS:
        output[str(dimension)] = {
            "seeded": _seeded(dimension, published, statistics),
            "scaled": _scaled(dimension),
        }
        print(json.dumps(output[str(dimension)]["scaled"], indent=1), flush=True)  # noqa: T201
        print(  # noqa: T201
            json.dumps(output[str(dimension)]["seeded"]["summary"], indent=1),
            flush=True,
        )
    OUTPUT.write_text(json.dumps(output, indent=1) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
