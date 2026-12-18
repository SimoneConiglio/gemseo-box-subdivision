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
"""Gather the two configurations and the baselines in 2 to 100 variables.

Every run has $500$ equivalent evaluations per variable and the twenty starting
points of :mod:`benchmarks.run_statistics`. The configuration for low dimensions
is the one compared with the baselines in two and five variables, i.e. the swept
configuration with ten subdivisions per variable and the Hamming trust region;
the configuration for high dimensions has two subdivisions per variable and the
Euclidean trust region of the diameter (``high_dimensions`` in two and five
variables, ``euclidean_diameter`` in ten and twenty, ``euclidean_diameter_nodes``,
with HiGHS limited to 1000 nodes, in one hundred). The areas are those of each
study, against the targets of each dimension: in two and five variables the
published targets, in ten and twenty those of
:mod:`benchmarks.run_dimensions_scaled`, in one hundred those of
:mod:`benchmarks.run_dimension_100`. They rank the methods within a dimension.

```shell
python -m benchmarks.configurations_by_dimension
```
"""

from __future__ import annotations

import json
from pathlib import Path
from statistics import mean

from benchmarks import data_profiles
from benchmarks.problems import PROBLEMS
from benchmarks.run_statistics import CACHE
from benchmarks.run_statistics import COMPARED
from benchmarks.run_statistics import FAILURES
from benchmarks.run_statistics import SEEDS
from benchmarks.statistics import run_area

BASELINES = (
    "multistart",
    "cmaes",
    "ipop_cmaes",
    "direct",
    "direct_global",
    "mlsl",
    "tunneling",
)
"""The baselines run in every dimension."""

HIGH = {
    10: "euclidean_diameter",
    20: "euclidean_diameter",
    100: "euclidean_diameter_nodes",
}
"""The name of the configuration for high dimensions in each study."""

LOW = {10: "density_10", 20: "density_10"}
"""The name of the configuration for low dimensions in the scaled studies."""

OUTPUT = data_profiles.OUTPUT.with_name("configurations_by_dimension.json")
"""The file of the summary."""

SHARDS = Path(__file__).parent / "shards"


def _small(dimension: int) -> dict[str, dict]:
    """Return the area and the successes in two or five variables."""
    targets = json.loads(data_profiles.OUTPUT.read_text())["dimensions"][
        str(dimension)
    ]["targets"]
    table = {}
    for line in (CACHE / f"{dimension}.jsonl").read_text().splitlines():
        run = json.loads(line)
        if run["seed"] not in SEEDS:
            continue
        optimum = PROBLEMS[run["problem"]].optimum(dimension)
        budget = data_profiles.budget_of(run["method"], dimension)
        table[run["method"], run["problem"], run["seed"]] = (
            run_area(
                data_profiles.expand_history(run["history"]),
                targets[run["problem"]],
                budget,
            ),
            run["best"] - optimum <= data_profiles.TOLERANCE * max(1.0, abs(optimum)),
        )
    names = {"low": COMPARED[dimension], "high": "high_dimensions"}
    names.update({name: name for name in BASELINES})
    problems = data_profiles.PROBLEM_NAMES
    return {
        key: {
            "area": mean(table[name, p, s][0] for p in problems for s in SEEDS),
            "reached": sum(table[name, p, s][1] for p in problems for s in SEEDS),
        }
        for key, name in names.items()
    }


def _scaled(summary: dict, dimension: int) -> dict[str, dict]:
    """Return the area and the successes from a summary of a scaled study."""
    names = {"high": HIGH[dimension], **{name: name for name in BASELINES}}
    if dimension in LOW:
        names["low"] = LOW[dimension]
    return {
        key: {
            "area": summary[name]["area"],
            "reached": sum(
                summary[name][p]["reached"] for p in data_profiles.PROBLEM_NAMES
            ),
        }
        for key, name in names.items()
    }


def main() -> None:
    """Write the area and the successes of each method in each dimension.

    The configuration for high dimensions is first run in two and five variables
    from the starting points it has not been run from.
    """
    for dimension in data_profiles.DIMENSIONS:
        data_profiles.collect(
            dimension,
            ("high_dimensions",),
            seeds=SEEDS,
            cache=CACHE / f"{dimension}.jsonl",
            failures=FAILURES / f"{dimension}.json",
        )
    scaled = json.loads(
        data_profiles.OUTPUT.with_name("dimensions_scaled.json").read_text()
    )
    output = {str(n): _small(n) for n in data_profiles.DIMENSIONS}
    for n in (10, 20):
        output[str(n)] = _scaled(scaled[str(n)]["summary"], n)
    hundred = json.loads((SHARDS / "scaled-100.json").read_text())["summary"]
    output["100"] = _scaled(hundred, 100)
    OUTPUT.write_text(json.dumps(output, indent=1) + "\n", encoding="utf-8")
    for n, entry in output.items():
        print(n, {k: (round(v["area"], 2), v["reached"]) for k, v in entry.items()})  # noqa: T201


if __name__ == "__main__":
    main()
