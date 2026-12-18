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
"""Compare the methods on the ten problems with independent initial boxes.

The runs of the method draw the initial boxes of the master with the seed of
their starting point (:func:`.initial_design_seeded`), so that the twenty runs
of a method on a problem are independent. Every configuration of the method
compared in the paper is run again:

- the configurations with two and ten intervals per variable on the ten
  problems in five, ten and twenty dimensions, and the configuration in two
  dimensions on the four first problems, against the baselines;
- the three ablations of the master problem (``random_box``, ``zero_slopes`` and
  ``random_slopes``) on the four first problems in two to twenty dimensions;
- the configurations on the four first problems with shifted bounds in five
  dimensions.

The baselines, which do not depend on these boxes, are run on the problems they
had not been run on. The budget is $500n$ evaluations up to five variables and
$2500$ above, EGO being given $500$. The runs are kept in
``benchmarks/shards/problems``, the summaries in ``docs/_static/round4.json``.

```shell
OMP_NUM_THREADS=1 BENCHMARK_COMPACT_HISTORY=1 python -m benchmarks.run_round4
```
"""

from __future__ import annotations

import json
from concurrent.futures import ThreadPoolExecutor

from benchmarks import data_profiles
from benchmarks import run_problems
from benchmarks.run_problems import BASELINES
from benchmarks.run_problems import NEW_PROBLEMS
from benchmarks.run_problems import SEPARABLE
from benchmarks.run_round3 import SHIFTED
from benchmarks.run_statistics import SEEDS
from benchmarks.statistics import compare
from benchmarks.statistics import compare_areas

ORIGINAL = tuple(data_profiles.PROBLEM_NAMES)
"""The four problems of the other studies."""

ALL = (*ORIGINAL, *NEW_PROBLEMS)
"""The ten problems."""

DIMENSIONS = (2, 5, 10, 20)
"""The numbers of design variables."""

PROBLEMS = {2: ORIGINAL, 5: ALL, 10: ALL, 20: ALL}
"""The problems solved in each dimension."""

METHODS = {
    2: ("swept", *BASELINES, "egobox"),
    5: ("density_10", "swept", *BASELINES, "egobox"),
    10: ("swept", "density_10", *BASELINES),
    20: ("swept", "density_10", *BASELINES),
}
"""The methods compared, the reference first."""

ABLATIONS = ("random_box", "zero_slopes", "random_slopes")
"""The ablations of the master problem, run on the four first problems."""

SHIFTED_METHODS = ("density_10", "swept", *BASELINES)
"""The methods run on the shifted problems in five dimensions."""

BOX_METHODS = ("density_10", "swept", *ABLATIONS)
"""The methods whose initial boxes depend on the seed."""

OUTPUT = data_profiles.OUTPUT.with_name("round4.json")
"""The file of the summaries."""


def _tasks() -> list[tuple[int, str, str]]:
    """Return the groups of runs, the baselines and the low dimensions first."""
    tasks = [
        (dimension, method, problem)
        for dimension in DIMENSIONS
        for method in METHODS[dimension]
        if method not in BOX_METHODS
        for problem in PROBLEMS[dimension]
    ]
    tasks += [(5, method, problem) for method in BASELINES for problem in SHIFTED]
    for dimension in DIMENSIONS:
        tasks += [
            (dimension, method, problem)
            for method in METHODS[dimension]
            if method in BOX_METHODS
            for problem in PROBLEMS[dimension]
        ]
        tasks += [
            (dimension, method, problem) for method in ABLATIONS for problem in ORIGINAL
        ]
    tasks += [(5, method, problem) for method in BOX_METHODS[:2] for problem in SHIFTED]
    return list(dict.fromkeys(tasks))


def _classes(local: dict, problems: tuple[str, ...]) -> dict:
    """Return the classes of the problems that are not locally easy."""
    hard = tuple(p for p in problems if local[p] < run_problems.EASY_FRACTION * 20)
    return {
        "all": problems,
        "hard": hard,
        "separable": tuple(p for p in hard if p in SEPARABLE),
        "not_separable": tuple(p for p in hard if p not in SEPARABLE),
    }


def _dimension(dimension: int, aborts: list[list], local: dict) -> dict:
    """Return the comparisons in one dimension."""
    problems = PROBLEMS[dimension]
    methods = METHODS[dimension]
    reference, others = methods[0], methods[1:]
    table, targets = run_problems._table(
        run_problems._runs(dimension, (*methods, *ABLATIONS), problems),
        aborts,
        dimension,
    )
    classes = _classes(local, problems)
    ablation_reference = "density_10" if dimension == 5 else "swept"
    return {
        "targets": targets,
        "summary": run_problems._summary(table, (*methods, *ABLATIONS), problems),
        "tests": compare(table, reference, others, problems),
        "areas": {
            name: compare_areas(table, reference, others, members)
            for name, members in classes.items()
            if members
        },
        "classes": classes,
        "ablations": {
            "reference": ablation_reference,
            "tests": compare(table, ablation_reference, ABLATIONS, ORIGINAL),
            "areas": compare_areas(table, ablation_reference, ABLATIONS, ORIGINAL),
        },
    }


def _shifted(aborts: list[list]) -> dict:
    """Return the comparison on the shifted problems in five dimensions."""
    table, _ = run_problems._table(
        run_problems._runs(5, SHIFTED_METHODS, SHIFTED), aborts, 5
    )
    reference, others = SHIFTED_METHODS[0], SHIFTED_METHODS[1:]
    return {
        "summary": run_problems._summary(table, SHIFTED_METHODS, SHIFTED),
        "tests": compare(table, reference, others, SHIFTED),
        "areas": compare_areas(table, reference, others, SHIFTED),
    }


def main() -> None:
    """Make the runs and write their summaries."""
    run_problems.SHARDS.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(4) as executor:
        aborts = [
            a for group in executor.map(run_problems._group, _tasks()) for a in group
        ]
    local = run_problems._local(aborts)
    output = {
        "seeds": list(SEEDS),
        "aborts": aborts,
        "local": local,
        "dimensions": {
            str(d): _dimension(d, aborts, local[str(d)]) for d in DIMENSIONS
        },
        "shifted": _shifted(aborts),
    }
    OUTPUT.write_text(json.dumps(output, indent=1) + "\n", encoding="utf-8")
    for dimension in DIMENSIONS:
        summary = output["dimensions"][str(dimension)]["summary"]
        print(  # noqa: T201
            dimension,
            {m: {p: s[p]["reached"] for p in s} for m, s in summary.items()},
            flush=True,
        )


if __name__ == "__main__":
    main()
