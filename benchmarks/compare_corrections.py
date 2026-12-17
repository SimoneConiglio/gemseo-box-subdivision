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
"""Compare the two corrections of the cuts of the adaptive repair.

The swept configuration is run with the cuts missing a design by the margin
corrected by equalities on a selection of the designs (``selection``) and by
the least multiple of their design (``hamming``), the trust region shrinking
after three, six or ten stalled iterations and the master stopping after ten,
twenty or thirty, on the four first problems
in two dimensions and on the ten problems in five and ten dimensions, from the
twenty starting points, with the budgets of :mod:`benchmarks.run_round4`. The
runs are kept in ``benchmarks/shards/problems``, the summaries in
``docs/_static/corrections.json``.

```shell
OMP_NUM_THREADS=1 BENCHMARK_COMPACT_HISTORY=1 python -m benchmarks.compare_corrections
```
"""

from __future__ import annotations

import json
import sys
from concurrent.futures import ThreadPoolExecutor
from statistics import median

from benchmarks import data_profiles
from benchmarks import run_problems
from benchmarks.run_round4 import PROBLEMS
from benchmarks.run_statistics import SEEDS
from benchmarks.statistics import compare
from benchmarks.statistics import compare_areas

DIMENSIONS = (2, 5, 10)
"""The numbers of design variables."""

METHODS = (
    "selection_3_10",
    "hamming_3_10",
    "selection_6_20",
    "selection_10_30",
    "hamming_6_20",
    "hamming_10_30",
)
"""The corrections and stalls compared, the reference first.

The stalls are the iterations without improvement after which the trust region
of the master shrinks and the master stops, three and ten by default.
"""

OUTPUT = data_profiles.OUTPUT.with_name("corrections.json")
"""The file of the summaries."""


def _times(results, problems: tuple[str, ...]) -> dict:  # noqa: ANN001
    """Return the median wall-clock time of each method on each problem."""
    times = {}
    for result in results:
        times.setdefault((result.method, result.problem), []).append(result.time_s)
    return {
        method: {
            problem: median(times[method, problem])
            for problem in problems
            if (method, problem) in times
        }
        for method in METHODS
    }


def _dimension(dimension: int, aborts: list[list]) -> dict:
    """Return the comparison in one dimension."""
    problems = PROBLEMS[dimension]
    results = run_problems._runs(dimension, METHODS, problems)
    table, targets = run_problems._table(results, aborts, dimension)
    return {
        "targets": targets,
        "summary": run_problems._summary(table, METHODS, problems),
        "time_s": _times(results, problems),
        "tests": compare(table, METHODS[0], METHODS[1:], problems),
        "areas": compare_areas(table, METHODS[0], METHODS[1:], problems),
        "areas_hamming": compare_areas(
            table, METHODS[1], tuple(m for m in METHODS[2:] if "hamming" in m), problems
        ),
    }


def main(dimensions: tuple[int, ...] = DIMENSIONS) -> None:
    """Make the runs and write their summaries.

    Args:
        dimensions: The dimensions whose runs are made; the summaries are
            written once the runs of every dimension are there.
    """
    run_problems.SHARDS.mkdir(parents=True, exist_ok=True)
    tasks = [
        (dimension, method, problem)
        for dimension in dimensions
        for method in METHODS
        for problem in PROBLEMS[dimension]
    ]
    with ThreadPoolExecutor(4) as executor:
        aborts = [
            a for group in executor.map(run_problems._group, tasks) for a in group
        ]
    if set(dimensions) != set(DIMENSIONS):
        return

    output = {
        "seeds": list(SEEDS),
        "aborts": aborts,
        "dimensions": {str(d): _dimension(d, aborts) for d in DIMENSIONS},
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
    main(tuple(int(d) for d in sys.argv[1:]) or DIMENSIONS)
