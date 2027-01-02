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
"""Ablate the master problem at ten intervals per variable in every dimension.

The ablations of :mod:`benchmarks.run_round4` use the configuration with two
intervals per variable in ten and twenty dimensions, so that the effect of the
number of boxes is not separated from that of the dimension. The same three
ablations are run here with ten intervals per variable in ten and twenty
dimensions, on the four first problems, with the twenty starting points and the
budget of the other runs, and compared with the configuration with ten
intervals per variable (``density_10``) of :mod:`benchmarks.run_round4`.

The areas are computed with the targets of :mod:`benchmarks.run_round4`, so
that they are comparable with those of its ablations. The runs are kept in
``benchmarks/shards/problems``, the summaries in
``docs/_static/ablations_density_10.json``.

```shell
OMP_NUM_THREADS=1 BENCHMARK_COMPACT_HISTORY=1 \
    python -m benchmarks.run_ablations_density_10
```
"""

from __future__ import annotations

import json
from concurrent.futures import ThreadPoolExecutor

from benchmarks import data_profiles
from benchmarks import run_problems
from benchmarks.run_round4 import ABLATIONS
from benchmarks.run_round4 import METHODS
from benchmarks.run_round4 import ORIGINAL
from benchmarks.run_statistics import SEEDS
from benchmarks.statistics import compare
from benchmarks.statistics import compare_areas

DIMENSIONS = (10, 20)
"""The numbers of design variables."""

REFERENCE = "density_10"
"""The configuration with ten intervals per variable."""

DENSE_ABLATIONS = tuple(f"density_10_{name}" for name in ABLATIONS)
"""The ablations with ten intervals per variable."""

OUTPUT = data_profiles.OUTPUT.with_name("ablations_density_10.json")
"""The file of the summaries."""


def _dimension(dimension: int, aborts: list[list]) -> dict:
    """Return the comparisons in one dimension."""
    original = run_problems._runs(
        dimension, (*METHODS[dimension], *ABLATIONS), ORIGINAL
    )
    targets = data_profiles.compute_targets(original)
    compute_targets = data_profiles.compute_targets
    data_profiles.compute_targets = lambda results: targets
    try:
        table, _ = run_problems._table(
            run_problems._runs(dimension, (REFERENCE, *DENSE_ABLATIONS), ORIGINAL),
            aborts,
            dimension,
        )
    finally:
        data_profiles.compute_targets = compute_targets
    methods = (REFERENCE, *DENSE_ABLATIONS)
    return {
        "targets": targets,
        "summary": run_problems._summary(table, methods, ORIGINAL),
        "tests": compare(table, REFERENCE, DENSE_ABLATIONS, ORIGINAL),
        "areas": compare_areas(table, REFERENCE, DENSE_ABLATIONS, ORIGINAL),
    }


def main() -> None:
    """Make the runs and write their summaries."""
    run_problems.SHARDS.mkdir(parents=True, exist_ok=True)
    tasks = [
        (dimension, method, problem)
        for dimension in DIMENSIONS
        for method in DENSE_ABLATIONS
        for problem in ORIGINAL
    ]
    with ThreadPoolExecutor(4) as executor:
        aborts = [
            a for group in executor.map(run_problems._group, tasks) for a in group
        ]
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
    main()
