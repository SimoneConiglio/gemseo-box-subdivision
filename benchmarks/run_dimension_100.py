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
"""Run the method and the baselines in 100 variables, 500 per variable.

The protocol of :mod:`benchmarks.run_dimensions_scaled` in 100 variables: the
four problems, the twenty starting points of :mod:`benchmarks.run_statistics`
and $500$ equivalent evaluations per variable, i.e. $50000$. The method is run
with two subdivisions per variable, the Euclidean trust region of the diameter
and HiGHS limited to $1000$ nodes per solve of the master
(``euclidean_diameter_nodes``), $200$ binary variables, the reference of the
tests. Each run is made in a process of its own, stopped at
:data:`RUN_TIMEOUT` and at :data:`RUN_MEMORY`, and counted as a failure if it
is; the histories are kept as their changes. The runs of a method are kept in
``benchmarks/shards/scaled-100-{method}.jsonl``, the summary in
``benchmarks/shards/scaled-100.json``.

```shell
# Run the methods of a group, or some methods:
OMP_NUM_THREADS=1 python -m benchmarks.run_dimension_100 run --group 1
# Summarize the runs made so far:
python -m benchmarks.run_dimension_100 summary
```
"""

from __future__ import annotations

import argparse
import json
import logging
import os
import warnings
from pathlib import Path

from benchmarks import data_profiles
from benchmarks import run_dimensions
from benchmarks import statistics
from benchmarks.baselines import Result
from benchmarks.run_statistics import SEEDS

DIMENSION = 100
"""The number of design variables."""

PER_VARIABLE = 500
"""The budget per design variable."""

REFERENCE = "euclidean_diameter_nodes"
"""The method the others are compared with."""

GROUPS = {
    1: ((REFERENCE,), ("rastrigin", "ackley")),
    2: ((REFERENCE,), ("styblinski_tang", "griewank")),
    3: (("tunneling",), data_profiles.PROBLEM_NAMES),
    4: (
        ("cmaes", "ipop_cmaes", "multistart", "mlsl", "direct", "direct_global"),
        data_profiles.PROBLEM_NAMES,
    ),
    # The configuration of the rest of the study, ten subdivisions per variable,
    # i.e. 1000 binary variables, and the Hamming trust region, with the master
    # solved as the reference is, by HiGHS limited to 1000 nodes.
    5: (("density_10_nodes",), ("rastrigin",)),
    6: (("density_10_nodes",), ("ackley",)),
    7: (("density_10_nodes",), ("styblinski_tang",)),
    8: (("density_10_nodes",), ("griewank",)),
}
"""The methods and problems of each group, of similar cost, one per machine."""

RUN_TIMEOUT = 2 * 3600.0
"""The wall time after which a run is stopped and counted as a failure."""

RUN_MEMORY = 6 * 2**30
"""The address space a run may take, beyond which it fails."""

RETRY_TIMEOUT = 4 * RUN_TIMEOUT
"""The wall time of a run made again after aborting."""

RETRY_MEMORY = 12 * 2**30
"""The address space of a run made again after aborting."""

SHARDS = Path(__file__).parent / "shards"
"""The directory of the runs."""

OUTPUT = SHARDS / f"scaled-{DIMENSION}.json"
"""The file of the summary."""


def _cache(method: str, problems: tuple[str, ...]) -> Path:
    """Return the file of the runs of a method on some problems."""
    if tuple(problems) == data_profiles.PROBLEM_NAMES:
        return SHARDS / f"scaled-{DIMENSION}-{method}.jsonl"
    return SHARDS / f"scaled-{DIMENSION}-{method}-{'-'.join(problems)}.jsonl"


def _setup(methods: tuple[str, ...]) -> None:
    """Set the protocol on :mod:`benchmarks.run_dimensions`."""
    logging.disable(logging.CRITICAL)
    warnings.simplefilter("ignore")
    run_dimensions.METHODS = methods
    run_dimensions.SEEDS = SEEDS
    statistics.SEEDS = SEEDS
    run_dimensions.BUDGET = PER_VARIABLE * DIMENSION
    run_dimensions.RUN_TIMEOUT = RUN_TIMEOUT
    run_dimensions.RUN_MEMORY = RUN_MEMORY


def run(group: int, retry: bool = False) -> None:
    """Make the missing runs of a group.

    Args:
        group: The group.
        retry: Whether to make again the aborted runs, with :data:`RETRY_TIMEOUT`
            and :data:`RETRY_MEMORY`.
    """
    # Read by the processes making the runs.
    os.environ["BENCHMARK_COMPACT_HISTORY"] = "1"
    SHARDS.mkdir(exist_ok=True)
    methods, problems = GROUPS[group]
    # The files are named before the problems of the group are set, so that the
    # groups sharing a method keep files of their own.
    caches = {method: _cache(method, problems) for method in methods}
    data_profiles.PROBLEM_NAMES = tuple(problems)
    for method in methods:
        _setup((method,))
        cache = caches[method]
        stem = cache.with_suffix("")
        run_dimensions.ABORTS = stem.with_name(f"{stem.name}-aborts.json")
        run_dimensions.SCIP_RUNS = stem.with_name(f"{stem.name}-scip.jsonl")
        if retry:
            results = run_dimensions.retry_aborts(
                DIMENSION, cache, RETRY_TIMEOUT, RETRY_MEMORY
            )
        else:
            results = run_dimensions._collect(DIMENSION, cache)  # noqa: SLF001
        print(f"{method}: {len(results)} runs", flush=True)  # noqa: T201


def summary() -> None:
    """Write the area, the successes and the tests of the runs made so far."""
    runs = [
        json.loads(line)
        for path in sorted(SHARDS.glob(f"scaled-{DIMENSION}-*.jsonl"))
        if not path.name.endswith("-scip.jsonl")
        for line in path.read_text().splitlines()
    ]
    methods = tuple(dict.fromkeys(run["method"] for run in runs))
    methods = (REFERENCE, *(m for m in methods if m != REFERENCE))
    _setup(methods)
    results = [
        Result(**{**r, "history": data_profiles.expand_history(r["history"])})
        for r in runs
    ]
    targets = data_profiles.compute_targets(results)
    table = run_dimensions._table(runs, targets, DIMENSION)  # noqa: SLF001
    # The runs stopped at the time or memory cap, or aborted, are failures.
    for path in SHARDS.glob(f"scaled-{DIMENSION}-*-aborts.json"):
        for _, method, problem, seed in json.loads(path.read_text()):
            table.setdefault(
                (method, problem, seed),
                {
                    "gap": float("inf"),
                    "cost": PER_VARIABLE * DIMENSION,
                    "reached": False,
                    "area": 0.0,
                    "history": [],
                },
            )
    problems = data_profiles.PROBLEM_NAMES
    complete = tuple(
        m for m in methods if all((m, p, s) in table for p in problems for s in SEEDS)
    )
    output = {"summary": run_dimensions._summary(table, complete)}  # noqa: SLF001
    run_dimensions._print(output, DIMENSION)  # noqa: SLF001
    if REFERENCE in complete:
        others = tuple(m for m in complete if m != REFERENCE)
        output["tests"] = statistics.compare(table, REFERENCE, others, problems)
        output["areas"] = statistics.compare_areas(table, REFERENCE, others, problems)
        for entry in output["areas"]:
            low, high = entry["ci95"]
            print(  # noqa: T201
                f"{REFERENCE} minus {entry['baseline']:>14}: "
                f"{entry['difference']:+.3f} [{low:+.3f}, {high:+.3f}]"
            )
    OUTPUT.write_text(json.dumps(output, indent=1) + "\n", encoding="utf-8")


def main() -> None:
    """Run a group or summarize the runs."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)
    runner = commands.add_parser("run")
    runner.add_argument("--group", type=int, choices=GROUPS, required=True)
    runner.add_argument("--retry", action="store_true")
    commands.add_parser("summary")
    arguments = parser.parse_args()
    if arguments.command == "summary":
        summary()
    else:
        run(arguments.group, arguments.retry)


if __name__ == "__main__":
    main()
