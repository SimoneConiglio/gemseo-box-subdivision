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
"""Screen variants of the method in twenty variables, on a relaxed protocol.

The protocol is lighter than that of :mod:`benchmarks.run_dimensions_scaled`, to
compare many variants: the five starting points of
:data:`benchmarks.data_profiles.SEEDS` instead of twenty, and $250$ equivalent
evaluations per variable, i.e. $5000$, instead of $500$. The variants are those
of :data:`GROUPS`, the baselines included, each run in a process of its own as
in :mod:`benchmarks.run_dimensions`; the runs of a method are kept in
``benchmarks/shards/screen-20-{method}.jsonl``.

```shell
# Run the methods of a group, or some methods:
OMP_NUM_THREADS=1 python -m benchmarks.run_screening run --group 1
OMP_NUM_THREADS=1 python -m benchmarks.run_screening run swept triangular_10
# Summarize the runs made so far:
python -m benchmarks.run_screening summary
```
"""

from __future__ import annotations

import argparse
import json
import logging
import warnings
from pathlib import Path

from benchmarks import data_profiles
from benchmarks import run_dimensions
from benchmarks import statistics
from benchmarks.baselines import Result

DIMENSION = 20
"""The number of design variables."""

PER_VARIABLE = 250
"""The budget per design variable."""

RUN_TIMEOUT = 2400.0
"""The wall time after which a run is stopped and counted as a failure."""

REFERENCE = "swept"
"""The method the others are compared with."""

GROUPS = {
    1: ("swept", "probes_10", "triangular_6", "triangular_10", "triangular_10_span_8"),
    2: ("headroom_1", "headroom_0.1", "triangular_10_headroom_1"),
    3: ("euclidean_nearest", "triangular_10_euclidean_nearest"),
    4: ("euclidean_diameter", "triangular_10_euclidean_diameter"),
    5: ("density_10", "density_10_triangular_10"),
    6: ("cmaes", "ipop_cmaes", "multistart", "mlsl", "tunneling", "direct"),
    7: ("density_10_euclidean_fixed_2", "density_10_euclidean_fixed_4"),
    8: ("density_10_euclidean_diameter_nodes",),
    9: ("triple_level", "triple_level_euclidean"),
    10: ("density_10_triple_level", "density_10_triple_level_euclidean"),
    11: (
        "triple_level_cap",
        "triple_level_euclidean_cap",
        "density_10_triple_level_euclidean_cap",
    ),
}
"""The methods, in groups of similar cost, one group per machine."""

SHARDS = Path(__file__).parent / "shards"
"""The directory of the runs."""


def _cache(method: str) -> Path:
    """Return the file of the runs of a method."""
    return SHARDS / f"screen-{DIMENSION}-{method}.jsonl"


def _setup(methods: tuple[str, ...]) -> None:
    """Set the protocol on :mod:`benchmarks.run_dimensions`."""
    logging.disable(logging.CRITICAL)
    warnings.simplefilter("ignore")
    run_dimensions.METHODS = methods
    run_dimensions.SEEDS = data_profiles.SEEDS
    statistics.SEEDS = data_profiles.SEEDS
    run_dimensions.BUDGET = PER_VARIABLE * DIMENSION
    run_dimensions.RUN_TIMEOUT = RUN_TIMEOUT


def run(methods: tuple[str, ...]) -> None:
    """Make the missing runs of some methods.

    Args:
        methods: The methods.
    """
    SHARDS.mkdir(exist_ok=True)
    for method in methods:
        _setup((method,))
        run_dimensions.ABORTS = SHARDS / f"screen-{DIMENSION}-{method}-aborts.json"
        run_dimensions.SCIP_RUNS = SHARDS / f"screen-{DIMENSION}-{method}-scip.jsonl"
        results = run_dimensions._collect(DIMENSION, _cache(method))  # noqa: SLF001
        print(f"{method}: {len(results)} runs", flush=True)  # noqa: T201


def _stops(method: str, runs: list[dict]) -> dict[str, str]:
    """Return the stopping criterion of each run of a method.

    Args:
        method: The method.
        runs: The runs of every method.

    Returns:
        The criterion by ``problem/seed``, recorded with the run or by
        :mod:`benchmarks.screen_stops`, ``"budget"`` for a run that spent its
        budget, else ``"not recorded"``.
    """
    path = SHARDS / f"screen-{DIMENSION}-{method}-stops.json"
    recorded = json.loads(path.read_text()) if path.exists() else {}
    stops = {}
    for run in runs:
        if run["method"] != method:
            continue
        key = f"{run['problem']}/{run['seed']}"
        stop = run.get("stop") or recorded.get(key)
        if not stop:
            stop = "budget" if run["cost_adjoint"] >= run["budget"] else "not recorded"
        stops[key] = stop
    return stops


def summary(reference: str = REFERENCE, compared: tuple[str, ...] = ()) -> None:
    """Print the area and the successes of every method run so far.

    Args:
        reference: The method the others are compared with.
        compared: The methods compared with it; if empty, every other one.
    """
    methods = tuple(
        method
        for group in GROUPS.values()
        for method in group
        if _cache(method).exists()
    )
    _setup(methods)
    runs = [
        json.loads(line)
        for method in methods
        for line in _cache(method).read_text().splitlines()
    ]
    targets = data_profiles.compute_targets([Result(**run) for run in runs])
    table = run_dimensions._table(runs, targets, DIMENSION)  # noqa: SLF001
    complete = tuple(
        method
        for method in methods
        if all(
            (method, problem, seed) in table
            for problem in data_profiles.PROBLEM_NAMES
            for seed in data_profiles.SEEDS
        )
    )
    output = {"summary": run_dimensions._summary(table, complete)}  # noqa: SLF001
    run_dimensions._print(output, DIMENSION)  # noqa: SLF001
    output["stops"] = {method: _stops(method, runs) for method in complete}
    if reference in complete:
        others = tuple(
            m for m in (compared or complete) if m != reference and m in complete
        )
        areas = statistics.compare_areas(
            table, reference, others, data_profiles.PROBLEM_NAMES
        )
        output["areas"] = areas
        for entry in areas:
            low, high = entry["ci95"]
            print(  # noqa: T201
                f"{reference} minus {entry['baseline']:>34}: "
                f"{entry['difference']:+.3f} [{low:+.3f}, {high:+.3f}]"
            )
    name = "" if reference == REFERENCE else f"-against-{reference}"
    (SHARDS / f"screen-{DIMENSION}{name}.json").write_text(
        json.dumps(output, indent=1) + "\n", encoding="utf-8"
    )


def main() -> None:
    """Run some methods or summarize the runs."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)
    runner = commands.add_parser("run")
    runner.add_argument("methods", nargs="*")
    runner.add_argument("--group", type=int, choices=GROUPS)
    summarizer = commands.add_parser("summary")
    summarizer.add_argument("--reference", default=REFERENCE)
    summarizer.add_argument("compared", nargs="*")
    arguments = parser.parse_args()
    if arguments.command == "summary":
        summary(arguments.reference, tuple(arguments.compared))
        return

    methods = tuple(arguments.methods)
    if arguments.group is not None:
        methods += GROUPS[arguments.group]
    run(methods)


if __name__ == "__main__":
    main()
