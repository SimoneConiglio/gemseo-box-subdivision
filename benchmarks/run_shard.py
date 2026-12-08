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
"""Run one shard of :mod:`benchmarks.run_dimensions_scaled`.

A shard is one method on some problems, from all or some of the twenty starting
points, so that the study can be split between machines. Each run is made in a
process of its own, four at a time, and a run aborted by CBC is made again with
SCIP, as in :mod:`benchmarks.run_dimensions`. The runs are kept in
``benchmarks/shards/{name}.jsonl``, the reruns with SCIP in
``{name}-scip.jsonl`` and the runs that also abort with SCIP in
``{name}-aborts.json``, where ``name`` is
``scaled-{dimension}-{method}-{problems}``; a shard run again only makes its
missing runs.

```shell
OMP_NUM_THREADS=1 python -m benchmarks.run_shard 20 density_10_probes_16 ackley
OMP_NUM_THREADS=1 python -m benchmarks.run_shard 20 density_10_probes_8 \
    styblinski_tang --seeds 808 1010
```
"""

from __future__ import annotations

import argparse
import logging
import warnings
from pathlib import Path

from benchmarks import data_profiles
from benchmarks import run_dimensions
from benchmarks.run_dimensions_scaled import PER_VARIABLE

SHARDS = Path(__file__).parent / "shards"
"""The directory of the shards."""


def main() -> None:
    """Run the missing runs of a shard."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("dimension", type=int)
    parser.add_argument("method")
    parser.add_argument("problems", nargs="+", choices=data_profiles.PROBLEM_NAMES)
    parser.add_argument("--seeds", nargs="+", type=int, default=None)
    arguments = parser.parse_args()
    logging.disable(logging.CRITICAL)
    warnings.simplefilter("ignore")
    SHARDS.mkdir(exist_ok=True)
    name = "-".join((
        f"scaled-{arguments.dimension}",
        arguments.method,
        *arguments.problems,
    ))
    run_dimensions.METHODS = (arguments.method,)
    run_dimensions.BUDGET = PER_VARIABLE * arguments.dimension
    run_dimensions.ABORTS = SHARDS / f"{name}-aborts.json"
    run_dimensions.SCIP_RUNS = SHARDS / f"{name}-scip.jsonl"
    data_profiles.PROBLEM_NAMES = tuple(arguments.problems)
    if arguments.seeds is not None:
        run_dimensions.SEEDS = tuple(arguments.seeds)
    results = run_dimensions._collect(  # noqa: SLF001
        arguments.dimension, SHARDS / f"{name}.jsonl"
    )
    print(f"{name}: {len(results)} runs", flush=True)  # noqa: T201


if __name__ == "__main__":
    main()
