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
"""Run each method once in 100 variables, to see what it costs.

One run per method and problem, from the first starting point, with $500$
equivalent evaluations per variable, i.e. $50000$. The method is run with ten
subdivisions per variable and the Hamming trust region (``density_10``), i.e.
$1000$ binary variables. Each run is made in a process of its own, stopped at
:data:`RUN_TIMEOUT`, and logs its progress, the wall time, the evaluations and
the best value, every :data:`EVERY` evaluations of the objective, so that a run
stopped before its end still says how fast it went. The runs are kept in
``benchmarks/shards/challenge-100.jsonl``, the progress in
``benchmarks/shards/challenge-100/{method}-{problem}.log``.

```shell
OMP_NUM_THREADS=1 python -m benchmarks.run_challenge density_10 rastrigin
OMP_NUM_THREADS=1 python -m benchmarks.run_challenge --all
```
"""

from __future__ import annotations

import argparse
import json
import logging
import os
import signal
import subprocess
import sys
import time
import warnings
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict
from pathlib import Path

DIMENSION = 100
"""The number of design variables."""

BUDGET = 500 * DIMENSION
"""The budget in equivalent evaluations."""

SEED = 11
"""The seed of the starting point."""

METHODS = (
    "density_10",
    "cmaes",
    "ipop_cmaes",
    "multistart",
    "mlsl",
    "tunneling",
    "direct",
)
"""The methods."""

PROBLEMS = ("rastrigin", "ackley", "styblinski_tang", "griewank")
"""The problems."""

RUN_TIMEOUT = 4 * 3600.0
"""The wall time after which a run is stopped, in seconds."""

EVERY = 200
"""The evaluations of the objective between two lines of progress."""

SHARDS = Path(__file__).parent / "shards"
OUTPUT = SHARDS / f"challenge-{DIMENSION}.jsonl"
PROGRESS = SHARDS / f"challenge-{DIMENSION}"


def run_one(method: str, problem: str) -> None:
    """Make one run in this process, logging its progress.

    Args:
        method: The method.
        problem: The problem.
    """
    logging.disable(logging.CRITICAL)
    warnings.simplefilter("ignore")
    from benchmarks import data_profiles  # noqa: PLC0415
    from benchmarks.problems import Counter  # noqa: PLC0415

    PROGRESS.mkdir(parents=True, exist_ok=True)
    log = (PROGRESS / f"{method}-{problem}.log").open("w", encoding="utf-8")
    start = time.time()
    objective = Counter.objective

    def logged(self, x):  # noqa: ANN001, ANN202
        value = objective(self, x)
        if self.n_objective % EVERY == 0:
            log.write(
                f"{time.time() - start:.0f} s, {self.n_objective} evaluations, "
                f"{self.n_gradient} gradients, best {self.best:.6g}\n"
            )
            log.flush()
        return value

    Counter.objective = logged
    result = data_profiles._run((method, problem, DIMENSION, SEED), BUDGET)  # noqa: SLF001
    wall = time.time() - start
    log.write(f"done in {wall:.0f} s, best {result.best:.6g}\n")
    log.close()
    record = {**asdict(result), "wall": wall}
    record.pop("history", None)
    with OUTPUT.open("a", encoding="utf-8") as file:
        file.write(json.dumps(record) + "\n")


def _spawn(task: tuple[str, str]) -> str:
    """Make one run in a process group of its own, stopped at the time cap."""
    method, problem = task
    process = subprocess.Popen(  # noqa: S603
        [sys.executable, "-m", "benchmarks.run_challenge", method, problem],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        start_new_session=True,
    )
    try:
        code = process.wait(timeout=RUN_TIMEOUT)
    except subprocess.TimeoutExpired:
        os.killpg(process.pid, signal.SIGKILL)
        process.wait()
        return f"{method} {problem}: stopped at {RUN_TIMEOUT:.0f} s"

    return f"{method} {problem}: exit {code}"


def main() -> None:
    """Make one run, or every run four at a time."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("method", nargs="?")
    parser.add_argument("problem", nargs="?")
    parser.add_argument("--all", action="store_true")
    parser.add_argument("--methods", nargs="+", default=METHODS)
    arguments = parser.parse_args()
    if not arguments.all:
        run_one(arguments.method, arguments.problem)
        return

    SHARDS.mkdir(exist_ok=True)
    done = (
        {(r["method"], r["problem"]) for r in map(json.loads, OUTPUT.open())}
        if OUTPUT.exists()
        else set()
    )
    tasks = [
        (method, problem)
        for method in arguments.methods
        for problem in PROBLEMS
        if (method, problem) not in done
    ]
    with ThreadPoolExecutor(4) as executor:
        for line in executor.map(_spawn, tasks):
            print(line, flush=True)  # noqa: T201


if __name__ == "__main__":
    main()
