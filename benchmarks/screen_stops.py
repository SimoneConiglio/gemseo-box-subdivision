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
"""Record the stopping criterion of the screened runs made before it was recorded.

A run that spent its budget stopped on it; the others are made again, each in a
process of its own under the time cap of the screening, with the criterion
recorded by :func:`benchmarks.baselines.stopping_criterion`. A rerun is kept only
if it reproduces the best value of the original run, which the seeded runs do.
The criteria are written to ``benchmarks/shards/screen-20-{method}-stops.json``.

```shell
OMP_NUM_THREADS=1 python -m benchmarks.screen_stops swept euclidean_diameter density_10
```
"""

from __future__ import annotations

import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from benchmarks import run_dimensions
from benchmarks import run_screening

SHARDS = Path(__file__).parent / "shards"
"""The directory of the runs."""


def _rerun(method: str, problem: str, seed: int) -> str:
    """Make a run again and return its stopping criterion.

    Args:
        method: The method.
        problem: The problem.
        seed: The seed.

    Returns:
        The criterion, ``"time cap"`` when the rerun was stopped at the cap, or
        ``"failed"`` when it failed.
    """
    output = SHARDS / f".rerun-{method}-{problem}-{seed}.json"
    code = (
        "import json, logging, warnings;"
        "from dataclasses import asdict;"
        "logging.disable(logging.CRITICAL); warnings.simplefilter('ignore');"
        "from benchmarks import data_profiles;"
        f"r = data_profiles._run(({method!r}, {problem!r}, "
        f"{run_screening.DIMENSION}, {seed}), "
        f"{run_screening.PER_VARIABLE * run_screening.DIMENSION});"
        f"open({str(output)!r}, 'w').write(json.dumps("
        "{'best': r.best, 'stop': r.stop}))"
    )
    returncode = run_dimensions._run_capped([sys.executable, "-c", code])  # noqa: SLF001
    if returncode is None:
        return "time cap"
    if returncode or not output.exists():
        return "failed"
    rerun = json.loads(output.read_text())
    output.unlink()
    return rerun["stop"], rerun["best"]


def main() -> None:
    """Record the criteria of the methods given on the command line."""
    run_dimensions.RUN_TIMEOUT = run_screening.RUN_TIMEOUT
    for method in sys.argv[1:]:
        runs = [
            json.loads(line)
            for line in (SHARDS / f"screen-{run_screening.DIMENSION}-{method}.jsonl")
            .read_text()
            .splitlines()
        ]
        pending = [r for r in runs if r["cost_adjoint"] < r["budget"]]
        with ThreadPoolExecutor(4) as executor:
            outcomes = list(
                executor.map(lambda r: _rerun(method, r["problem"], r["seed"]), pending)
            )
        stops = {f"{r['problem']}/{r['seed']}": "budget" for r in runs}
        for run, outcome in zip(pending, outcomes, strict=True):
            key = f"{run['problem']}/{run['seed']}"
            if isinstance(outcome, str):
                stops[key] = outcome
            elif abs(outcome[1] - run["best"]) > 1e-9 * max(1.0, abs(run["best"])):
                stops[key] = f"{outcome[0]} (rerun not reproduced)"
            else:
                stops[key] = outcome[0]
        path = SHARDS / f"screen-{run_screening.DIMENSION}-{method}-stops.json"
        path.write_text(json.dumps(stops, indent=1) + "\n")
        print(method, stops, flush=True)  # noqa: T201


if __name__ == "__main__":
    main()
