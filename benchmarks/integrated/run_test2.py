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
"""Run ``PROTOCOL2.md``: ``run_test2.py <file> <method:mode>...``.

The mode is that of SLSQP: ``raw``, or ``always`` with the objective scaled by its first
gradient. The runs in the file are not repeated, so that a stopped test resumes.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from benchmarks.integrated import unseen

LIMIT = 1500
"""The seconds of a run, tried twice."""


def one(method: str, mode: str, name: str, n: int, seed: int) -> None:
    """Run a method and print its history."""
    from benchmarks.integrated import scaled_slsqp  # noqa: PLC0415
    from benchmarks.integrated.run_test import run_one  # noqa: PLC0415

    if mode != "raw":
        scaled_slsqp.install(mode)
    unseen.register()
    run_one(method, name, n, seed)


def main(out: Path, variants: list[str]) -> None:
    """Run what is missing from the file."""
    rows = [json.loads(line) for line in out.open()] if out.exists() else []
    done = {(r["v"], r["p"], r["n"], r["s"]) for r in rows}
    todo = [(v, *r) for r in unseen.RUNS for v in variants if (v, *r) not in done]

    def launch(task: tuple) -> None:
        variant, name, n, seed = task
        command = [sys.executable, "-W", "ignore", __file__, "one"]
        command += [*variant.split(":"), name, str(n), str(seed)]
        for _ in range(2):
            try:
                result = subprocess.run(  # noqa: S603
                    command, capture_output=True, text=True, timeout=LIMIT, check=False
                )
            except subprocess.TimeoutExpired:
                print("TIMEOUT", task, flush=True)
                continue
            lines = [x[2:] for x in result.stdout.splitlines() if x.startswith("R ")]
            if not lines:
                print("FAILED", task, result.stderr[-500:], flush=True)
                return
            row = json.loads(lines[0]) | {"v": variant}
            break
        else:
            row = {"v": variant, "p": name, "n": n, "s": seed, "best": None}
            row |= {"h": [], "t": LIMIT, "used": 0}
        with out.open("a") as file:
            file.write(json.dumps(row) + "\n")

    with ThreadPoolExecutor(int(os.environ.get("J", "4"))) as pool:
        list(pool.map(launch, todo))
    print("DONE", len(todo))


if __name__ == "__main__":
    if sys.argv[1] == "one":
        one(*sys.argv[2:5], int(sys.argv[5]), int(sys.argv[6]))
    else:
        main(Path(sys.argv[1]), sys.argv[2:])
