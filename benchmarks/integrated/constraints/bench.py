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
"""Run methods on problems and seeds, four at a time, in a file that can be resumed.

Usage: ``bench.py <file> <problems> <seeds> <method>...``, the problems being
separated by commas or ``all``, and the seeds given as ``<first>-<last>``.
"""

from __future__ import annotations

import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from benchmarks.integrated.constraints.problems import NAMES

TIMEOUT = 1500

if __name__ == "__main__":
    file, problems, seeds, *methods = sys.argv[1:]
    done = set()
    if Path(file).exists():
        lines = Path(file).read_text().splitlines()
        rows = [json.loads(line) for line in lines]
        done = {(r["method"], r["problem"], r["seed"]) for r in rows}
    first, last = map(int, seeds.split("-"))
    tasks = [
        (method, problem, seed)
        for seed in range(first, last + 1)
        for problem in (NAMES if problems == "all" else problems.split(","))
        for method in methods
        if (method, problem, seed) not in done
    ]

    def execute(task: tuple) -> None:
        """Run one method in its own process."""
        script = Path(__file__).with_name("methods.py")
        command = [sys.executable, str(script), file, *map(str, task)]
        try:
            result = subprocess.run(
                command, capture_output=True, text=True, timeout=TIMEOUT
            )
        except subprocess.TimeoutExpired:
            print("TIMEOUT", task, flush=True)
            return
        if result.returncode:
            print("FAILED", task, result.stderr[-500:], flush=True)

    with ThreadPoolExecutor(4) as executor:
        list(executor.map(execute, tasks))
    print("DONE", len(tasks))
