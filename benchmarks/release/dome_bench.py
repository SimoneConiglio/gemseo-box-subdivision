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
"""Run several variants of :mod:`benchmarks.release.dome`, resuming what is missing.

Usage: python -m benchmarks.release.dome_bench <out> <first seed> <end> <cases> <variant>...
"""

# ruff: noqa
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

if __name__ == "__main__":
    out, a, b, cases, *variants = sys.argv[1:]
    done = set()
    if Path(out).exists():
        done = {(r["variant"], r["case"], r["seed"]) for r in map(json.loads, open(out))}
    tasks = [
        (v, c, s)
        for s in range(int(a), int(b))
        for c in cases.split(",")
        for v in variants
        if (v, c, s) not in done
    ]

    def go(t):
        q = subprocess.run(
            [sys.executable, "-W", "ignore", "-m", "benchmarks.release.dome", out, *map(str, t)],
            capture_output=True,
            text=True,
        )
        if q.returncode:
            print("FAILED", t, q.stderr[-400:], flush=True)

    with ThreadPoolExecutor(4) as pool:
        list(pool.map(go, tasks))
    print("DONE", len(tasks))
