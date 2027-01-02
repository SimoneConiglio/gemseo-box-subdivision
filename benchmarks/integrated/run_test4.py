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
"""Run ``PROTOCOL4.md``: ``run_test4.py <file> [<method>...]``, all the methods by default.

``method``, ``former`` and ``cold`` are ``oriented-full`` of ``run_test3.py`` with the file
``axes/oriented.py`` of the commits of section 5; the others are those of ``run_test3.py``.
The runs in the file are not repeated. Environment: ``CLASS``, ``SEEDS``, ``LIMIT``, ``J``.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from benchmarks.integrated import families4
from benchmarks.integrated import run_test3

run_test3.families = families4
HERE = Path(__file__).resolve().parent
LIMIT = int(os.environ.get("LIMIT", "1800"))
VERSIONS = {"method": "4ec680e", "former": "82f6679", "cold": "e7d08ae"}
METHODS = (
    *VERSIONS,
    "profile",
    "coordinate-10",
    "coordinate-20",
    "coordinate-40",
    "exact",
    "fitted",
    "multistart:raw",
    "multistart:always",
    "dirmin_paired:raw",
    "dirmin_paired:always",
    "ipop_cmaes:raw",
)


def extract(folder: Path) -> None:
    """Write the version of ``oriented.py`` of each commit in its own folder."""
    for commit in VERSIONS.values():
        text = subprocess.run(
            ["git", "show", f"{commit}:./axes/oriented.py"],
            capture_output=True,
            text=True,
            check=True,
            cwd=HERE,
        ).stdout
        (folder / commit).mkdir()
        (folder / commit / "oriented.py").write_text(text)


def one(method: str, name: str, n: int, seed: int) -> None:
    """Run a method and print its history."""
    if method == "fitted" or ":" in method:
        run_test3.one(method, name, n, seed)
        return
    commit = VERSIONS.get(method, VERSIONS["method"])
    sys.path.insert(0, str(Path(os.environ["VERSIONS"]) / commit))
    import oriented  # noqa: PLC0415

    spent = {"calls_regions": 0, "calls_descents": 0}
    descend = oriented.Search.descend

    def counted(search, v, z=None):  # noqa: ANN001, ANN202
        begin = search.p.c
        try:
            return descend(search, v, z)
        finally:
            key = "calls_descents" if z is None else "calls_regions"
            spent[key] += search.p.c - begin

    oriented.Search.descend = counted
    target = run_test3.register(name, n, seed)
    begin = time.time()
    full = "oriented-full" if method in VERSIONS else method + "-full"
    row = run_test3.along_directions(full, name, n, seed, target)
    assert commit in oriented.__file__
    row |= {"p": name, "n": n, "s": seed, "t": round(time.time() - begin, 1)}
    print("\nR " + json.dumps(row | spent), flush=True)


def main(out: Path, methods: tuple) -> None:
    """Run what is missing from the file."""
    rows = [json.loads(line) for line in out.open()] if out.exists() else []
    done = {(r["v"], r["p"], r["n"], r["s"]) for r in rows}
    runs = families4.RUNS
    if "SEEDS" in os.environ:
        runs = [r for r in runs if str(r[2]) in os.environ["SEEDS"].split(",")]
    if "CLASS" in os.environ:
        names = [p for c in os.environ["CLASS"] for p in families4.CLASSES[c]]
        runs = [r for r in runs if r[0] in names]
    todo = [
        (v, *r)
        for r in runs
        for v in methods
        if (v, *r) not in done and (v != "exact" or r[0] in families4.CLASSES["A"])
    ]

    def launch(task: tuple) -> None:
        command = [sys.executable, "-W", "ignore", __file__, "one", *map(str, task)]
        v, name, n, seed = task
        row = {"v": v, "p": name, "n": n, "s": seed, "best": None, "h": []}
        row |= {"t": LIMIT, "used": 0, "failed": "time"}
        for _ in range(2):
            try:
                result = subprocess.run(  # noqa: S603
                    command, capture_output=True, text=True, timeout=LIMIT, check=False
                )
            except subprocess.TimeoutExpired:
                print("TIMEOUT", task, flush=True)
                continue
            lines = [x[2:] for x in result.stdout.splitlines() if x.startswith("R ")]
            if lines:
                row = json.loads(lines[0]) | {"v": v}
            else:
                print("FAILED", task, result.stderr[-800:], flush=True)
                row["failed"] = result.stderr[-300:]
            break
        with out.open("a") as file:
            file.write(json.dumps(row) + "\n")

    with tempfile.TemporaryDirectory() as folder:
        extract(Path(folder))
        os.environ["VERSIONS"] = folder
        with ThreadPoolExecutor(int(os.environ.get("J", "4"))) as pool:
            list(pool.map(launch, todo))
    print("DONE", len(todo), flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "one":
        one(sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]))
    else:
        main(Path(sys.argv[1]), tuple(sys.argv[2:]) or METHODS)
