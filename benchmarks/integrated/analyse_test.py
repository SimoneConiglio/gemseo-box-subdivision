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
"""Analyse the test of PROTOCOL.md: ``analyse_test.py <runs>...``."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from benchmarks.integrated import bbob
from benchmarks.integrated.run_test import BUDGET
from benchmarks.integrated.run_test import METHODS
from benchmarks.integrated.run_test import RUNS

TARGETS = (1e1, 1.0, 1e-1, 1e-2, 1e-4)
NAMES = ("area", "solved", "calls", "multi")


def first(row: dict, target: float) -> float:
    """Return the calls needed to reach a value."""
    return next((c for c, v in row["h"] if v <= target), np.inf)


def measure(row: dict, best: float) -> list[float]:
    """Return the criteria of a run."""
    if row["p"].startswith("beam"):
        # The objective of a beam is the logarithm of an amplitude.
        hits = [first(row, best + np.log(1.01))]
    else:
        hits = [first(row, best + t) for t in TARGETS]
    calls = np.minimum(hits, BUDGET)
    areas = 100 * (1 - calls / BUDGET)
    return [areas[-1], 100.0 * np.isfinite(hits[-1]), calls[-1], areas.mean()]


def show(title: str, rows: dict, keep, known: dict) -> dict:  # noqa: ANN001
    """Print the criteria over some runs and return them."""
    print(f"\n{title}")
    table = {}
    for method in METHODS:
        runs = [run for run in RUNS if keep(run) and (method, *run) in rows]
        if runs:
            table[method] = {r: measure(rows[method, *r], known[r[:2]]) for r in runs}
            means = np.mean(list(table[method].values()), axis=0)
            text = "  ".join(f"{a} {b:7.1f}" for a, b in zip(NAMES, means, strict=True))
            print(f"  {method:14s}{len(runs):4d}  {text}")
    return table


def main(paths: list[str]) -> None:
    """Print every table."""
    lines = [line for path in paths for line in Path(path).open()]
    rows = {(r["v"], r["p"], r["n"], r["s"]): r for r in map(json.loads, lines)}
    known: dict = {}
    for (_, p, n, _), row in rows.items():
        if p.startswith("beam"):
            known[p, n] = min(known.get((p, n), np.inf), row["best"])
        else:
            k, i = map(int, p.removeprefix("bbob_f").split("_i"))
            known[p, n] = bbob.optimum(k, i, n)

    def number(run: tuple) -> int:
        return int(run[0].removeprefix("bbob_f").split("_")[0])

    def is_bbob(run: tuple) -> bool:
        return run[0].startswith("bbob")

    table = show("BBOB", rows, is_bbob, known)
    rng = np.random.default_rng(0)
    draws = rng.integers(len(bbob.FUNCTIONS), size=(10000, len(bbob.FUNCTIONS)))
    print("\nouter approximation minus the other method, 95 % interval over functions")
    for method in METHODS[1:]:
        if method not in table or "oa" not in table:
            continue
        common = [run for run in table["oa"] if run in table[method]]
        by_function = np.array([
            np.mean(
                [
                    np.subtract(table["oa"][r], table[method][r])
                    for r in common
                    if number(r) == k
                ],
                axis=0,
            )
            for k in bbob.FUNCTIONS
        ])
        low, high = np.percentile(by_function[draws].mean(axis=1), [2.5, 97.5], axis=0)
        text = "  ".join(
            f"{a} {m:+.1f} [{x:+.1f}, {y:+.1f}]"
            for a, m, x, y in zip(
                NAMES, by_function.mean(axis=0), low, high, strict=True
            )
        )
        print(f"  {method:14s}{len(common):4d}  {text}")
    for n in (10, 20):
        show(
            f"BBOB, {n} variables", rows, lambda r, n=n: is_bbob(r) and r[1] == n, known
        )
    for group, functions in bbob.GROUPS.items():
        show(group, rows, lambda r, f=functions: is_bbob(r) and number(r) in f, known)
    show("beams", rows, lambda r: not is_bbob(r), known)
    print("\nBBOB runs solved per function, of 10")
    print(" " * 6 + "".join(f"{m:>15s}" for m in METHODS))
    for k in bbob.FUNCTIONS:
        counts = [
            sum(v[1] > 0 for r, v in table.get(m, {}).items() if number(r) == k)
            for m in METHODS
        ]
        print(f"  f{k:<4d}" + "".join(f"{c:15d}" for c in counts))


if __name__ == "__main__":
    main(sys.argv[1:])
