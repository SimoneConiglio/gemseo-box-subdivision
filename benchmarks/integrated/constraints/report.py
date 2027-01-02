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
"""Report the runs: share solved, area under the data profile, median and time.

Usage: ``report.py <runs> [<references>]``. The best known value of a problem is the
best one of the runs and of the references.
"""

from __future__ import annotations

import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

TOLERANCE = 1e-4


def read(path: str) -> list[dict]:
    """Return the rows of a file."""
    return [json.loads(line) for line in Path(path).read_text().splitlines()]


def measure(run: dict, best: float) -> tuple[bool, float]:
    """Return whether a run is solved, and the share of its budget left then."""
    target = best + TOLERANCE * abs(best)
    for cost, value in run["history"]:
        if value <= target:
            return True, 1 - cost / run["budget"]
    return False, 0.0


if __name__ == "__main__":
    runs = read(sys.argv[1])
    known = defaultdict(lambda: np.inf)
    for path in sys.argv[1:]:
        for row in read(path):
            known[row["problem"]] = min(known[row["problem"]], row["best"])
    methods = sorted({run["method"] for run in runs})
    groups = defaultdict(list)
    for run in runs:
        solved, area = measure(run, known[run["problem"]])
        gap = (run["best"] - known[run["problem"]]) / abs(known[run["problem"]])
        item = solved, area, run["best"], gap, run["t"], run["cost"] / run["budget"]
        kind = run["problem"].split("_")[1]
        kind = f"all {kind}" if kind in "abc" else run["problem"]
        for key in {run["problem"], kind, "all"}:
            groups[key, run["method"]].append(item)
    for problem in sorted({key[0] for key in groups}):
        print(f"{problem}" + (f" best {known[problem]:.6f}" * (problem in known)))
        for method in methods:
            items = groups.get((problem, method))
            if not items:
                continue
            solved, area, value, gap, t, spent = np.array(items, dtype=float).T
            median = f" median {np.median(value):.5f}" if problem in known else ""
            print(
                f"  {method:16s} {len(items):3d} runs"
                f" solved {100 * solved.mean():5.1f}%"
                f" area {100 * area.mean():5.1f}{median}"
                f" gap {100 * np.median(gap):.3f}%"
                f" time {np.median(t):.0f} s spent {100 * spent.mean():.0f}%"
                f" none {int(np.isinf(value).sum())}"
            )
