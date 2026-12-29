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

"""Report the repetitions of the cantilever: values, tests and boxes chosen."""

import json
from math import exp
from pathlib import Path

import numpy as np
from scipy.stats import mannwhitneyu

HERE = Path(__file__).parent / "cantilever"
SEEDS = range(101, 106)
N_FIRST = 20
GROUPS = {
    "random": "random_450_design_{}",
    "surrogate": "surrogate_450_design_{}",
    "surrogate, four probes": "surrogate_450_design_{}_probes_4",
}


def describe(name: str) -> float:
    """Print one run and return its compliance."""
    r = json.loads((HERE / f"{name}.json").read_text())
    boxes = np.array([b["box"] for b in r["boxes"]])
    before = [b["designs_before"] for b in r["boxes"]]
    changed = (boxes[:, None] != boxes[None]).sum(2)
    nearest = [changed[i, :i].min() for i in range(N_FIRST, len(boxes))]
    start, end = (
        exp(r["best"][i - 1]) - 1 for i in (before[N_FIRST], r["designs_before_polish"])
    )
    print(
        f"{name:36s}{r['compliance']:7.2f}  after the first boxes {start:.2f}, "
        f"before the final MMA {end:.2f}, boxes {len(boxes)}, "
        f"iterations {len(set(before)) - 1}, "
        f"poses changed from the closest box {np.median(nearest):.0f}"
    )
    return r["compliance"]


for name in ("surrogate_450", "surrogate_1800", "random_450_1", "random_450_2"):
    describe(name)
if (HERE / "surrogate_450_probes_4.json").exists():
    describe("surrogate_450_probes_4")
values = {}
for group, pattern in GROUPS.items():
    names = [pattern.format(seed) for seed in SEEDS]
    if all((HERE / f"{name}.json").exists() for name in names):
        print()
        values[group] = [describe(name) for name in names]
        low, median, high = np.percentile(values[group], (0, 50, 100))
        print(f"{group}: {low:.2f}, median {median:.2f}, {high:.2f}")
print()
groups = list(values)
for i, a in enumerate(groups):
    for b in groups[i + 1 :]:
        p = mannwhitneyu(values[a], values[b], method="exact").pvalue
        print(f"{a} against {b}: p = {p:.3f}")
