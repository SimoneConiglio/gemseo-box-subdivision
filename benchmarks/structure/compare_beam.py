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
"""Comparison of the methods on the harmonic beams.

Usage, from the root of the repository:
    python -m benchmarks.structure.compare_beam baselines <segments> <problems> <seeds>
    python -m benchmarks.structure.compare_beam report
"""

from __future__ import annotations

import json
import operator
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import wilcoxon

from benchmarks import data_profiles

OUT = Path(__file__).parent / "beam"
METHODS = (
    "multistart",
    "multistart_10",
    "mlsl",
    "dirmin_paired",
    "tunneling",
    "cmaes",
    "ipop_cmaes",
    "direct_global",
)
OA_PAPER = ("swept", "density_10")
OA_SAME = ("oafull", "oalsqfull")
TWO = ("two-gpfull", "two-oafull", "two-oalsqfull", "two-randomtrfull")
SURROGATE, RANDOM = "gp_cut_3_2_10_10", "random_box_0_2_10_10"
SCREENING = Path(__file__).parent / "screening"


def baselines(
    dimension: str, problems: str, seeds: str, methods: tuple = METHODS
) -> None:
    """Run the established methods, skipping the finished runs."""
    for method in methods:
        data_profiles.collect(
            int(dimension),
            (method,),
            tuple(problems.split(",")),
            tuple(map(int, seeds.split(","))),
            None,
            OUT / f"{method}-{dimension}.jsonl",
            2500,
            OUT / f"{method}-{dimension}-failures.json",
        )
        print(method, dimension, "done", flush=True)  # noqa: T201


def holm(p_values: dict) -> dict:
    """Return the p-values corrected by the method of Holm."""
    corrected, largest = {}, 0.0
    for i, key in enumerate(sorted(p_values, key=p_values.get)):
        largest = max(largest, min(1.0, p_values[key] * (len(p_values) - i)))
        corrected[key] = largest
    return corrected


def screened() -> dict:
    """Return the best amplitudes of the screening, by problem and segments."""
    best = {}
    for path in SCREENING.glob("beam*.txt"):
        for line in path.read_text().splitlines():
            words = line.replace(":", " ").replace(",", " ").split()
            frequency = words[4].removesuffix(".0")
            best[f"beam_{words[0]}_{frequency}", int(words[1])] = np.log(
                float(words[9])
            )
    return best


def report() -> None:
    """Print the comparison."""
    values = defaultdict(dict)
    for path in OUT.glob("*.jsonl"):
        for line in path.read_text().splitlines():
            run = json.loads(line)
            method = run.get("mode") or run["method"]
            if run.get("intervals") == 2:
                method = f"two-{method}"
            key = run["problem"], run.get("dim") or run["dimension"]
            values[method, key][run["seed"]] = run["best"]
    keys = sorted({key for _, key in values}, key=operator.itemgetter(1, 0))
    methods = [
        m
        for m in (SURROGATE, RANDOM, *OA_SAME, *OA_PAPER, *TWO, *METHODS)
        if any(values[m, k] for k in keys)
    ]
    known = screened()
    best = {
        k: min(known[k], *(min(values[m, k].values()) for m in methods if values[m, k]))
        for k in keys
    }
    for method in methods:
        gaps = [
            100 * (np.exp(np.array(list(values[method, k].values())) - best[k]) - 1)
            for k in keys
        ]
        print(  # noqa: T201
            f"{method:22s} runs {sum(map(len, gaps)):3d}, within 1 %: "
            f"{sum((g < 1).sum() for g in gaps):3d}  "
            + " ".join(f"{(g < 1).sum():2d}" for g in gaps)
            + "  median gap (%) "
            + " ".join(f"{np.median(g):6.1f}" for g in gaps)
        )
    print("problems:", *keys)  # noqa: T201
    pairs = [(SURROGATE, m) for m in methods[1:]]
    pairs += [
        (m, o)
        for m in (*OA_SAME, *OA_PAPER)
        if m in methods
        for o in (RANDOM, "multistart")
    ]
    pairs += [
        (m, o)
        for m in TWO
        if m in methods
        for o in (TWO[-1], "multistart", "multistart_10")
        if o != m
    ]
    pairs += [
        pair
        for pair in ((TWO[0], SURROGATE), (TWO[1], "oafull"), (TWO[-1], RANDOM))
        if pair[0] in methods
    ]
    if set(OA_SAME) <= set(methods):
        pairs.append(OA_SAME)
        first, second = (
            np.array([
                values[m, k][s] for k in keys for s in sorted(values[OA_SAME[0], k])
            ])
            for m in OA_SAME
        )
        ranks = np.where(np.abs(first - second) < 1e-6, 1.5, 1.0 + (first > second))
        print(f"mean rank of {OA_SAME}: {ranks.mean():.3f}, {3 - ranks.mean():.3f}")  # noqa: T201
    for reference, method in pairs:
        p_values, sides = {}, {}
        for key in keys:
            a, b = values[reference, key], values[method, key]
            seeds = sorted(set(a) & set(b))
            d = np.array([a[s] - b[s] for s in seeds])
            d[np.abs(d) < 1e-6] = 0.0
            sides[key] = (d < 0).sum(), (d > 0).sum()
            p_values[key] = wilcoxon(d[d != 0]).pvalue if d.any() else 1.0
        p_values = holm(p_values)
        won = [k for k in keys if p_values[k] < 0.05 and sides[k][0] > sides[k][1]]
        lost = [k for k in keys if p_values[k] < 0.05 and sides[k][0] < sides[k][1]]
        print(  # noqa: T201
            f"{reference:16s} against {method:20s} better on {len(won)}, worse on "
            f"{len(lost)}; wins/losses "
            + " ".join(f"{a}/{b}" for a, b in sides.values())
            + "; p "
            + " ".join(f"{p_values[k]:.2g}" for k in keys)
        )


if __name__ == "__main__":
    if sys.argv[1] == "report":
        report()
    elif sys.argv[1] == "oa":
        baselines(*sys.argv[2:], OA_PAPER)
    else:
        baselines(*sys.argv[2:])
