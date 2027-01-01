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
"""Analyse ``PROTOCOL3.md``: ``analyse_families.py <runs>...``, all the runs at once."""

from __future__ import annotations

import collections
import json
import sys
from pathlib import Path

import numpy as np
from benchmarks.integrated import families
from benchmarks.integrated.analyse_test2 import measure

MARGIN = -5
RIVALS = ("coordinate", "gp", "multistart", "dirmin_paired", "ipop_cmaes")
KEYS = collections.defaultdict(list)
for run in families.RUNS:
    KEYS[run[0]].append(run)
BY_FUNCTION = [
    [
        next(p for p in families.FAMILIES[f] if p.split("_")[0] == name)
        for name in families.TERMS
    ]
    for f in ("separable", "slight", "rotated")
]


def main(paths: list[str]) -> None:
    """Print the checks, the means by family and the differences."""
    rows = [json.loads(line) for path in paths for line in Path(path).open()]
    known = {}
    for r in rows:
        k = r["p"], r["n"]
        optimum = np.nan if k[0].startswith("beam") else families.build(*k).optimum
        if np.isnan(optimum):
            optimum = np.fmin(
                known.get(k, np.nan), r["best"] if r["best"] is not None else np.nan
            )
        elif r["best"] is not None and r["best"] < optimum - 1e-6 * max(
            1, abs(optimum)
        ):
            print("BELOW THE OPTIMUM", r["v"], k, r["best"], optimum)
        known[k] = optimum
    score = collections.defaultdict(dict)
    for r in rows:
        score[r["v"]][r["p"], r["n"], r["s"]] = measure(r, known[r["p"], r["n"]])[:2]
    print("method, runs, without result, under 2300 calls")
    for v, q in score.items():
        mine = [r for r in rows if r["v"] == v]
        print(
            f"  {v:24s}{len(q):4d}{sum(r['best'] is None for r in mine):4d}"
            f"{sum(r['used'] < 2300 for r in mine):4d}"
        )

    def table(v: str, big: bool | None = None) -> dict:
        return {
            p: np.mean(
                [score[v].get(k, (0.0, 0.0)) for k in keys if big in (None, k[1] > 10)],
                axis=0,
            )
            for p, keys in KEYS.items()
        }

    means = {v: table(v) for v in score}
    family = lambda t, f: np.mean([t[p] for p in families.FAMILIES[f]], axis=0)  # noqa: E731
    overall = lambda t: np.mean([family(t, f) for f in families.FAMILIES], axis=0)  # noqa: E731
    for label, big in (
        ("all", None),
        ("9 or 10 variables", False),
        ("18 to 20 variables", True),
    ):
        print(
            f"\n{label}: area and % solved | "
            + " | ".join(families.FAMILIES)
            + " | overall"
        )
        tables = {v: table(v, big) for v in score}
        for v in sorted(score, key=lambda v: -overall(tables[v])[0]):
            cells = [family(tables[v], f) for f in families.FAMILIES] + [
                overall(tables[v])
            ]
            print(f"  {v:24s}" + " | ".join("{:5.1f}{:6.1f}".format(*c) for c in cells))

    rng = np.random.default_rng(0)
    first = rng.integers(8, size=(20000, 8))
    second = rng.integers(8, size=(20000, 8))

    def compare(ours: str, v: str, level: float) -> None:
        cells = []
        delta = {p: means[ours][p] - means[v][p] for p in KEYS}
        parts = [
            np.array([delta[p] for p in names])[first].mean(1) for names in BY_FUNCTION
        ]
        parts.append(
            np.array([delta[p] for p in families.FAMILIES["other"]])[second].mean(1)
        )
        parts.append(np.mean(parts, axis=0))
        centers = [family(delta, f) for f in families.FAMILIES] + [overall(delta)]
        for c, b in zip(centers, parts, strict=True):
            low, high = np.percentile(b, [50 * level, 100 - 50 * level], axis=0)
            word = (
                "better"
                if low[0] > 0
                else "not inferior"
                if low[0] > MARGIN
                else ("worse" if high[0] < 0 else "not shown")
            )
            cells.append(
                f"{c[0]:+6.1f} [{low[0]:+.1f}, {high[0]:+.1f}] solved {c[1]:+.0f}"
                f" [{low[1]:+.0f}, {high[1]:+.0f}] {word}"
            )
        for name, cell in zip([*families.FAMILIES, "overall"], cells, strict=True):
            print(f"  {v:24s}{name:10s}{cell}")

    print(
        "\nOUTER APPROXIMATION of the package minus the best version of each method, 95 %"
    )
    for rival in RIVALS:
        versions = [v for v in score if v.split(":")[0].rstrip("0123456789") == rival]
        if "oa:raw" in score and versions:
            compare("oa:raw", max(versions, key=lambda v: overall(means[v])[0]), 0.05)
    pilots = [v for v in score if v.startswith("pilot-") and v != "pilot-fitted:raw"]
    if "pilot-fitted:raw" in score and pilots:
        print(f"\nPILOT fitted minus each pilot, {100 - 5 / 8:.1f} %")
        for v in pilots:
            compare("pilot-fitted:raw", v, 0.05 / 8)


if __name__ == "__main__":
    main(sys.argv[1:])
