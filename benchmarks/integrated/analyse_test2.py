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
"""Analyse the test of ``PROTOCOL2.md``: ``analyse_test2.py <runs>...``."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from benchmarks.integrated import unseen

BUDGET = 2500
RIVALS = ("coordinate", "gp", "multistart", "dirmin_paired", "ipop_cmaes")
CLASSES = {"A": unseen.CLASS_A, "B": unseen.CLASS_B}


def measure(row: dict, best: float) -> tuple[float, float, float]:
    """Return the area, whether the run is solved, and its calls."""
    beam = row["p"].startswith("beam")
    target = best + (np.log(1.01) if beam else 1e-4 * max(1, abs(best)))
    calls = next((c for c, v in row["h"] if v <= target), np.inf)
    calls, solved = min(calls, BUDGET), calls <= BUDGET
    return 100 * (1 - calls / BUDGET), 100.0 * solved, calls


def main(paths: list[str]) -> None:
    """Print the check of the budgets, then the scores."""
    lines = [line for path in paths for line in Path(path).open()]
    rows = {(r["v"], r["p"], r["n"], r["s"]): r for r in map(json.loads, lines)}
    variants = sorted({key[0] for key in rows})
    print("runs, and those which stopped before 2400 calls")
    for v in variants:
        runs = [r for key, r in rows.items() if key[0] == v]
        early = [(r["p"], r["n"], r["s"], r["used"]) for r in runs if r["used"] < 2400]
        print(f"  {v:22s}{len(runs):4d}  early {len(early):3d}  {early[:4]}")

    known: dict = {}
    for (_, p, n, _), r in rows.items():
        optimum = float("nan")
        if not p.startswith("beam"):
            optimum = unseen.build(p, n).optimum
        if np.isnan(optimum) and r["best"] is not None:
            known[p, n] = min(known.get((p, n), np.inf), r["best"])
        elif not np.isnan(optimum):
            known[p, n] = optimum
            if r["best"] is not None and r["best"] < optimum - 1e-6 * abs(optimum):
                print("BELOW THE OPTIMUM", r["v"], p, n, r["best"], optimum)
    score = {key: measure(r, known[key[1:3]]) for key, r in rows.items()}
    ours = next(v for v in variants if v.startswith("oa"))

    def mean(v: str, names: tuple, n: int | None = None) -> np.ndarray:
        values = [
            s
            for k, s in score.items()
            if k[0] == v and k[1] in names and n in (None, k[2])
        ]
        return np.mean(values, axis=0)

    rng = np.random.default_rng(0)
    for label, names in CLASSES.items():
        print(f"\nCLASS {label}: area, solved, calls | 10 variables | 20 variables")
        for v in variants:
            text = [
                "{:6.1f}{:7.1f}{:8.0f}".format(*mean(v, names, None)),
                *(
                    "{:6.1f}{:7.1f}".format(
                        *np.mean(
                            [
                                s
                                for k, s in score.items()
                                if k[0] == v and k[1] in names and (k[2] > 10) == big  # noqa: PLR2004
                            ],
                            axis=0,
                        )[:2]
                    )
                    for big in (False, True)
                ),
            ]
            print(f"  {v:22s}" + " | ".join(text))
        draws = rng.integers(len(names), size=(10000, len(names)))
        print("  outer approximation minus the best version of each method")
        for rival in RIVALS:
            versions = [v for v in variants if v.split(":")[0].rstrip("0123456789") == rival]
            if not versions:
                continue
            v = max(versions, key=lambda v: mean(v, names)[0])
            difference = np.array([
                np.mean(
                    [
                        np.subtract(score[ours, *k[1:]], score[k])
                        for k in score
                        if k[0] == v and k[1] == name
                    ],
                    axis=0,
                )
                for name in names
            ])
            low, high = np.percentile(
                difference[draws].mean(axis=1), [2.5, 97.5], axis=0
            )
            middle = difference.mean(axis=0)
            text = "  ".join(
                f"{t} {middle[i]:+.1f} [{low[i]:+.1f}, {high[i]:+.1f}]"
                for i, t in enumerate(("area", "solved", "calls"))
            )
            if label == "A":
                verdict = "better" if low[0] > 0 and low[1] > 0 else "NOT SHOWN"
            elif low[0] > -5:  # noqa: PLR2004
                verdict = "not inferior"
            else:
                verdict = "INFERIOR" if high[0] < -5 else "NOT SHOWN"  # noqa: PLR2004
            print(f"  {v:22s}{text}  {verdict}")

    print("\nruns solved, of 5" + " " * 13 + "".join(f"{v[:13]:>14s}" for v in variants))
    for name in (*unseen.CLASS_A, *unseen.CLASS_B, *unseen.TURNED):
        for n in unseen.DIMENSIONS.get(name, (10, 20)):
            counts = [
                sum(s[1] > 0 for k, s in score.items() if k[:3] == (v, name, n))
                for v in variants
            ]
            print(f"  {name:22s}{n:4d}  " + "".join(f"{c:14d}" for c in counts))


if __name__ == "__main__":
    main(sys.argv[1:])
