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
"""Analyse ``PROTOCOL4.md``: ``analyse_origin.py [<runs>...]``.

The runs of the third test are read beside this file and give the references.
"""

from __future__ import annotations

import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from benchmarks.integrated import families
from benchmarks.integrated.analyse_families import BY_FUNCTION
from benchmarks.integrated.analyse_families import KEYS
from benchmarks.integrated.analyse_test2 import measure

HERE = Path(__file__).parent
THIRD_TEST = ("families_main.jsonl.gz", "families_pilots.jsonl.gz")
ORIGIN = (
    "fitted",
    "fitted-values",
    "fitted-centre",
    "fitted-boxes",
    "classic",
    "gpseq",
    "gpseq-start",
    "uniform",
    "uniform-start",
)
COMPARISONS = (
    ("1", "fitted-boxes", "classic"),
    ("2", "fitted", "fitted-boxes"),
    ("3", "fitted", "fitted-values"),
    ("4", "fitted", "fitted-centre"),
    ("5", "fitted", "gpseq-start"),
    ("5", "fitted", "uniform-start"),
    ("-", "fitted-boxes", "gpseq"),
    ("-", "gpseq-start", "gpseq"),
    ("-", "uniform-start", "uniform"),
)
INTERVALS = ("fitted-m5", "fitted-m7", "fitted", "fitted-m14", "fitted-m20")


def read(path: Path) -> list[dict]:
    """Return the runs of a file."""
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt") as file:
        return [json.loads(line) for line in file]


def family(table: dict, name: str) -> np.ndarray:
    """Return the mean of a family."""
    return np.mean([table[p] for p in families.FAMILIES[name]], axis=0)


def main(paths: list[str]) -> None:
    """Print the means and the differences."""
    third = [r for name in THIRD_TEST for r in read(HERE / name)]
    known = {}
    for r in third:
        k = r["p"], r["n"]
        known[k] = np.fmin(known.get(k, np.nan), r["best"])
    for k in known:
        if not k[0].startswith("beam"):
            optimum = families.build(*k).optimum
            known[k] = known[k] if np.isnan(optimum) else optimum
    score = defaultdict(dict)
    for r in third + [r for path in paths for r in read(Path(path))]:
        name = r["v"].removeprefix("pilot-").removesuffix(":raw")
        k = r["p"], r["n"]
        if r["best"] < known[k] - 1e-4 * max(1, abs(known[k])):
            print("below the reference", name, *k, r["s"], r["best"], known[k])
        score[name][(*k, r["s"])] = measure(r, known[k])[:2]

    def table(name: str, big: bool | None = None) -> dict:
        return {
            p: np.mean(
                [
                    score[name].get(k, (0.0, 0.0))
                    for k in keys
                    if big in (None, k[1] > 10)
                ],
                axis=0,
            )
            for p, keys in KEYS.items()
        }

    def show(names: tuple[str, ...]) -> None:
        for label, big in (("all", None), ("small", False), ("large", True)):
            print(f"\n{label}: area and % solved |", " | ".join(families.FAMILIES))
            for name in names:
                if name in score:
                    t = table(name, big)
                    cells = [family(t, f) for f in families.FAMILIES]
                    cells.append(np.mean(cells, axis=0))
                    print(
                        f"  {name:15s}{len(score[name]):4d} "
                        + " | ".join(
                            f"{area:5.1f}{solved:6.1f}" for area, solved in cells
                        )
                    )

    rng = np.random.default_rng(0)
    first = rng.integers(8, size=(20000, 8))
    second = rng.integers(8, size=(20000, 8))

    def compare(label: str, ours: str, other: str, level: float) -> None:
        if ours not in score or other not in score:
            return
        a, b = table(ours), table(other)
        delta = {p: a[p] - b[p] for p in KEYS}
        groups = [(names, first) for names in BY_FUNCTION]
        groups.append((families.FAMILIES["other"], second))
        parts = [
            np.array([delta[p] for p in names])[draw].mean(1) for names, draw in groups
        ]
        parts.append(np.mean(parts, axis=0))
        centers = [family(delta, f) for f in families.FAMILIES]
        centers.append(np.mean(centers, axis=0))
        cells = []
        for c, draws in zip(centers, parts, strict=True):
            low, high = np.percentile(draws[:, 0], [50 * level, 100 - 50 * level])
            cells.append(f"{c[0]:+6.1f} [{low:+5.1f}, {high:+5.1f}]")
        print(f"  {label} {ours:>13s} - {other:14s}" + " | ".join(cells))

    print("\n1. ORIGIN OF THE GAIN")
    show(ORIGIN)
    print("\ndifferences of area, 95 %:", " | ".join(families.FAMILIES), "| overall")
    for comparison in COMPARISONS:
        compare(*comparison, 0.05)
    print("\n2. NUMBER OF INTERVALS")
    show(INTERVALS)
    print("\ndifferences of area, 98.75 %")
    for name in INTERVALS:
        if name != "fitted":
            compare(" ", name, "fitted", 0.05 / 4)
    print("\n3. ITERATIONS OF A SUB-PROBLEM")
    show(("oa", "oa40"))
    compare(" ", "oa", "oa40", 0.05)


if __name__ == "__main__":
    main(sys.argv[1:])
