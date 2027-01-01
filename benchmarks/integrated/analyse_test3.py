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
"""Analyse the test of ``PROTOCOL3.md``: ``analyse_test3.py <method> <runs>...``.

The method is ``oriented`` or ``oriented-full``, as decided in section 3; its rivals of H2
have the same suffix. The rows whose method is ``reference`` only give best values.
"""

from __future__ import annotations

import gzip
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from benchmarks.integrated import families as f

BUDGET = 2500
LEVEL = 100 * (1 - 0.05 / 3)
MARGIN = 5
MOST = 8
"""The functions of class A, of 10, where the method must have the larger area."""


def read(paths: list[str]) -> dict:
    """Return the rows, by method, problem, dimension and seed."""
    rows = {}
    for path in paths:
        opened = gzip.open(path, "rt") if path.endswith("gz") else Path(path).open()
        with opened as file:
            for line in file:
                r = json.loads(line)
                rows[r["v"], r["p"], r["n"], r["s"]] = r
    return rows


def _optimum(instance: tuple) -> float:
    return f.build(*instance).optimum


def best_values(rows: dict) -> dict:
    """Return the optimal value of each instance, or the best one found."""
    known: dict = {}
    instances = sorted({k[1:] for k in rows})
    with ProcessPoolExecutor() as pool:
        values = pool.map(_optimum, instances, chunksize=8)
        optima = dict(zip(instances, values, strict=True))
    for (_, *k), r in rows.items():
        k = tuple(k)  # noqa: PLW2901
        optimum = optima[k]
        if not np.isnan(optimum):
            known[k] = optimum
            if r["best"] is not None and r["best"] < optimum - 1e-6 * max(1, abs(optimum)):
                print("BELOW THE OPTIMUM", r["v"], k, r["best"], optimum)
        elif r["best"] is not None:
            known[k] = min(known.get(k, np.inf), r["best"])
    return known


def measure(row: dict, best: float) -> tuple[float, float]:
    """Return the area and whether the run is solved, in percent."""
    target = best + f.tolerance(row["p"], best) * (1 + 1e-9)
    calls = next((c for c, v in row["h"] if v <= target), np.inf)
    solved = calls <= BUDGET
    return 100 * (1 - calls / BUDGET) if solved else 0.0, 100.0 * solved


def compare(score: dict, ours: str, rival: str, names: tuple) -> tuple:
    """Return the mean differences, their intervals and the functions won, lost."""
    d = np.array([
        np.mean(
            [
                np.subtract(score[ours, *k[1:]], s)
                for k, s in score.items()
                if k[0] == rival and k[1] == name
            ],
            axis=0,
        )
        for name in names
    ])
    draws = np.random.default_rng(0).integers(len(names), size=(20000, len(names)))
    tail = (100 - LEVEL) / 2
    low, high = np.percentile(d[draws].mean(1), [tail, 100 - tail], axis=0)
    return d.mean(0), low, high, int((d[:, 0] > 0).sum()), int((d[:, 0] < 0).sum())


def main(ours: str, paths: list[str]) -> None:
    """Print the checks, the verdicts, then the tables."""
    rows = read(paths)
    known = best_values(rows)
    rows = {k: r for k, r in rows.items() if k[0] != "reference"}
    variants = sorted({k[0] for k in rows}, key=lambda v: (v != ours, v))
    score = {k: measure(r, known[k[1:]]) for k, r in rows.items()}
    suffix = ours.removeprefix("oriented")

    print("CHECKS: runs, failed, runs which stopped early without solving their problem")
    for v in variants:
        mine = {k: r for k, r in rows.items() if k[0] == v}
        early = [
            k[1:] for k, r in mine.items() if r["used"] < BUDGET - 100 and not score[k][1]
        ]
        failed = [k[1:] for k, r in mine.items() if "failed" in r]
        print(f"  {v:22s}{len(mine):5d}{len(failed):4d}{len(early):4d}  {(failed + early)[:5]}")

    def mean(v: str, names: tuple, keep=lambda k: True) -> np.ndarray:  # noqa: ANN001, ARG005
        found = [s for k, s in score.items() if k[0] == v and k[1] in names and keep(k)]
        return np.mean(found, axis=0) if found else np.full(2, np.nan)

    def best_version(rival: str, names: tuple) -> str | None:
        """Return the version of a rival with the largest area."""
        versions = [
            v
            for v in variants
            if v != ours and (v == rival or v.startswith((rival + ":", rival + "-")))
        ]
        versions = [v for v in versions if not np.isnan(mean(v, names)[0])]
        return max(versions, key=lambda v: mean(v, names)[0], default=None)

    claims = {
        "H1": ("A", ("fitted", "multistart", "dirmin_paired", "ipop_cmaes", "gpseq")),
        "H2": ("A", ("coordinate", "profile" + suffix)),
        "H3": ("B", ("fitted",)),
    }
    for claim, (label, rivals) in claims.items():
        names, verdicts = f.CLASSES[label], []
        print(f"\n{claim}, class {label}: {ours} minus each rival, {LEVEL:.1f} % intervals")
        for rival in rivals:
            v = best_version(rival, names)
            if v is None:
                print(f"  {rival}: MISSING")
                verdicts.append("missing")
                continue
            m, low, high, won, lost = compare(score, ours, v, names)
            if claim == "H1":
                holds = low[0] > 0 and low[1] > 0 and won >= MOST
                refuted = high[0] < 0 or high[1] < 0
            elif claim == "H2":
                holds = low[0] > 0 and low[1] > -MARGIN and won >= MOST
                refuted = high[0] < 0 or high[1] < -MARGIN
            else:
                holds, refuted = low[0] > -MARGIN, high[0] < -MARGIN
            verdicts.append("holds" if holds else "refuted" if refuted else "inconclusive")
            print(
                f"  {v:22s}area {m[0]:+6.1f} [{low[0]:+.1f}, {high[0]:+.1f}]"
                f"  solved {m[1]:+6.1f} [{low[1]:+.1f}, {high[1]:+.1f}]"
                f"  functions won {won}, lost {lost} of {len(names)}  {verdicts[-1]}"
            )
        order = ("missing", "refuted", "inconclusive", "holds")
        print(f"  {claim}: {next(x for x in order if x in verdicts).upper()}")

    groups = {"A": f.CLASSES["A"], "B": f.CLASSES["B"]} | f.GROUPS
    print("\nAREA / SOLVED (%) by group" + "".join(f"{g:>11s}" for g in groups))
    for v in variants:
        cells = [mean(v, names) for names in groups.values()]
        print(f"  {v:24s}" + "".join(f"{a:6.1f}/{s:4.0f}" for a, s in cells))
    print("  (gpseq: instances 1 to 5 only)")
    print("\nAREA / SOLVED (%) by function and dimension")
    short = "".join(f"{v[:10]:>11s}" for v in variants)
    print(" " * 24 + short)
    for name in f.NAMES:
        for n in f.dimensions(name):
            cells = [mean(v, (name,), lambda k, n=n: k[2] == n) for v in variants]
            line = "".join(f"{a:6.1f}/{s:4.0f}" for a, s in cells)
            print(f"  {name:18s}{n:3d} {line}")
    print("\nDIRECTIONS of the method: found (%), calls spent, least cosine (mean, worst)")
    for name in f.NAMES:
        r = [r for k, r in rows.items() if k[0] == ours and k[1] == name and "number" in r]
        if r:
            w = [x["worst"] for x in r if "worst" in x] or [np.nan]
            found = 100 * np.mean([x["turned"] for x in r])
            calls = np.mean([x["turning"] for x in r])
            print(f"  {name:18s}{found:6.0f}{calls:7.0f}{np.mean(w):9.4f}{np.min(w):9.4f}")
    print("\nSECONDS of a run (mean, longest); masters stopped by their limit")
    for v in variants:
        mine = [r for k, r in rows.items() if k[0] == v]
        t = [r["t"] for r in mine]
        stopped = sum(r.get("stopped", 0) for r in mine)
        print(f"  {v:22s}{np.mean(t):7.1f}{max(t):8.1f}{stopped:7d} of {sum(r.get('masters', 0) for r in mine)}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
