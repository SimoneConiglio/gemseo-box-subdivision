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
"""Analyse the test of ``PROTOCOL4.md``: ``analyse_test4.py <runs>...``.

The checks come first, then the verdicts of section 6, then the tables. The rows whose
method is ``reference`` only give best values.
"""

from __future__ import annotations

import sys

import numpy as np
from benchmarks.integrated import analyse_test3 as base
from benchmarks.integrated import families4 as f

base.f = f
base.LEVEL = 98.75
BUDGET, MARGIN, MOST = 2500, 5, 14
OURS = "method"
CLAIMS = {
    "H1": ("A", "profile"),
    "H2": ("A", "coordinate"),
    "H3": ("B", "fitted"),
    "H4": ("A", "former"),
}


def verdict(claim: str, low, high, won: int) -> str:  # noqa: ANN001
    """Return the verdict of section 6 from the ends of the intervals."""
    if claim == "H3":
        holds, refuted = low[0] > -MARGIN, high[0] < -MARGIN
    else:
        holds = low[0] > 0 and low[1] > -MARGIN and won >= MOST
        refuted = high[0] < 0 or high[1] < -MARGIN
    return "HOLDS" if holds else "REFUTED" if refuted else "INCONCLUSIVE"


def main(paths: list[str]) -> None:
    """Print the checks, the verdicts, then the tables."""
    rows = base.read(paths)
    known = base.best_values(rows)
    refs = {k[1:]: r["best"] for k, r in rows.items() if k[0] == "reference"}
    rows = {k: r for k, r in rows.items() if k[0] != "reference"}
    variants = sorted({k[0] for k in rows}, key=lambda v: (v != OURS, v))
    score = {k: base.measure(r, known[k[1:]]) for k, r in rows.items()}

    print("CHECKS: runs, failed, stopped early without solving their problem")
    for v in variants:
        mine = {k: r for k, r in rows.items() if k[0] == v}
        failed = [k[1:] for k, r in mine.items() if "failed" in r]
        early = [
            k[1:]
            for k, r in mine.items()
            if r["used"] < BUDGET - 100 and not score[k][1] and "failed" not in r
        ]
        line = f"  {v:22s}{len(mine):5d}{len(failed):4d}{len(early):4d}"
        print(line, (failed + early)[:5])
    print("references beaten by a run by more than the tolerance, by problem:")
    for p in f.NAMES:
        mine = [k for k in refs if k[0] == p]
        if mine:
            beaten = sum(refs[k] > known[k] + f.tolerance(p, known[k]) for k in mine)
            print(f"  {p:18s}{beaten:3d} of {len(mine)}")

    def mean(v: str, names: tuple, n: int = 0) -> np.ndarray:
        found = [
            s
            for k, s in score.items()
            if k[0] == v and k[1] in names and n in {0, k[2]}
        ]
        return np.mean(found, axis=0) if found else np.full(2, np.nan)

    def line(label: str, rival: str) -> tuple:
        names = f.CLASSES[label]
        m, low, high, won, lost = base.compare(score, OURS, rival, names)
        text = (
            f"{rival:22s}area {m[0]:+6.1f} [{low[0]:+.1f}, {high[0]:+.1f}]"
            f"  solved {m[1]:+6.1f} [{low[1]:+.1f}, {high[1]:+.1f}]"
            f"  functions won {won}, lost {lost} of {len(names)}"
        )
        return low, high, won, text

    def best_version(rival: str, label: str) -> str:
        versions = [v for v in variants if v == rival or v.startswith(rival + "-")]
        return max(versions, key=lambda v: mean(v, f.CLASSES[label])[0])

    print(f"\nCLAIMS: {OURS} minus its rival, {base.LEVEL} % intervals")
    for claim, (label, rival) in CLAIMS.items():
        low, high, won, text = line(label, best_version(rival, label))
        print(f"  {claim} class {label}: {text}  {verdict(claim, low, high, won)}")
    print("\nWITHOUT VERDICT")
    for label in "ABC":
        for v in variants:
            if v != OURS and not (v == "exact" and label != "A"):
                print(f"  class {label}: {line(label, v)[-1]}")

    groups = {c: f.CLASSES[c] for c in "AB"} | f.GROUPS
    print("\nAREA / SOLVED (%) by group" + "".join(f"{g:>12s}" for g in groups))
    for v in variants:
        cells = [mean(v, names) for names in groups.values()]
        print(f"  {v:24s}" + "".join(f"{a:7.1f}/{s:4.0f}" for a, s in cells))
    print("\nAREA / SOLVED (%) by function and dimension")
    print(" " * 23 + "".join(f"{v[:11]:>12s}" for v in variants))
    for p in f.NAMES:
        for n in (10, 20):
            cells = [mean(v, (p,), n) for v in variants]
            text = "".join(f"{a:7.1f}/{s:4.0f}" for a, s in cells)
            print(f"  {p:18s}{n:3d}{text}")
    print("\nDIRECTIONS of the method: turned (%), structure found (%), their calls,")
    print("least cosine (mean, worst); share (%) of calls in regions, in full descents")
    for p in f.NAMES:
        r = [r for k, r in rows.items() if k[:2] == (OURS, p) and "number" in r]
        if r:
            w = [x["worst"] for x in r if "worst" in x] or [np.nan]
            used = sum(x["used"] for x in r) / 100
            print(
                f"  {p:18s}{100 * np.mean([x['turned'] for x in r]):6.0f}"
                f"{100 * np.mean([x['structure'] for x in r]):6.0f}"
                f"{np.mean([x['turning'] for x in r]):7.0f}"
                f"{np.mean(w):9.4f}{np.min(w):9.4f}"
                f"{sum(x['calls_regions'] for x in r) / used:7.0f}"
                f"{sum(x['calls_descents'] for x in r) / used:5.0f}"
            )
    print("\nSECONDS of a run (mean, longest); masters stopped by their limit")
    for v in variants:
        mine = [r for k, r in rows.items() if k[0] == v]
        t = [r["t"] for r in mine]
        stopped = sum(r.get("stopped", 0) for r in mine)
        masters = sum(r.get("masters", 0) for r in mine)
        print(f"  {v:22s}{np.mean(t):7.1f}{max(t):8.1f}{stopped:7d} of {masters}")


if __name__ == "__main__":
    main(sys.argv[1:])
