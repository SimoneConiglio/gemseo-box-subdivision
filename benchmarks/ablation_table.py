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
"""Write the table of the ablations of the master problem for the paper.

The rows in two and five dimensions come from ``docs/_static/review.json``, and
those in ten and twenty dimensions, with ten intervals per variable, from
``docs/_static/ablations_density_10.json``, so that the configuration has ten
intervals per variable in every dimension. The table is written to
``paper/tables/ablations.tex``.

```shell
python -m benchmarks.ablation_table
```
"""

from __future__ import annotations

import json
from pathlib import Path

from benchmarks.statistics import SIGNIFICANCE

STATIC = Path(__file__).parents[1] / "docs" / "_static"
"""The directory of the summaries."""

OUTPUT = Path(__file__).parents[1] / "paper" / "tables" / "ablations.tex"
"""The file of the table."""

PROBLEMS = ("rastrigin", "ackley", "styblinski_tang", "griewank")
"""The problems, in the order of the columns."""

LABELS = {
    "random_box": "random box in the trust region",
    "zero_slopes": "slopes set to zero",
    "random_slopes": "random slopes",
}
"""The label of each ablation."""


def _interval(difference: float, low: float, high: float) -> str:
    """Return a difference and its interval, with three decimals where borderline.

    An interval is borderline when one of its bounds rounds to zero with two
    decimals, so that the side of zero on which it lies would not be shown.
    """
    digits = 3 if min(abs(low), abs(high)) < 0.005 else 2  # noqa: PLR2004
    return f"${difference:+.{digits}f}$ [${low:+.{digits}f}$, ${high:+.{digits}f}$]"


def _gap(value: float) -> str:
    """Return a median gap with a precision suited to its magnitude."""
    if abs(value) < 0.0005:  # noqa: PLR2004
        return "0"
    if abs(value) < 0.1:
        return f"{value:.3f}"
    if abs(value) < 10:
        return f"{value:.2f}"
    return f"{value:.1f}"


def _rows(dimension: int, summary: dict, short: str) -> list[str]:
    """Return the rows of one dimension.

    Args:
        dimension: The number of design variables.
        summary: The tests and areas of the ablations against the configuration.
        short: The prefix of the names of the ablations in the summary.

    Returns:
        The rows of the table.
    """
    tests = {(t["baseline"], t["problem"]): t for t in summary["tests"]}
    areas = {a["baseline"]: a for a in summary["areas"]}
    first = next(iter(areas.values()))
    reference = [tests[f"{short}random_box", p] for p in PROBLEMS]
    rows = [
        f"{dimension} & configuration & {first['area_method']:.2f} & reference & "
        + ", ".join(str(t["reached"][0]) for t in reference)
        + " & "
        + ", ".join(_gap(t["median_gap"][0]) for t in reference)
        + r" \\"
    ]
    for name, label in LABELS.items():
        area = areas[f"{short}{name}"]
        difference = -area["difference"]
        low, high = sorted(-c for c in area["ci95"])
        cells = [tests[f"{short}{name}", p] for p in PROBLEMS]
        gaps = ", ".join(
            _gap(t["median_gap"][1])
            + ("$^\\ast$" if t["p_gap_holm"] < SIGNIFICANCE else "")
            for t in cells
        )
        rows.append(
            f"{dimension} & {label} & {area['area_baseline']:.2f} & "
            f"{_interval(difference, low, high)} & "
            + ", ".join(str(t["reached"][1]) for t in cells)
            + f" & {gaps}"
            + r" \\"
        )
    return rows


def main() -> None:
    """Write the table."""
    review = json.loads((STATIC / "review.json").read_text(encoding="utf-8"))
    dense = json.loads(
        (STATIC / "ablations_density_10.json").read_text(encoding="utf-8")
    )["dimensions"]
    blocks = [_rows(d, review[str(d)], "") for d in (2, 5)]
    blocks += [_rows(d, dense[str(d)], "density_10_") for d in (10, 20)]
    body = "\n    \\midrule\n".join("\n".join(f"    {r}" for r in b) for b in blocks)
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.write_text(
        "\\begin{tabular}{llrlcc}\n    \\toprule\n"
        "    $n$ & method & area & difference & reached (R, A, S, G)"
        " & median distance (R, A, S, G) \\\\\n    \\midrule\n"
        f"{body}\n    \\bottomrule\n  \\end{{tabular}}\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
