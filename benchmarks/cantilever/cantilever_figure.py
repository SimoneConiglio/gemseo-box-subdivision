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
r"""Draw the figure of the short cantilever of the paper, ``cantilever_ggp.png``.

Two steps:

``densities``
    run in the GGP environment, from the GGP repository: projects the best design
    of each method, read from ``benchmarks/shards/ggp-cantilever-mna``, on the
    mesh of the preset ``short_cantilever_mna`` and writes the element densities
    to a JSON file;
``plot``
    run in any environment with Matplotlib: draws the five designs and the best
    feasible compliance against the number of designs analysed.

    cd <GGP repository>
    python <this repository>/benchmarks/cantilever/cantilever_figure.py \
        densities --out densities.json
    python <this repository>/benchmarks/cantilever/cantilever_figure.py \
        plot --densities densities.json --out paper/figures/cantilever_ggp.png
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

SHARDS = Path(__file__).resolve().parents[1] / "shards" / "ggp-cantilever-mna"
"""The results of the runs of :mod:`ggp_study` and :mod:`classic_tunneling`."""

PRESET = "short_cantilever_mna"
"""The preset of the GGP package."""

PANELS = (
    ("mma", "MMA"),
    ("box_low", "box subdivision, ten intervals"),
    ("box_high", "box subdivision, two intervals"),
    ("multistart", "multistart"),
    ("tunneling", "classic tunneling"),
)
"""The designs drawn, by method, with their titles."""


def _best_design(method: str) -> np.ndarray:
    """Return the best design of a method."""
    if method == "tunneling":
        path = SHARDS / "tunneling" / "tunneling_summary.json"
    else:
        path = SHARDS / f"{method}.json"
    return np.array(json.loads(path.read_text(encoding="utf-8"))["x_best"])


def densities(out: Path) -> None:
    """Write the element densities of the best designs, in the GGP environment.

    Args:
        out: The JSON file to write.
    """
    import dolfin  # noqa: PLC0415

    sys.path.insert(0, str(Path("benchmarks").resolve()))
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import sc2d_box_subdivision as sc2d  # noqa: PLC0415
    from ggp_presets import select_preset  # noqa: PLC0415

    select_preset(sc2d, PRESET)
    spec = sc2d.load_spec()
    geometry, physics, x_initial, _ = sc2d.build_disciplines(spec)
    space = next(
        value
        for value in vars(physics).values()
        if hasattr(value, "mesh") and callable(value.mesh)
    )
    mesh = space.mesh()
    result = {
        "mid": [cell.midpoint().array()[:2].tolist() for cell in dolfin.cells(mesh)]
    }
    designs = {"initial": x_initial} | {m: _best_design(m) for m, _ in PANELS}
    for name, x in designs.items():
        output = geometry.execute({"x_vars": x})
        result[name] = np.asarray(output["rho_V"]).tolist()
    out.write_text(json.dumps(result), encoding="utf-8")


def plot(densities_file: Path, out: Path) -> None:
    """Draw the figure.

    Args:
        densities_file: The file written by :func:`densities`.
        out: The image to write.
    """
    import matplotlib as mpl  # noqa: PLC0415

    mpl.use("Agg")
    import matplotlib.pyplot as plt  # noqa: PLC0415

    data = json.loads(densities_file.read_text(encoding="utf-8"))
    middle = np.array(data["mid"])
    nx, ny = 60, 30
    ix = np.clip(middle[:, 0].astype(int), 0, nx - 1)
    iy = np.clip(middle[:, 1].astype(int), 0, ny - 1)
    events = SHARDS / "tunneling" / "tunneling_events.jsonl"
    summary = json.loads(
        (SHARDS / "tunneling" / "tunneling_summary.json").read_text(encoding="utf-8")
    )
    runs = {
        m: json.loads((SHARDS / f"{m}.json").read_text(encoding="utf-8"))
        for m in ("mma", "multistart", "box_low", "box_high")
    }
    compliance = {m: run["compliance"] for m, run in runs.items()}
    compliance["tunneling"] = summary["compliance"]

    figure = plt.figure(figsize=(7.2, 5.6))
    grid = figure.add_gridspec(3, 6, height_ratios=[1, 1, 1.3], hspace=0.45, wspace=0.1)
    slots = (grid[0, 0:2], grid[0, 2:4], grid[0, 4:6], grid[1, 1:3], grid[1, 3:5])
    for slot, (method, title) in zip(slots, PANELS, strict=False):
        image = np.zeros((ny, nx))
        image[iy, ix] = np.clip(data[method], 0, 1)
        axes = figure.add_subplot(slot)
        axes.imshow(
            1 - image,
            cmap="gray",
            origin="lower",
            vmin=0,
            vmax=1,
            extent=(0, nx, 0, ny),
        )
        axes.set_title(f"{title}\n$C = {compliance[method]:.2f}$", fontsize=8)
        axes.set_xticks([])
        axes.set_yticks([])

    axes = figure.add_subplot(grid[2, :])
    styles = {
        "mma": ("MMA", "C0"),
        "multistart": ("multistart, 58 starts", "C1"),
        "box_low": ("box subdivision, ten intervals", "C3"),
    }
    for method, (label, color) in styles.items():
        best = np.expm1(np.array(runs[method]["best"]))
        axes.plot(np.arange(1, best.size + 1), best, color=color, label=label, lw=1.3)

    minima = [
        (event["designs"], event["compliance"])
        for event in map(json.loads, events.read_text(encoding="utf-8").splitlines())
        if event.get("event") == "minimum" and event.get("feasible", True)
    ]
    xs, ys, best = [], [], np.inf
    for designs, value in sorted(minima):
        best = min(best, value)
        xs.append(designs)
        ys.append(best)
    xs.append(56000)
    ys.append(best)
    axes.step(
        xs, ys, where="post", color="C4", lw=1.3, label="classic tunneling (minima)"
    )
    axes.plot(
        [],
        [],
        color="C2",
        ls="--",
        label="box subdivision, two intervals ($C > 97$, off scale)",
    )
    axes.set_xscale("log")
    axes.set_ylim(82, 85.5)
    axes.set_xlim(300, 60000)
    axes.set_xlabel("designs analysed", fontsize=8)
    axes.set_ylabel("best feasible $C$", fontsize=8)
    axes.tick_params(labelsize=7)
    axes.legend(fontsize=7, loc="upper right")
    axes.grid(alpha=0.3)
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=200, bbox_inches="tight")


def main() -> None:
    """Run a step from the command line."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("step", choices=("densities", "plot"))
    parser.add_argument("--densities", type=Path, default=Path("densities.json"))
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.step == "densities":
        densities(args.out or args.densities)
    else:
        plot(args.densities, args.out or Path("paper/figures/cantilever_ggp.png"))


if __name__ == "__main__":
    main()
