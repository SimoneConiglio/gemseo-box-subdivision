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
r"""Draw the figure of the short cantilever of the paper, ``cantilever_ggp.pdf``.

Two steps:

``densities``
    run in the GGP environment, from the GGP repository: projects the best design
    of each method, read from ``benchmarks/shards/ggp-cantilever-mna`` and
    ``benchmarks/shards/surrogate/cantilever``, on the mesh of the preset
    ``short_cantilever_mna`` and writes the element densities to a JSON file;
``plot``
    run in any environment with Matplotlib: draws the six designs and the best
    feasible compliance against the number of designs analysed.

    cd <GGP repository>
    python <this repository>/benchmarks/cantilever/cantilever_figure.py \
        densities --out densities.json
    python <this repository>/benchmarks/cantilever/cantilever_figure.py \
        plot --densities densities.json --out paper/figures/cantilever_ggp.pdf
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

SURROGATE = SHARDS.parent / "surrogate" / "cantilever"
"""The results of the runs of :mod:`surrogate_study`."""

PANELS = (
    ("mma", "MMA"),
    ("multistart", "multistart"),
    ("tunneling", "classic tunneling"),
    ("surrogate_450", "surrogate, ten intervals"),
    ("box_low", "outer approx., ten intervals"),
    ("box_high", "outer approx., two intervals"),
)
"""The designs drawn, by method, with their titles."""


def _path(method: str) -> Path:
    """Return the file of the results of a method."""
    if method == "tunneling":
        return SHARDS / "tunneling" / "tunneling_summary.json"
    directory = SURROGATE if method.startswith(("surrogate", "random")) else SHARDS
    return directory / f"{method}.json"


def _read(method: str) -> dict:
    """Return the results of a method."""
    return json.loads(_path(method).read_text(encoding="utf-8"))


def _best_design(method: str) -> np.ndarray:
    """Return the best design of a method."""
    return np.array(_read(method)["x_best"])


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
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    from benchmarks import figure_style as style  # noqa: PLC0415, I001
    import matplotlib.pyplot as plt  # noqa: PLC0415

    data = json.loads(densities_file.read_text(encoding="utf-8"))
    middle = np.array(data["mid"])
    nx, ny = 60, 30
    ix = np.clip(middle[:, 0].astype(int), 0, nx - 1)
    iy = np.clip(middle[:, 1].astype(int), 0, ny - 1)

    figure = plt.figure(figsize=(style.WIDTH, 5.4), layout="constrained")
    grid = figure.add_gridspec(3, 3, height_ratios=[1, 1, 2])
    for k, (method, title) in enumerate(PANELS):
        image = np.zeros((ny, nx))
        image[iy, ix] = np.clip(data[method], 0, 1)
        axes = figure.add_subplot(grid[k // 3, k % 3])
        axes.imshow(
            1 - image,
            cmap="gray",
            origin="lower",
            vmin=0,
            vmax=1,
            extent=(0, nx, 0, ny),
        )
        axes.set_title(f"{title}\n$C = {_read(method)['compliance']:.2f}$")
        axes.set_xticks([])
        axes.set_yticks([])

    axes = figure.add_subplot(grid[2, :])
    curves = (
        ("random_450_1", "random boxes, ten intervals (two runs)", style.GRAY, "-"),
        ("random_450_2", None, style.GRAY, "-"),
        ("multistart", "multistart", style.GREEN, "-"),
        ("tunneling", "classic tunneling (minima)", style.YELLOW, "-"),
        ("mma", "MMA", "black", "--"),
        ("box_low", "outer approximation, ten intervals", style.RED, "-"),
        ("surrogate_450", "surrogate, ten intervals", style.BLUE, "-"),
    )
    for method, label, color, line in curves:
        if method == "tunneling":
            events = SHARDS / "tunneling" / "tunneling_events.jsonl"
            minima = sorted(
                (event["designs"], event["compliance"])
                for event in map(
                    json.loads, events.read_text(encoding="utf-8").splitlines()
                )
                if event.get("event") == "minimum" and event.get("feasible", True)
            )
            x, values = map(np.array, zip(*minima, strict=True))
            best = np.minimum.accumulate(values)
        else:
            best = np.expm1(np.array(_read(method)["best"]))
            x = np.arange(1, best.size + 1)
        if method != "mma":  # the best design is kept until the end of the budget
            x, best = np.append(x, 56000), np.append(best, best[-1])
        # The points at which the best compliance changes are enough.
        kept = np.r_[True, np.diff(best) != 0]
        kept[-1] = True
        axes.step(x[kept], best[kept], where="post", color=color, ls=line, label=label)
    axes.set_xscale("log")
    axes.set_ylim(81, 85.5)
    axes.set_xlim(300, 60000)
    axes.set_xlabel("designs evaluated")
    axes.set_ylabel("best feasible compliance $C$")
    axes.spines[["top", "right"]].set_visible(False)
    handles, labels = axes.get_legend_handles_labels()
    order = [5, 4, 0, 3, 1, 2]
    figure.legend(
        [handles[i] for i in order],
        [labels[i] for i in order],
        loc="outside lower center",
        ncols=2,
    )
    style.save(figure, out)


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
        plot(args.densities, args.out or Path("paper/figures/cantilever_ggp.pdf"))


if __name__ == "__main__":
    main()
