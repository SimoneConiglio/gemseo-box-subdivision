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
"""Render a short square video of the method, for social networks.

The video lasts between two and three minutes and is drawn with the helpers of
``docs/video.py``, whose docstring says how to install Manim and the voice. The
narration is read aloud and shown as captions, since the networks play videos
without sound:

```shell
VIDEO_VOICE_DIR=path/to/kokoro manim -qh docs/video_short.py \\
    $(python -c "import sys; sys.path.insert(0, 'docs'); \\
    import video_short; print(' '.join(video_short.SCENES))")
```

The scenes are joined with ``ffmpeg -f concat``, in the order of ``SCENES``.
"""

# The text on screen is mathematical, with Greek letters and signs.
# ruff: noqa: RUF001

from __future__ import annotations

import sys
from itertools import starmap
from pathlib import Path

import numpy as np
from manim import BLUE
from manim import BLUE_B
from manim import DOWN
from manim import GREY_A
from manim import GREY_B
from manim import LEFT
from manim import UP
from manim import WHITE
from manim import YELLOW
from manim import Arrow
from manim import Axes
from manim import Create
from manim import DashedLine
from manim import Dot
from manim import FadeIn
from manim import FadeOut
from manim import GrowArrow
from manim import ImageMobject
from manim import Indicate
from manim import LaggedStart
from manim import MoveAlongPath
from manim import Star
from manim import Transform
from manim import ValueTracker
from manim import VGroup
from manim import VMobject
from manim import Write
from manim import always_redraw
from manim import config
from manim import rate_functions

sys.path.insert(0, str(Path(__file__).parent))

from video import ACCENT  # noqa: E402
from video import BAD  # noqa: E402
from video import GOOD  # noqa: E402
from video import HI  # noqa: E402
from video import LO  # noqa: E402
from video import SCORECARD  # noqa: E402
from video import SOLVED  # noqa: E402
from video import Captioned  # noqa: E402
from video import CutChart  # noqa: E402
from video import Landscape  # noqa: E402
from video import Toy  # noqa: E402
from video import cantilever_frames  # noqa: E402
from video import descent  # noqa: E402
from video import one_hot  # noqa: E402
from video import rastrigin  # noqa: E402
from video import rastrigin_1d  # noqa: E402
from video import rastrigin_1d_prime  # noqa: E402
from video import record_run  # noqa: E402
from video import styblinski_1d  # noqa: E402
from video import text  # noqa: E402

# The frame is square, eight units wide, and as many pixels wide as it is high.
config.pixel_width = config.pixel_height
config.frame_width = config.frame_height = 8.0

WIDTH = 7.4
"""The width of the content of the square frame."""


class Short(Captioned):
    """A square scene whose sentences are read aloud and shown as captions."""

    def line(self, message):
        """Start a sentence once the previous one ends, and caption it.

        The figures that follow appear as the sentence starts. Without a voice,
        the caption stays as long as it takes to read it.
        """
        if not self.narrate(message):
            self.hush()
            self.voice_end = self.renderer.time + 0.07 * len(message)
        words, lines = message.split(), [""]
        for word in words:
            if len(lines[-1]) + len(word) > 40:
                lines.append("")
            lines[-1] = (lines[-1] + " " + word).strip()
        caption = text("\n".join(lines), 26, GREY_A, line_spacing=0.8)
        if caption.width > WIDTH:
            caption.scale_to_fit_width(WIDTH)
        caption.to_edge(DOWN, buff=0.3)
        if self.caption is not None:
            self.remove(self.caption)
        self.add(caption)
        self.caption = caption

    def end(self):
        """Wait for the last sentence, then clear the frame."""
        self.hush()
        self.clear_all()


class L1Hook(Short):
    def construct(self):
        last = cantilever_frames()[-1]
        crop = ImageMobject(np.asarray(last.crop((440, 20, 880, 368))))
        crop.scale_to_fit_width(WIDTH).move_to(0.7 * UP)
        scale = WIDTH / 440

        def at(x, y):
            # A pixel of the cropped frame, in the coordinates of the scene.
            return crop.get_center() + np.array([
                (x - 220) * scale,
                (174 - y) * scale,
                0,
            ])

        self.line(
            "A computer designed this bracket: eighteen bars, as stiff as possible "
            "for a fixed amount of material."
        )
        self.play(FadeIn(crop), run_time=1.5)
        blue = Arrow(at(150, 330) + 0.3 * LEFT, at(150, 276), buff=0.05, color=BLUE_B)
        blue_label = text("84.0", 28, BLUE_B).next_to(blue.get_start(), DOWN, buff=0.05)
        orange = Arrow(at(415, 250), at(415, 292), buff=0.05, color=ACCENT)
        orange_label = text("82.1", 28, ACCENT).next_to(
            orange.get_start(), UP, buff=0.05
        )
        self.line(
            "Below, in blue, a standard gradient-based optimizer stops at a compliance "
            "of eighty-four."
        )
        self.play(GrowArrow(blue), FadeIn(blue_label))
        self.line(
            "In orange, box subdivision keeps going, down to eighty-two point one. Here "
            "is the idea, in two minutes."
        )
        self.play(GrowArrow(orange), FadeIn(orange_label))
        self.end()


class L2Start(Short):
    def construct(self):
        ax = Axes(
            x_range=[LO, HI, 1],
            y_range=[0, 50, 10],
            x_length=WIDTH,
            y_length=4.2,
            axis_config={"include_tip": False, "color": GREY_B},
            x_axis_config={"include_ticks": False},
        ).move_to(0.6 * UP)
        graph = ax.plot(
            rastrigin_1d, x_range=[LO, HI, 0.005], color=BLUE, stroke_width=4
        )

        def roll(x0, color=YELLOW, run_time=1.6):
            xs = descent(rastrigin_1d_prime, x0)
            path = VMobject().set_points_smoothly([
                ax.c2p(x, rastrigin_1d(x)) for x in xs[::5]
            ])
            dot = Dot(ax.c2p(x0, rastrigin_1d(x0)), color=color, radius=0.09)
            self.play(FadeIn(dot, scale=0.5), run_time=0.3)
            self.play(
                MoveAlongPath(dot, path),
                run_time=run_time,
                rate_func=rate_functions.ease_out_cubic,
            )

        self.line(
            "A gradient-based solver is like a ball: it rolls to the bottom of the "
            "valley it starts in."
        )
        self.play(Create(ax), Create(graph), run_time=1.5)
        roll(3.35)
        self.line(
            "Start it elsewhere, and it settles elsewhere. The hard part is not going "
            "downhill: it is choosing where to start."
        )
        for x0 in (-2.6, 1.65, 4.4):
            roll(x0, GREY_A, 0.9)
        star = Star(color=GOOD, fill_opacity=1, outer_radius=0.16).move_to(ax.c2p(0, 0))
        self.play(FadeIn(star, scale=2))
        self.end()


class L3Boxes(Short):
    def construct(self):
        ax = Axes(
            x_range=[-4.9, 5.1, 1],
            y_range=[-80, 100, 20],
            x_length=WIDTH,
            y_length=3.0,
            axis_config={"include_tip": False, "color": GREY_B},
            x_axis_config={"include_ticks": False},
            y_axis_config={"include_ticks": False},
        ).move_to(1.9 * UP)
        xs = np.linspace(-4.9, 5.1, 400)
        visible = xs[styblinski_1d(xs) <= 100]
        graph = VMobject(color=BLUE, stroke_width=4).set_points_as_corners(
            list(starmap(ax.c2p, zip(visible, styblinski_1d(visible), strict=True)))
        )
        walls = VGroup(*[
            DashedLine(ax.c2p(x, -80), ax.c2p(x, 100), color=GREY_B, stroke_width=2)
            for x in np.arange(-3.9, 5.1, 1.0)
        ])
        self.play(Create(ax), Create(graph))
        self.line(
            "So cut the design space into boxes, and let the solver run inside one box "
            "at a time."
        )
        self.play(LaggedStart(*[Create(w) for w in walls], lag_ratio=0.1))
        switches = one_hot(10, 7, size=0.5).move_to(0.2 * DOWN)
        self.line(
            "Choosing where to start becomes choosing a box: one row of switches per "
            "variable, with exactly one switched on."
        )
        self.play(FadeIn(switches))
        count = VGroup(
            text("5 variables × 10 intervals", 30),
            text("100 000 boxes, but only 50 switches", 30, ACCENT),
        ).arrange(DOWN, buff=0.2)
        count.move_to(1.3 * DOWN)
        self.line(
            "Five variables with ten intervals each make a hundred thousand boxes, but "
            "only fifty switches."
        )
        self.play(FadeIn(count[0]))
        self.play(FadeIn(count[1]))
        self.end()


def small_chart(toy):
    """Return the chart of the cuts of the toy, scaled to the square frame."""
    chart = CutChart(toy)
    VGroup(chart.ax, chart.labels, chart.titles, chart.zero).scale_to_fit_width(
        WIDTH
    ).move_to(0.7 * UP)
    return chart


class L4Cuts(Short):
    def construct(self):
        toy = Toy()
        chart = small_chart(toy)
        self.play(
            Create(chart.ax),
            FadeIn(chart.labels),
            FadeIn(chart.titles),
            Create(chart.zero),
        )
        solved = [5]
        self.line(
            "Each local solve returns a value, and, through its multipliers, a slope."
        )
        self.play(Create(chart.value(5, YELLOW)))
        self.line("Together they draw a cut: a guess at what every other box is worth.")
        self.play(Create(chart.cut(5)), run_time=1.5)
        markers = chart.bound_markers(solved)
        self.line(
            "A mixed-integer master problem reads the bounds that the cuts give, and "
            "picks the most promising box."
        )
        self.play(*[FadeIn(m) for m in markers.values()])
        self.play(Indicate(markers[toy.next_box(solved)], color=ACCENT, scale_factor=2))
        self.line(
            "Each solve adds a cut and raises the bounds, until no box can beat the "
            "best one found."
        )
        while (k := toy.next_box(solved)) is not None:
            self.play(Indicate(markers[k], color=ACCENT, scale_factor=2), run_time=0.6)
            solved.append(k)
            self.play(
                Create(chart.value(k, YELLOW)),
                Create(chart.cut(k)),
                FadeOut(markers.pop(k)),
                run_time=0.9,
            )
            self.play(
                *[
                    m.animate.move_to(chart.bound_point(solved, j))
                    for j, m in markers.items()
                ],
                run_time=0.6,
            )
        best = min(toy.u[i] for i in solved)
        self.play(
            Create(
                DashedLine(
                    chart.ax.c2p(0.5, best), chart.ax.c2p(10.5, best), color=GOOD
                )
            )
        )
        self.end()


class L5Margin(Short):
    def construct(self):
        toy = Toy()
        chart = small_chart(toy)
        solved = [5, 9, 8, 7]
        kappa = ValueTracker(0.0)
        cuts = always_redraw(
            lambda: VGroup(*[chart.cut(i, kappa.get_value()) for i in solved])
        )
        markers = always_redraw(lambda: chart.bounds(solved, kappa.get_value()))
        values = VGroup(*[chart.value(k, YELLOW) for k in solved])
        self.add(
            chart.ax, chart.labels, chart.titles, chart.zero, values, cuts, markers
        )
        truth = chart.value(1, BAD, width=7)
        self.line(
            "But on a bumpy landscape, cuts lie: the best box, here box two, was ruled "
            "out without ever being solved."
        )
        self.play(FadeIn(truth), Indicate(truth, color=BAD))
        self.line(
            "So the cuts are lowered by a safety margin, and rather than tuning it, "
            "each parallel probe takes a different one, from trusting to skeptical."
        )
        self.play(kappa.animate.set_value(60), run_time=3)
        self.line(
            "With the margin, the master keeps going, and reaches the valley of the "
            "global minimum."
        )
        while (k := toy.next_box(solved, 60)) is not None:
            solved.append(k)
            self.play(Create(chart.value(k, YELLOW)), run_time=0.7)
        self.play(
            FadeIn(text("found: −39.17", 30, GOOD).move_to(chart.ax.c2p(6.5, 45)))
        )
        self.end()


class L6Run(Short):
    def construct(self):
        from gemseo_box_subdivision.settings import N_PARALLEL_POINTS

        solves = record_run()
        rounds = [
            solves[k : k + N_PARALLEL_POINTS]
            for k in range(0, len(solves), N_PARALLEL_POINTS)
        ]
        land = Landscape(rastrigin, side=5.2, center=1.05 * UP)
        self.line(
            "Here is a real run on two-dimensional Rastrigin: a hundred boxes, and four "
            "boxes proposed at once in each round, to be solved in parallel."
        )
        self.play(FadeIn(land.image), Create(land.frame), Create(land.grid(10)))
        n_box, best = ValueTracker(0), ValueTracker(np.nan)
        self.add(
            always_redraw(
                lambda: text(
                    f"boxes solved: {int(n_box.get_value())} / 100     best: "
                    + (
                        "—" if np.isnan(best.get_value()) else f"{best.get_value():.2f}"
                    ),
                    26,
                ).next_to(land.frame, DOWN, buff=0.2)
            )
        )
        star, best_value = None, np.inf
        for r, group in enumerate(rounds):
            outlines = VGroup(*[
                land.box(*s["box"], stroke_color=ACCENT, stroke_width=4) for s in group
            ])
            self.play(Create(outlines), run_time=0.5)
            for s in group:
                local = s["points"][int(np.argmin(s["values"]))]
                self.add(Dot(land.p(*local), radius=0.04, color=SOLVED))
                if s["best"] < best_value - 1e-9:
                    best_value = s["best"]
                    new_star = Star(
                        color=GOOD, fill_opacity=1, outer_radius=0.14
                    ).move_to(land.p(*local))
                    if star is None:
                        star = new_star
                        self.add(star)
                    else:
                        self.play(Transform(star, new_star), run_time=0.3)
            n_box.set_value(n_box.get_value() + len(group))
            best.set_value(best_value)
            if r == 5:
                self.line(
                    "In round five, a probe lands on the global minimum, after five "
                    "hundred and fourteen evaluations."
                )
            self.play(
                *[
                    o.animate.set_stroke(width=0).set_fill(SOLVED, 0.45)
                    for o in outlines
                ],
                run_time=0.4,
            )
        self.line(
            "The run stops when the cuts rule out every box left: forty-seven boxes "
            "out of a hundred."
        )
        self.end()


class L7Results(Short):
    def construct(self):
        title = text("five variables, 2500 evaluations", 30).to_edge(UP, buff=0.4)
        header = ["", "box\nsubdivision", "multi-\nstart", "CMA-ES", "DIRECT"]
        colors = [WHITE, ACCENT, BLUE_B, GOOD, ACCENT]
        cells = [[text(h, 20, c) for h, c in zip(header, colors, strict=True)]]
        for name, row in SCORECARD[:3]:
            cells.append([
                text(name.replace("-", "-\n"), 20),
                *[text(v.replace(" · ", "\n"), 22, GREY_A) for v in row],
            ])
        table = VGroup(*list(starmap(VGroup, cells)))
        for r, row in enumerate(table):
            for c, cell in enumerate(row):
                cell.move_to(np.array([-2.9 + 1.5 * c, 2.6 - 0.85 * r, 0]))
                if r and c and not cell.text.startswith("0/"):
                    cell.set_color(GOOD)
        self.line(
            "Against established methods with the same budget, from twenty starting "
            "points each:"
        )
        self.play(FadeIn(title), FadeIn(table[0]))
        self.line(
            "on Styblinski-Tang, it reaches the optimum every time, with fewer "
            "evaluations than multistart and DIRECT."
        )
        self.play(FadeIn(table[1]))
        self.line(
            "On Rastrigin, it is the only one to reach it, eleven times out of twenty."
        )
        self.play(FadeIn(table[2]))
        self.line(
            "On Ackley, where the grid does not separate the valleys, CMA-ES does "
            "much better."
        )
        self.play(FadeIn(table[3]))
        bracket = VGroup(
            text("bracket, 56 000 designs each", 26),
            text("box subdivision  82.1", 28, ACCENT),
            text("multistart of MMA  82.4", 28, BLUE_B),
        ).arrange(DOWN, buff=0.15)
        bracket.move_to(0.95 * DOWN)
        self.line(
            "On the bracket, with fifty-six thousand designs each: eighty-two point one, "
            "against eighty-two point four for a multistart."
        )
        self.play(FadeIn(bracket))
        self.end()


class L8Closing(Short):
    def construct(self):
        title = text("Box subdivision", 54).move_to(1.8 * UP)
        plugin = text("an open-source GEMSEO plugin", 30, GREY_B).next_to(
            title, DOWN, buff=0.3
        )
        install = text("pip install gemseo-box-subdivision", 26, ACCENT).move_to(
            0.2 * DOWN
        )
        repo = text("github.com/SimoneConiglio/gemseo-box-subdivision", 22, GREY_A)
        repo.next_to(install, DOWN, buff=0.35)
        self.line(
            "Box subdivision turns where to start into which box, and lets each local "
            "solve vote on where to look next."
        )
        self.play(Write(title), FadeIn(plugin))
        self.line(
            "It is an open-source GEMSEO plugin. The code and the full video are linked "
            "in the comments."
        )
        self.play(FadeIn(install), FadeIn(repo))
        self.hush()
        self.wait(1.5)
        self.play(*[FadeOut(m) for m in self.mobjects])


SCENES = [
    "L1Hook",
    "L2Start",
    "L3Boxes",
    "L4Cuts",
    "L5Margin",
    "L6Run",
    "L7Results",
    "L8Closing",
]
"""The scenes of the video, in order."""
