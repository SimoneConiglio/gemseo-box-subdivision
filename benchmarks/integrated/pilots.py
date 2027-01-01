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
"""The same algorithm with other pilots, the parts that choose the boxes.

Common to every pilot: ten intervals, one cover of the intervals as initial boxes, six points
of SLSQP in a box, and the descents without bounds of the fitted outer approximation, due after
four new boxes that do not improve the best value. The budget is 2500 calls. Only the next box
comes from the pilot, which receives the values of all the boxes solved, those improved by a
descent included.

Pilots: ``fitted`` (the cuts of the study script, as a control of this frame against the
package), ``classic`` (cuts with the post-optimal sensitivities and the Hamming correction),
``gpseq`` (the surrogate master), ``near`` (a random box within two changes of the best one)
and the solvers of ``benchmarks/master_solvers.py``: ``uniform``, ``nomad``, ``rbfopt``,
``casmopolitan``, ``smac``, ``cmawm``, ``smtint``, ``smtgower``, ``smtehh``.
"""

from __future__ import annotations

import contextlib

import numpy as np

from benchmarks import master_solvers as ms
from benchmarks import surrogate_master as sm
from benchmarks.integrated import algorithm as frame

INFINITE = float("inf")
SMOOTHERS = ((INFINITE, 0.1, 1.0), ("cv", 0, 0), (0.15, 1e-2, 1.0), (0.05, 1e-2, 1.0))
BATCH = 4


class Spent(Exception):  # noqa: N818
    """The budget is spent; unlike ``Stop``, a pilot may catch it as an ordinary error.

    NOMAD crashes at the end of a run on an exception its interface does not catch.
    """


class Boxes(ms.Boxes):
    """The boxes seen by a pilot; the descents take place between its proposals."""

    def __init__(self, search: frame.Search, seed: int) -> None:  # noqa: D107
        super().__init__(self._solve, search.n, search.m, seed)
        self.search, self.new, self.reference = search, 0, search.p.best
        self.synchronize()

    def synchronize(self) -> None:
        """Give the pilot the boxes of the design and those reached by descents."""
        for z, value in zip(self.search.Z, self.search.F, strict=True):
            key = z.astype(np.int64).tobytes()
            if key not in self.values:
                self.order.append(z.astype(np.int64))
            self.values[key] = value

    def _solve(self, z: np.ndarray) -> float:
        try:
            return self._solve_and_descend(z)
        except frame.Stop as error:
            raise Spent from error

    def _solve_and_descend(self, z: np.ndarray) -> float:
        value = self.search.box(z)
        self.new += 1
        if self.new == BATCH:
            self.new, search, best = 0, self.search, self.search.p.best
            if best < self.reference - 1e-9 * abs(self.reference):
                search.won[1] += 1
            if best >= self.reference - 1e-6 * abs(self.reference):
                while self._descend():
                    pass
            self.reference = search.p.best
            self.synchronize()
        return value

    def _descend(self) -> bool:
        """Run the descent due, if any, by the rule of the fitted cuts."""
        s = self.search
        y, points = np.array(s.F), np.array(s.X)
        best = int(y.argmin())
        for i in np.argsort(y, kind="stable"):
            if s.Z[i].tobytes() in s.rel:
                continue
            if i != best:
                distance = np.linalg.norm(points - points[i], axis=1)
                near = (y < y[i]) & (distance < s.dist * np.sqrt(s.n))
                if not s.held(i) or near.any():
                    continue
                if s.spent >= s.won[0] / sum(s.won) * s.p.c:
                    return False
            s.release(i)
            return True
        return False


def near(boxes: Boxes, seed: int, attempt: int) -> None:  # noqa: ARG001
    """Draw boxes within two changes of the best one."""
    while True:
        z = boxes.best.copy()
        j = boxes.rng.choice(boxes.n, boxes.rng.integers(1, 3), replace=False)
        z[j] = boxes.rng.integers(0, boxes.m, j.size)
        boxes(z)


def classic(boxes: Boxes, seed: int, attempt: int) -> None:  # noqa: ARG001
    """Minimize the cuts of the boxes, within two changes of the best one."""
    s, k = boxes.search, 0
    while True:
        a, y = np.array(s.Z), np.array(s.F)
        slopes = np.array([g if g is not None else np.zeros(s.n) for g in s.GR]) / s.m
        offsets = y - (slopes * a).sum(1)
        far = (a[:, None] != a[None]).sum(2)
        gap = offsets[:, None] + slopes @ a.T - y[None]
        correction = np.where(far > 0, gap / np.maximum(far, 1), 0).max(1).clip(0)
        correction += (np.median(y) - y.min()) / 2 * (k % BATCH) / 3
        c = sm.neighbours(boxes.best, s.m, 2)
        c = c[[z.astype(np.int64).tobytes() not in boxes.values for z in c]]
        if len(c):
            eta = offsets[:, None] + slopes @ c.T
            eta -= correction[:, None] * (a[:, None] != c[None]).sum(2)
            boxes(c[int(eta.max(0).argmin())])
        else:
            boxes(boxes.unsolved())
        k += 1


class Centred(frame.Search):
    """The fitted cuts, every sub-problem starting from the centre of its box."""

    def box(self, z: np.ndarray, start: np.ndarray | None = None) -> float:  # noqa: ARG002
        """Solve a box from its centre."""
        return super().box(z)


class Started(frame.Search):
    """Sub-problems starting where the global spline is the lowest in the box.

    The boxes of the initial cover start from their centre, as for the fitted cuts.
    """

    guided = False

    def box(self, z: np.ndarray, start: np.ndarray | None = None) -> float:
        """Solve a box from the best predicted position."""
        if start is None and self.guided:
            cuts, rows = self.cuts, np.arange(self.n)
            cuts.phi = frame.Phi()
            values = cuts.fit(None, *SMOOTHERS[0]) @ cuts.BT.T
            k = values.reshape(self.n, self.m, -1)[rows, z].argmin(1)
            start = (z * (cuts.G // self.m) + k + 0.5) / cuts.G
        return super().box(z, start)


VARIANTS = {
    # One value per box, as the other pilots: the model of the boxes alone.
    "fitted-boxes": {"hs": (("cv", 0, 0),)},
    # Every value computed, no gradient in the models.
    "fitted-values": {
        "hs": tuple(h if h[0] == "cv" else (*h[:2], 0.0) for h in SMOOTHERS)
    },
    "fitted-m5": {"m": 5},
    "fitted-m7": {"m": 7},
    "fitted-m14": {"m": 14},
    "fitted-m20": {"m": 20},
}
"""The variants of ``PROTOCOL4.md`` which change a setting only."""

CLASSES = {
    "fitted-centre": Centred,
    "gpseq-start": Started,
    "uniform-start": Started,
}
"""The variants of ``PROTOCOL4.md`` which change the start of the sub-problems."""


def run(pilot: str, problem: frame.Problem, seed: int) -> dict:
    """Spend the budget and return the number of boxes and of descents."""
    n = problem.n
    settings = {"m": 10, "hs": SMOOTHERS} | VARIANTS.get(pilot, {})
    search = CLASSES.get(pilot, frame.Search)(
        frame.Window(problem, np.zeros(n), 1.0),
        ([], [], [], []),
        covers=1,
        pts=6,
        share=0.5,
        won0=(1, 1),
        rep=(0, 0, 0.3, 1),
        dist=0.25,
        kap=(1, 2),
        late=1,
        **settings,
    )
    solvers = ms.SOLVERS | {"near": near, "classic": classic}
    restarts = 0
    try:
        search.design(np.random.default_rng(seed).uniform(size=n))
        if pilot.startswith("fitted"):
            while True:
                search.step()
        search.guided = True
        pilot = pilot.removesuffix("-start")
        boxes = Boxes(search, seed)
        while True:
            solved = len(boxes.values)
            with contextlib.suppress(ms.Repeated):
                solvers[pilot](boxes, seed, restarts)
            boxes.error, boxes.repeats = None, 0
            restarts += 1
            if len(boxes.values) == solved:
                boxes(boxes.unsolved())
    except (frame.Stop, Spent):
        pass
    return {"boxes": len(search.Z), "descents": len(search.rel), "restarts": restarts}
