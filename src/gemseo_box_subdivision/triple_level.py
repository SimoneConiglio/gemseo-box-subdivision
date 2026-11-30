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
r"""The three-level master: trust-region sweep, outer approximation, local solve.

The master of the two-level method proposes a few boxes per iteration within a
trust region that shrinks when they do not improve. With many boxes per
component the region holds far more boxes than the probes explore, and it shrinks
without the run knowing whether an improving box was left inside. This master
replaces that heuristic by a certificate.

Level 1, the trust region
: the incumbent box and an increasing sweep of radii, the last one covering the
  whole design space. The sweep restarts from its smallest radius every time the
  incumbent changes.

Level 2, the outer approximation over the region
: a mixed-integer master over the one-hot binaries $\alpha$,

  $$
  \min_{\alpha, \eta} \eta \quad \text{s.t.} \quad
  \eta \ge f_i + g_i^\top (\alpha - \alpha_i) \;\forall i, \quad
  \alpha \notin \{\alpha_j\}, \quad d(\alpha, \bar\alpha) \le r,
  $$

  with one cut per box solved so far, its slope $g_i$ repaired by the adaptive
  convexification, one no-good cut per box solved, and the trust region of
  radius $r$ around the incumbent $\bar\alpha$. Its optimal value bounds from
  below every box of the region not solved yet, under the cut model. The level
  proposes the minimizer, and the next best boxes when several are asked for,
  solves them at level 3, adds their cuts and starts again, until either a box
  improves the incumbent by more than the tolerance, which re-centres the
  region and restarts level 1, or the lower bound reaches the incumbent minus the
  tolerance, which **certifies** the region and moves to the next radius.

Level 3, the box
: the local optimization inside a box, the sub-problem of the formulation.

The run ends when the largest radius is certified, or when the budget of the
problem is spent. In particular **it never stops because consecutive boxes
return the same value**, which ends the two-level runs early through GEMSEO's
objective tolerance criterion whenever neighbouring boxes share the face holding
their local solution.

The cuts are lower bounds only on a convex relaxation, which the objective of a
box is not; the adaptive repair tilts each cut until it lies below every box
solved by the convexity margin, and it is that margin which makes the
certificate meaningful on a multimodal problem. A margin of zero certifies what
the cuts interpolate; a larger one explores more of each region before
certifying it.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from dataclasses import field
from math import ceil
from math import isfinite
from math import isnan
from math import sqrt
from typing import TYPE_CHECKING
from typing import Any

from numpy import arange
from numpy import argmax
from numpy import array
from numpy import atleast_1d
from numpy import atleast_2d
from numpy import concatenate
from numpy import empty
from numpy import full
from numpy import inf
from numpy import ones
from numpy import vstack
from numpy import zeros
from numpy.random import default_rng
from scipy.optimize import Bounds
from scipy.optimize import LinearConstraint

from gemseo_box_subdivision import _highs_limit
from gemseo_box_subdivision._euclidean_trust_region import (
    squared_distance_coefficients,
)
from gemseo_box_subdivision._lstsq_fallback import lstsq

if TYPE_CHECKING:
    from collections.abc import Sequence

    from gemseo.algos.optimization_problem import OptimizationProblem
    from numpy import ndarray

LOGGER = logging.getLogger(__name__)

METRICS: tuple[str, ...] = ("hamming", "euclidean")
"""The distances the trust region can bound."""

_TOLERANCE = 1e-9
"""The slack of the Euclidean ball, so that a box exactly on the sphere stays in."""

CERTIFIED = "certified"
"""How a radius ends when the master proves that no box improves inside it."""

EXHAUSTED = "exhausted"
"""How a radius ends when every box inside it has been solved."""

UNPROVEN = "unproven"
"""How a radius ends when the solver proposes nothing and proves nothing.

Only a limit of the mixed-integer solver leads there, a time or node limit
reached before any box of the region is found; the radius is then left without
a certificate rather than the run stalled on it."""


def one_hot_groups(problem: OptimizationProblem) -> list[tuple[int, int]]:
    """Return the one-hot groups of the master, as start and size in ``alpha``.

    Args:
        problem: The master problem, over a catalogue design space.

    Returns:
        One pair per component of every categorical variable.

    Raises:
        ValueError: When a variable is encoded otherwise than one-hot.
    """
    design_space = problem.design_space
    groups = []
    start = 0
    for name in design_space.variable_names:
        size = design_space.variable_sizes[name]
        n_catalogues = design_space.n_catalogues[name]
        if design_space.hypercube.get(name, False):
            msg = (
                f"The variable {name!r} is encoded on a hypercube; the three-level "
                "master needs one-hot encodings."
            )
            raise ValueError(msg)

        for _ in range(size // n_catalogues):
            groups.append((start, n_catalogues))
            start += n_catalogues

    return groups


def repair_slopes(
    alphas: ndarray, values: ndarray, slopes: ndarray, margin: float
) -> ndarray:
    r"""Return the slopes of the cuts, repaired by the adaptive convexification.

    The repair of the bilevel master: the slope $g_i$ of the cut of box $i$ is
    corrected by the minimum-norm $c_i$ such that the cut lies below every other
    box solved by the margin wherever it did not,

    $$
    (\alpha_j - \alpha_i)^\top c_i = \max\bigl(0,
    f_i + g_i^\top(\alpha_j - \alpha_i) - f_j + m\bigr),
    $$

    in the least-squares sense. The master computes it as
    $D (D^\top D)^+ r$ with the Gram matrix of the differences, an
    $N \times N$ system per cut; this is the same vector written as the
    minimum-norm solution of $D^\top c = r$, an $N \times n$ one, which is
    cheaper as soon as the boxes outnumber the binaries.

    Args:
        alphas: The one-hot encodings of the boxes, one per row.
        values: The objective value of each box.
        slopes: The slope of each cut, one per row.
        margin: The convexity margin, in the units of the objective.

    Returns:
        The repaired slopes, one per row.
    """
    repaired = slopes.copy()
    if len(values) < 2:  # noqa: PLR2004
        return repaired

    for i in range(len(values)):
        differences = alphas - alphas[i]
        rhs = differences @ slopes[i] - (values - values[i]) + margin
        rhs[rhs < 0.0] = 0.0
        rhs[i] = 0.0
        if not rhs.any():
            continue

        correction = lstsq(differences, rhs, rcond=None)[0]
        repaired[i] = slopes[i] - correction

    return repaired


def descent_rates(
    alphas: ndarray,
    values: ndarray,
    slopes: ndarray,
    margin: float,
    distances: ndarray,
) -> ndarray:
    r"""Return how fast each cut descends with the distance to its box.

    The repair makes a cut valid at the boxes solved, but says nothing of the
    others, and a cut built from post-optimal sensitivities says that its own
    box is a local minimum: alone, it certifies every region around it. Each cut
    is therefore lowered by $L_i$ per squared distance between box centres,

    $$
    f_i + g_i^\top(\alpha - \alpha_i) - L_i\, d^2(\alpha, \alpha_i),
    $$

    which is linear in $\alpha$, see
    :func:`.squared_distance_coefficients`, with $L_i$ the smallest rate of at
    least the margin $m$ leaving the cut $m$ below every box solved:

    $$
    L_i = \max\Bigl(m, \max_{j \ne i}
    \frac{f_i + g_i^\top(\alpha_j - \alpha_i) - f_j + m}{d^2(\alpha_j, \alpha_i)}
    \Bigr).
    $$

    The distance is in widths of the coarsest interval, so that with the same
    number of intervals for every component $d^2$ is the number of intervals
    moved, squared and summed over the components, and the Hamming distance
    itself where there are two intervals per component. The cut is then a lower
    bound of the $\alpha$BB kind whose curvature is read off the boxes solved: a
    box is certified only by a solved box good enough and close enough.

    Args:
        alphas: The one-hot encodings of the boxes, one per row.
        values: The objective value of each box.
        slopes: The slope of each cut, one per row, already repaired.
        margin: The convexity margin, in the units of the objective.
        distances: The squared distances between the boxes, a square matrix.

    Returns:
        The rate of each cut.
    """
    rates = full(len(values), float(margin))
    for i in range(len(values)):
        others = distances[i] > 1e-12  # noqa: PLR2004
        if not others.any():
            continue

        excess = (alphas[others] - alphas[i]) @ slopes[i] - (
            values[others] - values[i]
        ) + margin
        rates[i] = max(rates[i], float((excess / distances[i, others]).max()))

    return rates


def cap_increases(
    alphas: ndarray, slopes: ndarray, groups: Sequence[tuple[int, int]]
) -> ndarray:
    r"""Return slopes whose cuts never predict an increase from their own box.

    A post-optimal sensitivity times the width of an interval can predict an
    increase of the objective far larger than any observed, and a cut trusting it
    certifies a region it knows nothing of. Moving component $k$ of box $i$ from
    its interval $a$ to the interval $b$ changes the cut by
    $g_{i,k,b} - g_{i,k,a}$, so capping that difference at zero,

    $$
    g'_{i,k,b} = g_{i,k,a} + \min(0, g_{i,k,b} - g_{i,k,a}),
    $$

    keeps the cut linear and lowers it at every box: it then bounds the objective
    by the value of its box, minus the decreases the sensitivities predict.

    Args:
        alphas: The one-hot encodings of the boxes, one per row.
        slopes: The slope of each cut, one per row.
        groups: The one-hot groups, as start and size.

    Returns:
        The capped slopes.
    """
    capped = slopes.copy()
    for start, size in groups:
        block = capped[:, start : start + size]
        selected = (block * alphas[:, start : start + size]).sum(axis=1)
        capped[:, start : start + size] = selected[:, None] + (
            block - selected[:, None]
        ).clip(max=0.0)

    return capped


def hamming_radii(n_groups: int, initial: float, growth: float) -> tuple[int, ...]:
    """Return the sweep of Hamming radii, the last one the whole design space.

    Args:
        n_groups: The number of one-hot groups, i.e. of components.
        initial: The smallest radius, in components changed.
        growth: The ratio between two consecutive radii, above one.

    Returns:
        Strictly increasing radii, ending at ``n_groups``.
    """
    radii = []
    radius = max(1.0, float(initial))
    while ceil(radius - 1e-9) < n_groups:
        value = int(ceil(radius - 1e-9))
        if not radii or value > radii[-1]:
            radii.append(value)
        radius *= growth

    return (*radii, n_groups)


def euclidean_radii(
    blocks: Sequence[int], initial: float, growth: float
) -> tuple[float, ...]:
    """Return the sweep of Euclidean radii, the last one the whole design space.

    The radii are in widths of the coarsest interval, in the design space scaled
    to the unit hypercube, as for the Euclidean trust region of the two-level
    master; the last one is the diameter of the subdivision, the distance between
    the centres of two opposite corner boxes, which covers every box whatever the
    incumbent.

    Args:
        blocks: The number of intervals of each component.
        initial: The smallest radius.
        growth: The ratio between two consecutive radii, above one.

    Returns:
        Strictly increasing radii, ending at the diameter.
    """
    from gemseo_box_subdivision._euclidean_trust_region import diameter  # noqa: PLC0415

    largest = diameter(blocks)
    radii = []
    radius = float(initial)
    while radius < largest:
        radii.append(radius)
        radius *= growth

    return (*radii, largest)


@dataclass
class MasterSolution:
    """What a solve of the mixed-integer master returns."""

    alpha: ndarray | None
    """The box proposed, or ``None`` when the solver found none."""

    value: float
    """The value of the cut model at the box proposed, or infinity."""

    lower_bound: float
    """A lower bound of the cut model over the unsolved boxes of the region.

    Infinity when no unsolved box is left in the region, minus infinity when the
    solver stopped at a limit without a bound."""


@dataclass
class TrustRegion:
    """The trust region of the master, around an incumbent box."""

    groups: list[tuple[int, int]]
    """The one-hot groups, as start and size."""

    metric: str = "hamming"
    """The distance bounded, one of :data:`.METRICS`."""

    def row(self, incumbent: ndarray, radius: float) -> tuple[ndarray, float, float]:
        """Return the linear constraint bounding the distance to the incumbent.

        Args:
            incumbent: The one-hot encoding of the incumbent box.
            radius: The radius.

        Returns:
            The coefficients and the lower and upper bounds of the constraint.
        """
        if self.metric == "hamming":
            # The incumbent shares a component with a candidate exactly where
            # both select the same interval, so the dot product counts the
            # components the candidate keeps.
            return incumbent.copy(), len(self.groups) - radius, inf

        return (
            squared_distance_coefficients(self.blocks, incumbent),
            -inf,
            float(radius) ** 2 + _TOLERANCE,
        )

    @property
    def blocks(self) -> list[int]:
        """The number of intervals of each component."""
        return [size for _, size in self.groups]

    def distance(self, first: ndarray, second: ndarray) -> float:
        """Return the distance between two boxes.

        Args:
            first: The one-hot encoding of a box.
            second: The one-hot encoding of another box.

        Returns:
            The number of components changed, or the distance between centres.
        """
        if self.metric == "hamming":
            return float(len(self.groups) - first @ second)

        from gemseo_box_subdivision._euclidean_trust_region import box_distance  # noqa: PLC0415

        return box_distance(self.blocks, first, second)

    def radii(self, initial: float, growth: float) -> tuple[float, ...]:
        """Return the sweep of radii, the last one the whole design space.

        Args:
            initial: The smallest radius.
            growth: The ratio between two consecutive radii.

        Returns:
            The radii.
        """
        if self.metric == "hamming":
            return hamming_radii(len(self.groups), initial, growth)

        return euclidean_radii(self.blocks, initial, growth)


@dataclass
class BoxMaster:
    """The mixed-integer master of level 2, solved by HiGHS through SciPy.

    It is written directly as a :func:`scipy.optimize.milp` problem rather than
    through GEMSEO's linear problems, because certifying a region needs the
    **dual bound** of the solve, which the latter do not return. The solve goes
    through :func:`gemseo_box_subdivision._highs_limit.milp`, which drops the
    negligible cut coefficients HiGHS stalls on, passes the time limit and reads
    the node-limit status as a limit.
    """

    region: TrustRegion
    """The trust region."""

    time_limit: float = 0.0
    """The time limit of a solve, in seconds, or zero for none."""

    node_limit: int = 0
    """The node limit of a solve, or zero for none."""

    def solve(
        self,
        cuts: tuple[ndarray, ndarray, ndarray],
        excluded: ndarray,
        incumbent: ndarray,
        radius: float,
    ) -> MasterSolution:
        """Return the best unsolved box of the region under the cut model.

        Args:
            cuts: The one-hot encodings, the values and the repaired slopes of
                the cuts, one per row.
            excluded: The boxes no longer to be proposed, one per row.
            incumbent: The one-hot encoding of the incumbent box.
            radius: The radius of the trust region.

        Returns:
            The box proposed and the bounds of the cut model.
        """
        groups = self.region.groups
        n_alpha = sum(size for _, size in groups)
        alphas, values, slopes = cuts
        n_cuts = len(values)
        rows = []
        lower = []
        upper = []

        one_hot = zeros((len(groups), n_alpha + 1))
        for row, (start, size) in enumerate(groups):
            one_hot[row, start : start + size] = 1.0
        rows.append(one_hot)
        lower.append(ones(len(groups)))
        upper.append(ones(len(groups)))

        if n_cuts:
            rows.append(concatenate([slopes, -ones((n_cuts, 1))], axis=1))
            lower.append(full(n_cuts, -inf))
            upper.append((slopes * alphas).sum(axis=1) - values)

        if len(excluded):
            # A box shares every component with itself only.
            rows.append(concatenate([excluded, zeros((len(excluded), 1))], axis=1))
            lower.append(full(len(excluded), -inf))
            upper.append(full(len(excluded), len(groups) - 1.0))

        coefficients, low, high = self.region.row(incumbent, radius)
        rows.append(concatenate([coefficients, [0.0]])[None, :])
        lower.append(array([low]))
        upper.append(array([high]))

        # Without a cut, the model bounds nothing and any box of the region is
        # as good as another: eta is pinned so that the problem is bounded.
        eta_bound = (-inf, inf) if n_cuts else (0.0, 0.0)
        options: dict[str, Any] = {"disp": False, "mip_rel_gap": 0.0}
        if self.time_limit:
            options["milp_time_limit"] = self.time_limit
        if self.node_limit:
            options["node_limit"] = self.node_limit

        result = _highs_limit.milp(
            concatenate([zeros(n_alpha), [1.0]]),
            integrality=concatenate([ones(n_alpha), [0.0]]),
            bounds=Bounds(
                concatenate([zeros(n_alpha), [eta_bound[0]]]),
                concatenate([ones(n_alpha), [eta_bound[1]]]),
            ),
            constraints=[
                LinearConstraint(vstack(rows), concatenate(lower), concatenate(upper))
            ],
            options=options,
        )
        if result.status == 2:  # noqa: PLR2004
            return MasterSolution(None, inf, inf)

        bound = getattr(result, "mip_dual_bound", None)
        bound = -inf if bound is None or isnan(bound) else float(bound)
        if not n_cuts:
            bound = -inf

        if result.x is None:
            return MasterSolution(None, inf, bound)

        alpha = self._round(result.x[:n_alpha])
        value = float(result.fun) if n_cuts else -inf
        if result.status == 0 and n_cuts:
            bound = min(bound, value) if isfinite(bound) else value

        return MasterSolution(alpha, value, bound)

    def _round(self, alpha: ndarray) -> ndarray:
        """Return the one-hot encoding nearest to a solution of the solver.

        Args:
            alpha: The binaries, as the solver returned them.

        Returns:
            One one per group, where the solver put its largest value.
        """
        rounded = zeros(alpha.size)
        for start, size in self.region.groups:
            rounded[start + int(argmax(alpha[start : start + size]))] = 1.0

        return rounded


@dataclass
class RadiusRecord:
    """How the search of one trust region went."""

    radius: float
    """The radius."""

    outcome: str
    """``"improved"``, :data:`CERTIFIED`, :data:`EXHAUSTED` or :data:`UNPROVEN`."""

    n_boxes: int
    """The boxes solved inside it."""

    lower_bound: float
    """The last lower bound of the cut model over the region."""


@dataclass
class TripleLevelStatistics:
    """What a run of the three-level master did, for reporting."""

    radii: tuple[float, ...] = ()
    """The sweep of radii."""

    records: list[RadiusRecord] = field(default_factory=list)
    """One record per trust region searched, in order."""

    n_milp: int = 0
    """The solves of the mixed-integer master."""

    stop: str = ""
    """Why the run ended."""


class TripleLevelOuterApproximation:
    """The three-level master, run on the master problem of a box subdivision."""

    def __init__(
        self,
        problem: OptimizationProblem,
        metric: str = "hamming",
        initial_radius: float = 1.0,
        radius_growth: float = 2.0,
        boxes_per_iteration: int = 1,
        tolerance: float = 1e-4,
        convexity_margin: float = 0.0,
        relative_margin: float = 0.0,
        time_limit: float = 0.0,
        node_limit: int = 0,
        seed: int = 0,
        adaptive_repair: bool = True,
        proposal_margin: float = 1.0,
        cap: bool = False,
    ) -> None:
        """
        Args:
            problem: The master problem, over the one-hot encodings of the boxes.
            metric: The distance the trust region bounds.
            initial_radius: The smallest radius of the sweep.
            radius_growth: The ratio between two consecutive radii.
            boxes_per_iteration: The boxes proposed per solve of the cuts.
            tolerance: The improvement that counts, and the slack of a
                certificate, in the units of the objective.
            convexity_margin: The margin of the adaptive repair, in the units of
                the objective, or zero to use ``relative_margin``.
            relative_margin: The margin as a fraction of the spread of the
                objective over the boxes solved, used when ``convexity_margin``
                is zero.
            time_limit: The time limit of a mixed-integer solve, in seconds, or
                zero for none.
            node_limit: The node limit of a mixed-integer solve, or zero for none.
            seed: The seed of the fallback drawing a box at random, used only
                when the solver stops at a limit without proposing one.
            adaptive_repair: Whether to repair the slopes by the least squares of
                the bilevel master before setting the descent of the cuts.
            proposal_margin: The fraction of the margin the model proposing the
                boxes uses; one proposes from the model that certifies.
            cap: Whether to cap the slopes so that no cut predicts an increase
                from its own box, see :func:`.cap_increases`.
        """  # noqa: D205, D212
        if metric not in METRICS:
            msg = f"The metric must be one of {list(METRICS)}; got {metric!r}."
            raise ValueError(msg)

        self.problem = problem
        self.groups = one_hot_groups(problem)
        self.region = TrustRegion(self.groups, metric)
        self.master = BoxMaster(self.region, time_limit, node_limit)
        self.radii = self.region.radii(initial_radius, radius_growth)
        self.boxes_per_iteration = boxes_per_iteration
        self.tolerance = tolerance
        self.convexity_margin = convexity_margin
        self.relative_margin = relative_margin
        self.adaptive_repair = adaptive_repair
        self.proposal_margin = proposal_margin
        self.cap = cap
        self.statistics = TripleLevelStatistics(radii=self.radii)
        self.__rng = default_rng(seed)
        n_alpha = sum(size for _, size in self.groups)
        self.__solved = empty((0, n_alpha))
        self.__alphas = empty((0, n_alpha))
        self.__values = empty(0)
        self.__slopes = empty((0, n_alpha))
        self.__curvature = empty((0, n_alpha))

    @property
    def margin(self) -> float:
        """The convexity margin of the cuts, at the current point of the run.

        Zero while a relative margin has no spread to be relative to, which is
        what :attr:`.can_certify` reads.
        """
        if self.convexity_margin or len(self.__values) < 2:  # noqa: PLR2004
            return self.convexity_margin

        return self.relative_margin * float(self.__values.max() - self.__values.min())

    @property
    def can_certify(self) -> bool:
        """Whether a lower bound of the cut model can certify a region.

        Not while a positive relative margin is still zero, the boxes solved all
        sharing one value: the cuts would then be the sensitivities of a single
        local minimum, which bound nothing beyond it.
        """
        return bool(self.convexity_margin or not self.relative_margin or self.margin)

    def cuts(self, scale: float = 1.0) -> tuple[ndarray, ndarray, ndarray]:
        """Return the cuts of the boxes solved so far.

        The slopes are repaired by the adaptive convexification, if asked for,
        and each cut descends at the rate :func:`.descent_rates` gives it; the
        descent is written into the slope, since $-L_i d^2(\alpha, \alpha_i)$ is
        $-L_i c_i^\top (\alpha - \alpha_i)$ with $c_i$ the coefficients of
        :func:`.squared_distance_coefficients` around $\alpha_i$.

        Args:
            scale: The factor applied to the margin, below one for the model
                proposing the boxes, see :attr:`.proposal_margin`.

        Returns:
            The one-hot encodings, the values and the slopes of the cuts.
        """
        margin = self.margin * scale
        slopes = self.__slopes
        if self.adaptive_repair:
            slopes = repair_slopes(self.__alphas, self.__values, slopes, margin)
        if self.cap:
            slopes = cap_increases(self.__alphas, slopes, self.groups)
        curvature = self.__curvature
        rates = descent_rates(
            self.__alphas, self.__values, slopes, margin, curvature @ self.__alphas.T
        )
        return self.__alphas, self.__values, slopes - rates[:, None] * curvature

    def evaluate(self, alpha: ndarray) -> float | None:
        """Solve the box of a one-hot encoding, and record its cut.

        Args:
            alpha: The one-hot encoding.

        Returns:
            The objective value, or ``None`` when the box is infeasible.
        """
        problem = self.problem
        problem.evaluate_functions(
            alpha, design_vector_is_normalized=False, jacobian_functions=()
        )
        database = problem.database
        name = problem.objective.name
        self.__solved = vstack([self.__solved, alpha])
        values = database.get(alpha) or {}
        value = database.get_function_value(name, alpha)
        if value is None or not problem.constraints.is_point_feasible(values):
            return None

        value = float(atleast_1d(value).real[0])
        slope = database.get_function_value("@" + name, alpha)
        slope = (
            zeros(alpha.size)
            if slope is None
            else atleast_2d(array(slope).real)[0, : alpha.size]
        )
        self.__alphas = vstack([self.__alphas, alpha])
        self.__values = concatenate([self.__values, [value]])
        self.__slopes = vstack([self.__slopes, slope])
        self.__curvature = vstack([
            self.__curvature,
            squared_distance_coefficients(self.region.blocks, alpha),
        ])
        return value

    def propose(
        self, incumbent: ndarray, radius: float, value: float
    ) -> tuple[list[ndarray], float]:
        """Return the boxes level 2 proposes in a region, and its lower bound.

        Args:
            incumbent: The one-hot encoding of the incumbent box.
            radius: The radius of the region.
            value: The objective value of the incumbent.

        Returns:
            The boxes to solve, best first, and the lower bound of the cut model
            over the unsolved boxes of the region.
        """
        excluded = self.__solved
        solution = self.master.solve(self.cuts(), excluded, incumbent, radius)
        self.statistics.n_milp += 1
        lower_bound = solution.lower_bound
        if lower_bound < inf and not self.can_certify:
            lower_bound = -inf
        if lower_bound >= value - self.tolerance:
            return [], lower_bound

        # The certificate needs the conservative model; the boxes are proposed by
        # the model of a lower margin, the bottom rung of a ladder of two, which
        # takes longer steps; where it sees no improving box, the conservative
        # model proposes instead.
        conservative = solution
        cuts = (
            self.cuts(self.proposal_margin)
            if self.proposal_margin < 1.0
            else None
        )
        proposals: list[ndarray] = []
        for k in range(self.boxes_per_iteration):
            if cuts is not None:
                solution = self.master.solve(cuts, excluded, incumbent, radius)
                self.statistics.n_milp += 1
                if solution.alpha is None or solution.value >= value - self.tolerance:
                    cuts = None
                    solution = conservative if k == 0 else None
            elif k:
                solution = self.master.solve(self.cuts(), excluded, incumbent, radius)
                self.statistics.n_milp += 1
                if solution.value >= value - self.tolerance:
                    break
            if solution is None or solution.alpha is None:
                break

            proposals.append(solution.alpha)
            excluded = vstack([excluded, solution.alpha])

        if not proposals and not isfinite(lower_bound):
            fallback = self.draw(incumbent, radius)
            if fallback is not None:
                proposals.append(fallback)

        return proposals, lower_bound

    def draw(
        self, incumbent: ndarray, radius: float, n_trials: int = 1000
    ) -> ndarray | None:
        """Return an unsolved box of the region drawn at random.

        The fallback of a solver stopped at a limit before finding any box: the
        region is then neither proposed from nor certified, and one box solved at
        random tightens the cuts as well as any.

        Args:
            incumbent: The one-hot encoding of the incumbent box.
            radius: The radius of the region.
            n_trials: The number of draws.

        Returns:
            A box, or ``None`` when none of the draws is new and in the region.
        """
        solved = {tuple(alpha) for alpha in self.__solved}
        selected = [
            int(argmax(incumbent[start : start + size])) for start, size in self.groups
        ]
        n_groups = len(self.groups)
        for _ in range(n_trials):
            n_changed = int(self.__rng.integers(1, min(n_groups, ceil(radius)) + 1))
            changed = set(self.__rng.choice(n_groups, size=n_changed, replace=False))
            alpha = zeros(incumbent.size)
            for k, (start, size) in enumerate(self.groups):
                index = selected[k]
                if k in changed and size > 1:
                    index = int(self.__rng.choice([i for i in arange(size) if i != index]))
                alpha[start + index] = 1.0
            if tuple(alpha) not in solved and self.region.distance(
                incumbent, alpha
            ) <= radius + sqrt(_TOLERANCE):
                return alpha

        return None

    def run(self, alpha0: ndarray) -> str:
        """Run the three levels from a box until the whole space is certified.

        The budget of the problem, its iteration limit or its time limit, ends the
        run earlier, through the exception GEMSEO raises.

        Args:
            alpha0: The one-hot encoding of the initial box.

        Returns:
            The message of the run.
        """
        incumbent = alpha0
        value = self.evaluate(alpha0)
        while value is None:
            # An infeasible initial box: the first box of the whole space the
            # cuts propose takes its place.
            proposals, _ = self.propose(incumbent, self.radii[-1], inf)
            if not proposals:
                self.statistics.stop = "no feasible box"
                return "No feasible box was found."
            incumbent = proposals[0]
            value = self.evaluate(incumbent)

        index = 0
        n_boxes = 0
        while index < len(self.radii):
            radius = self.radii[index]
            proposals, lower_bound = self.propose(incumbent, radius, value)
            LOGGER.info(
                "Radius %s: lower bound %s, incumbent %s, %s proposals.",
                radius,
                lower_bound,
                value,
                len(proposals),
            )
            if not proposals:
                outcome = (
                    EXHAUSTED
                    if lower_bound == inf
                    else CERTIFIED
                    if lower_bound >= value - self.tolerance
                    else UNPROVEN
                )
                self.statistics.records.append(
                    RadiusRecord(radius, outcome, n_boxes, lower_bound)
                )
                index += 1
                n_boxes = 0
                continue

            improved = False
            for alpha in proposals:
                n_boxes += 1
                new_value = self.evaluate(alpha)
                if new_value is not None and new_value < value - self.tolerance:
                    LOGGER.info("Improved from %s to %s.", value, new_value)
                    incumbent, value = alpha, new_value
                    improved = True
                    break

            if improved:
                self.statistics.records.append(
                    RadiusRecord(radius, "improved", n_boxes, lower_bound)
                )
                index = 0
                n_boxes = 0

        self.statistics.stop = "certified"
        return (
            "The whole design space is certified: no box improves the incumbent "
            "under the cut model."
        )
