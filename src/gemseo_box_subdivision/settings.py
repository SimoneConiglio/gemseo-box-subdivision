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
r"""The settings of a box-subdivision run, in the units the method measures.

The master of the outer approximation takes a dozen settings, several of which
are coupled: two mechanisms that must not be combined, a trust-region radius
whose unit is not obvious, and a convexity margin in the units of the objective.
This module names them in the terms the methodology uses and rejects the
combinations that measure nothing.

The convexity margin is the one with no value that transfers between problems,
and :class:`.SweptBoxSubdivisionSettings` is the entry point that avoids choosing
it, sweeping a ladder of values instead; see
:mod:`~gemseo_box_subdivision.convexity_sweep`.

The two levels are solved by two algorithms, and both are settings like the
rest: :attr:`.BoxSubdivisionSettings.master_algo_name` and
:attr:`.BoxSubdivisionSettings.sub_problem_algo_name` name them, and
:attr:`.BoxSubdivisionSettings.master_algo_settings` and
:attr:`.BoxSubdivisionSettings.sub_problem_algo_settings` carry whatever else
each one takes. The defaults are the pair the benchmark measures, the
outer-approximation master over SLSQP; naming another algorithm is checked
against what that algorithm declares, so a setting the chosen algorithm does not
have is refused when the settings are built rather than when the run starts.
"""

from __future__ import annotations

from abc import ABC
from abc import abstractmethod
from contextlib import contextmanager
from dataclasses import dataclass
from dataclasses import field
from dataclasses import fields
from math import ceil
from typing import TYPE_CHECKING
from typing import Any
from typing import ClassVar
from warnings import warn

from gemseo.algos.opt.factory import OptimizationLibraryFactory

from gemseo_box_subdivision import convexity_sweep as _policy
from gemseo_box_subdivision.convexity_sweep import MASTER_SWEEPS_CONVEXITY
from gemseo_box_subdivision.convexity_sweep import ConvexitySweep
from gemseo_box_subdivision.convexity_sweep import convexity_ladder

if TYPE_CHECKING:
    from collections.abc import Iterator
    from collections.abc import Mapping

    from gemseo.algos.base_algorithm_settings import BaseAlgorithmSettings

    from gemseo_box_subdivision._euclidean_trust_region import EuclideanTrustRegion

TRUST_REGION_RADIUS: int = 2
"""The default radius of the trust region, in components changed.

A radius of two is what the measurements support, and it is far from the radius
at which the region stops constraining. Letting the master change every component
at once is markedly worse, and removing the region is worse still.
"""

CONVEXITY_MARGIN: float = 100.0
"""The default convexity margin of the adaptive repair.

This is an **absolute** quantity in the units of the objective, so the default
only suits an objective of the scale of the benchmark. It has to be set to the
order of the variation of the objective over the design space.
"""

FITTED = "fitted"
"""The adaptive correction replacing the slopes of the cuts by fitted ones."""

MASTER_ALGO_NAME: str = "BILEVEL_MASTER_OUTER_APPROXIMATION"
"""The default algorithm solving the master problem.

The master decides which box to look into, so it is the outer approximation
itself rather than an ordinary optimizer, and this is the one the plugin
``gemseo-bilevel-outer-approximation`` provides. Another master is allowed, any
that handles integer variables, but only this one takes the settings
:meth:`.BoxSubdivisionSettings.to_master_settings` translates; the rest are
driven by :attr:`.BoxSubdivisionSettings.master_algo_settings`.
"""

N_PARALLEL_POINTS: int = 4
"""The default number of points the master probes per iteration.

One trust-region radius per point, and under
:class:`.SweptBoxSubdivisionSettings` one rung of the convexity ladder per point
as well: a probe per rung is what makes an iteration span the ladder, so the two
counts are this one number rather than two that can disagree.
"""

SUB_PROBLEM_ALGO_NAME: str = "SLSQP"
"""The default algorithm solving each sub-problem inside its box.

A box is a continuous problem with bounds, and every result reported was measured
with SLSQP over it. A derivative-free solver is a legitimate choice for an
objective whose gradient is unavailable or noisy, but nothing here measures one.
"""


NO_TOLERANCE_WINDOW: int = 1_000_000_000
"""A number of last points no run reaches, which disables the tolerances on them."""


@dataclass(kw_only=True)
class BaseBoxSubdivisionSettings(ABC):
    r"""What every box-subdivision run needs, whichever master drives it.

    A run is two algorithms: a master deciding which box to look into, and a
    solver running inside the box it chose. This class holds what belongs to the
    run rather than to either of them, and what the sub-problem level takes;
    :class:`.BoxSubdivisionSettings` and :class:`.SweptBoxSubdivisionSettings`
    add the master.

    Every setting is given **by name**. They are a vocabulary rather than an
    order, and which class holds which is a matter of what applies to what, so an
    order would change under the reader; naming one refuses what it cannot take
    rather than binding it to whatever sits in that position.
    """

    MECHANISMS: ClassVar[tuple[str, ...]] = ("adaptive", "convexification")
    """The two mechanisms keeping the cuts usable on a non-convex problem."""

    TRUST_REGION_METRICS: ClassVar[tuple[str, ...]] = ("hamming", "euclidean")
    """The distances the trust region of the master can bound."""

    TRUST_REGION_ANCHORS: ClassVar[tuple[str, ...]] = ("incumbent", "nearest")
    """The boxes the Euclidean distance can be measured from."""

    TRUST_REGION_SCHEDULES: ClassVar[tuple[str, ...]] = ("fixed", "diameter")
    """The schedules of the Euclidean radius."""

    MASTER_TERMS: ClassVar[dict[str, str]] = {
        "mechanism": "adapt",
        "convexity_margin": "min_dfk",
        "convexification_constant": "convexification_constant",
        "trust_region_radius": "max_step",
        "n_parallel_points": "number_of_parallel_points",
        "max_iter": "max_iter",
        "tolerance": "ub_tol",
    }
    """What each setting of the method is called by the master it is meant for.

    The method names a quantity; the master names a setting. A master declaring
    the name on the right takes the setting on the left, and one that does not
    takes nothing of it, which is what makes a setting of the outer approximation
    inapplicable to another master.
    """

    mechanism: str = "adaptive"
    r"""How the master keeps its cuts usable, ``"adaptive"`` or
    ``"convexification"``.

    They rest on different arguments and are **not** combined: the adaptive
    repair fixes the slope of each cut against the boxes already solved, while
    the convexification adds a convex term whose constant, once it dominates the
    concavity of the relaxation, makes the outer approximation convergent.
    Measuring the two together measures neither.

    This describes an outer approximation and nothing else, so it reaches a
    master only where that master declares the settings it drives; see
    :meth:`.BoxSubdivisionSettings.to_master_settings`.
    """

    adaptive_correction: str = "hamming"
    r"""How the adaptive repair corrects a cut missing a design by the margin.

    ``"selection"`` asks the equalities of the master on a selection of the
    designs, the most violated first, and ``"hamming"`` lowers the cut at
    $\alpha_k$ by a multiple of the number of binaries of $\alpha_k$ a design
    changes; see :mod:`gemseo_box_subdivision._secant_fix`.

    ``"fitted"`` selects another master rather than another repair. The
    coefficients of the cuts come from models fitted to every value and gradient
    computed in the sub-problems, and descents without the bounds of a box are run
    where an iteration improves nothing; see
    :mod:`gemseo_box_subdivision._fitted_master`. It requires the default
    :attr:`.mechanism`, whose four probes it uses, and a single process. It ignores
    the convexity margin and its sweep, :attr:`.stall_before_shrink`,
    :attr:`.tolerance` and every ``trust_region`` setting: setting them has no
    effect and raises no error. The sensitivities of the boxes are not computed. It
    supports neither another mechanism, nor several levels, nor the constraint
    formulation, nor weights, which are refused.
    """

    stall_before_shrink: int = 6
    """The iterations without improvement after which the trust region shrinks.

    The master shrinks its radius by a factor of 0.7 every that many
    iterations not improving the best value, down to one.
    """

    stall_before_stop: int = 20
    """The iterations without improvement after which the master stops."""

    trust_region_radius: float = TRUST_REGION_RADIUS
    """The radius of the trust region of the master.

    In components changed for the Hamming metric, an integer; in widths of the
    coarsest interval for the Euclidean one, where it is the initial radius of the
    ``"fixed"`` schedule and is ignored by the ``"diameter"`` one.
    """

    trust_region_metric: str = "hamming"
    r"""The distance the trust region of the master bounds.

    ``"hamming"``, the default, counts the components a candidate box changes,
    which makes the trust region a local branching constraint. ``"euclidean"``
    measures the distance between the centres of the incumbent and the candidate
    boxes, in the design space scaled to the unit hypercube; see Tables C.11 to
    C.19 of the tuning annex, which keep the Hamming metric as the default.
    """

    trust_region_anchor: str = "incumbent"
    """The box the Euclidean distance is measured from.

    ``"incumbent"`` centres the ball on the incumbent box; ``"nearest"`` admits a
    box within the radius of any evaluated box, a union of balls costing one more
    binary variable of the master per evaluated box. Euclidean metric only.
    """

    trust_region_schedule: str = "fixed"
    r"""How the Euclidean radius evolves.

    ``"fixed"`` starts at :attr:`.trust_region_radius` and keeps the master's
    shrink and growth; ``"diameter"`` starts at the diameter of the subdivision,
    so that the region covers it, and spreads the probes from
    $R / (2\sqrt{n})$ to $R$, floored at one interval width. Euclidean metric
    only.
    """

    n_parallel_points: int = N_PARALLEL_POINTS
    """The number of trust-region radii the master probes per iteration.

    With the fitted cuts, which have no trust region, the number of boxes selected
    per iteration, each from another model or another correction of the cuts.

    The **pure convexification probes a single point** whatever this says, which
    is the configuration its constant was measured at; only the adaptive repair
    and a sweep spread the probes, a sweep because a probe per rung is what makes
    an iteration span its ladder.
    """

    max_iter: int = 80
    """The number of iterations of the master, not of the sub-problems."""

    sub_problem_max_iter: int | None = None
    """The number of iterations of each sub-problem.

    If ``None``, 6 with the fitted cuts, which then compare more boxes for the same
    number of evaluations, and 40 with the other corrections.

    It does not limit the descents of the fitted cuts, which leave their box and may
    take many more iterations.
    """

    tolerance: float = 1e-4
    """The tolerance on the upper bound of the master."""

    sub_problem_algo_name: str = SUB_PROBLEM_ALGO_NAME
    """The name of the algorithm solving each sub-problem inside its box.

    Any GEMSEO optimizer, its name as the library factory knows it. The
    sub-problem is continuous and bounded, which is what
    :data:`.SUB_PROBLEM_ALGO_NAME` suits; a solver returning a point far from a
    local optimum of its box leaves the cut of that box wrong, rather than merely
    loose.
    """

    sub_problem_algo_settings: Mapping[str, Any] = field(default_factory=dict)
    """Any other setting of the sub-problem solver, passed through unchanged.

    These win over ``sub_problem_max_iter``, which is the ``max_iter`` of the
    solver under its own name.
    """

    def __post_init__(self) -> None:
        """Check the settings.

        Raises:
            ValueError: When the mechanism is unknown, when a count is not
                positive, when the sub-problem solver is unknown or does not take
                a setting it is given, or when its settings select another
                algorithm.
        """
        if self.mechanism not in self.MECHANISMS:
            msg = (
                f"The mechanism must be one of {list(self.MECHANISMS)}; "
                f"got {self.mechanism!r}."
            )
            raise ValueError(msg)

        if self.adaptive_correction not in {"selection", "hamming", FITTED}:
            msg = (
                "The adaptive correction must be 'selection', 'hamming' or 'fitted'; "
                f"got {self.adaptive_correction!r}."
            )
            raise ValueError(msg)

        if self.adaptive_correction == FITTED and self.mechanism != "adaptive":
            msg = (
                "The fitted cuts require the 'adaptive' mechanism; "
                f"got {self.mechanism!r}."
            )
            raise ValueError(msg)

        if self.sub_problem_max_iter is None:
            self.sub_problem_max_iter = 6 if self.adaptive_correction == FITTED else 40

        for name in (
            "trust_region_radius",
            "n_parallel_points",
            "max_iter",
            "stall_before_shrink",
            "stall_before_stop",
        ):
            if getattr(self, name) < 1:
                msg = f"{name} must be positive; got {getattr(self, name)}."
                raise ValueError(msg)

        self._check_the_trust_region()

        _check_settings_names(
            self.sub_problem_algo_name, self.to_sub_problem_settings(), "sub-problems"
        )
        _check_sub_problem_settings_model(self.sub_problem_algo_name)

    def _check_the_trust_region(self) -> None:
        """Refuse an unknown or inconsistent trust region.

        Raises:
            ValueError: When the metric, the anchor or the schedule is unknown,
                when an anchor or a schedule is given to the Hamming metric, or
                when a Hamming radius is not an integer.
        """
        for name, allowed in (
            ("trust_region_metric", self.TRUST_REGION_METRICS),
            ("trust_region_anchor", self.TRUST_REGION_ANCHORS),
            ("trust_region_schedule", self.TRUST_REGION_SCHEDULES),
        ):
            if getattr(self, name) not in allowed:
                msg = (
                    f"{name} must be one of {list(allowed)}; "
                    f"got {getattr(self, name)!r}."
                )
                raise ValueError(msg)

        if self.trust_region_metric == "hamming":
            for name, default in (
                ("trust_region_anchor", "incumbent"),
                ("trust_region_schedule", "fixed"),
            ):
                if getattr(self, name) != default:
                    msg = (
                        f"{name} applies to the Euclidean trust region only; "
                        "set trust_region_metric='euclidean'."
                    )
                    raise ValueError(msg)

            if self.trust_region_radius != int(self.trust_region_radius):
                msg = (
                    "The Hamming radius counts components and must be an integer; "
                    f"got {self.trust_region_radius}."
                )
                raise ValueError(msg)

    def euclidean_trust_region(self) -> EuclideanTrustRegion | None:
        """Return the Euclidean trust region of the master, if it has one.

        Returns:
            The settings of the Euclidean trust region, or ``None`` for the
            Hamming one.
        """
        if self.trust_region_metric != "euclidean":
            return None

        from gemseo_box_subdivision._euclidean_trust_region import EuclideanTrustRegion  # noqa: PLC0415

        return EuclideanTrustRegion(
            initial_radius=float(self.trust_region_radius),
            anchor=self.trust_region_anchor,
            schedule=self.trust_region_schedule,
        )

    @property
    def convexity_setting_name(self) -> str:
        """The name of the master setting the mechanism calibrates.

        The adaptive repair reads the convexity margin under ``"min_dfk"``, the
        pure convexification its constant under ``"convexification_constant"``.
        This is what a sweep of the convexity varies, and naming it here keeps
        the sweep from having to know which mechanism is active.
        """
        if self.mechanism == "adaptive":
            return "min_dfk"

        return "convexification_constant"

    @property
    @abstractmethod
    def master_algo_name(self) -> str:
        """The name of the algorithm solving the master problem.

        Every run needs one, and the scenario executes it by this name, so it is
        part of the contract rather than of either construction: the general one
        takes it as a setting, the swept one pins it to the master implementing
        the sweep.
        """

    @property
    @abstractmethod
    def convexity_value(self) -> float | None:
        """The value the mechanism calibrates, or ``None`` when it is not known.

        A sweep reading its bound off the objective has none to give before the
        run has solved anything: only the master, which observes the objective,
        can compute one. ``None`` then leaves the master its own value rather
        than overwriting it, an unknown guard being no reason to impose a guard
        of zero.
        """
        raise NotImplementedError

    def _to_outer_approximation_settings(
        self, radius: int | None = None, swept: bool = False
    ) -> dict[str, Any]:
        """Return the settings of the outer approximation, in its own terms.

        The mechanism decides which of the two constants is passed and which is
        switched off, so that the two can never be active at once.

        Args:
            radius: The radius of the trust region, overriding
                :attr:`.trust_region_radius`. Used by the encodings whose
                distance counts something other than design variables.
            swept: Whether the convexity is swept, which keeps the parallel
                points under the pure convexification: a probe per rung is what
                makes an iteration span the ladder, so a sweep of a single probe
                is not one.

        Returns:
            The settings of the master, under the names it declares.
        """
        adaptive = self.mechanism == "adaptive"
        settings = {
            "max_iter": self.max_iter,
            "ub_tol": self.tolerance,
            "adapt": adaptive,
            # Choosing one mechanism switches the other off, whatever the value
            # of the chosen one turns out to be.
            "convexification_constant" if adaptive else "min_dfk": 0.0,
            "number_of_parallel_points": (
                self.n_parallel_points if adaptive or swept else 1
            ),
            # A Euclidean radius is driven by its own schedule, so the master is
            # only given a valid integer step, which the schedule overrides.
            "max_step": max(
                1,
                ceil(self.trust_region_radius if radius is None else radius),
            ),
            "step_decreasing_activation": self.stall_before_shrink,
            "upper_bound_stall": self.stall_before_stop,
            # The driver would stop where the last boxes have close values,
            # which says nothing of the boxes left.
            "stop_crit_n_x": NO_TOLERANCE_WINDOW,
        }

        if self.adaptive_correction == FITTED:
            # The models need no sensitivity, and the memory of a sub-problem run
            # in another process would be lost.
            # HiGHS solves these programs several times faster than CBC.
            settings.update({
                "gradient_free": True,
                "number_of_processes": 1,
                "scipy": True,
            })

        value = self.convexity_value
        if value is not None:
            settings["min_dfk" if adaptive else "convexification_constant"] = value

        return settings

    @abstractmethod
    def to_master_settings(self, radius: int | None = None) -> dict[str, Any]:
        """Return the settings of the master problem.

        Args:
            radius: The radius of the trust region, overriding
                :attr:`.trust_region_radius`.

        Returns:
            The settings of the master problem.
        """
        raise NotImplementedError

    @contextmanager
    def drive_the_master(self) -> Iterator[None]:
        """Run the master under whatever this construction has to supply it.

        A master configured entirely by its settings needs nothing, which is the
        general case and what this yields. The Euclidean trust region, which the
        installed master does not implement, is supplied around its solves; the
        swept construction adds the sweep where the master does not sweep.

        Yields:
            Nothing.
        """
        region = self.euclidean_trust_region()
        if region is None:
            yield
            return

        from gemseo_box_subdivision._euclidean_trust_region import (  # noqa: PLC0415
            euclidean_trust_region,
        )

        with euclidean_trust_region(region):
            yield

    def master_settings_the_run_needs(self) -> dict[str, Any]:
        """Return what a run keeps of its master settings whatever it overrides.

        Nothing, in the general construction: its master is named and configured
        by the caller, so a caller giving that master settings of its own is
        choosing what it is given, the convexity included.

        Returns:
            The settings a caller configuring the master does not override.
        """
        return {}

    def to_sub_problem_settings(self) -> dict[str, Any]:
        """Return the settings of a sub-problem.

        Returns:
            The settings of the algorithm solving a sub-problem inside its box.
        """
        settings = {"max_iter": self.sub_problem_max_iter}
        settings.update(self.sub_problem_algo_settings)
        return settings

    def create_sub_problem_settings_model(self) -> BaseAlgorithmSettings:
        """Return the settings of a sub-problem, as a Pydantic model.

        This is what the ``Benders`` formulation takes as its
        ``sub_problem_algo_settings``, the model carrying the name of the
        algorithm it selects.

        Returns:
            The settings of a sub-problem, for :attr:`.sub_problem_algo_name`.
        """
        settings_class = _get_settings_class(self.sub_problem_algo_name)
        return settings_class(**self.to_sub_problem_settings())


@dataclass(kw_only=True)
class BoxSubdivisionSettings(BaseBoxSubdivisionSettings):
    r"""The settings of a box-subdivision run, with the master you name.

    The defaults are the configuration the benchmark supports: the adaptive
    repair of the cut slopes, four probe points, a trust region of two
    components, and the outer-approximation master over SLSQP.

    Two of these settings decide whether a run works at all, and neither has a
    default that transfers between problems:

    ``convexity_margin``
        subtracted from an objective difference, so it is absolute and in the
        units of *your* objective. Start from the variation of the objective
        over the design space. It crosses a threshold and then saturates, so
        erring high costs sub-problems rather than quality.

    ``trust_region_radius``
        the number of components a candidate box may change. Keep it small.

    Not choosing either is what :class:`.SweptBoxSubdivisionSettings` is for. The
    fitted cuts, ``BoxSubdivisionSettings(adaptive_correction="fitted")``, use
    neither of them; note that instantiating ``BoxSubdivisionSettings()`` without
    ``adaptive_correction="fitted"`` selects the classic outer approximation
    (``"hamming"``), whereas omitting ``settings`` in
    :class:`.BoxSubdivisionScenario` selects the fitted cuts by default.

    **The mechanism belongs to the outer approximation, not to every master.**
    :attr:`.mechanism`, the two convexity values, the trust region and the
    parallel points are settings of an outer-approximation master, and a master
    that does not declare them is driven by :attr:`.master_algo_settings` alone,
    under its own names. Naming such a master *and* setting one of those is
    refused where it is written rather than silently ignored at execution.
    """

    convexity_margin: float = CONVEXITY_MARGIN
    """The convexity margin of the adaptive repair, in the units of the objective."""

    convexification_constant: float = CONVEXITY_MARGIN
    """The constant of the convexification, in the units of the objective."""

    options: Mapping[str, Any] = field(default_factory=dict)
    """Any other setting of the master, passed through unchanged.

    .. deprecated:: 0.2.0
        Use :attr:`.master_algo_settings`, which says which of the two levels it
        configures. Both may be given, in which case
        :attr:`.master_algo_settings` wins.
    """

    master_algo_name: str = MASTER_ALGO_NAME
    """The name of the algorithm solving the master problem.

    Any GEMSEO algorithm deciding the next box. The default is the outer
    approximation the method is built on, whose settings this class translates;
    another master is configured through :attr:`.master_algo_settings`, under the
    names it declares. Changing it changes the method, not merely its tuning.
    """

    master_algo_settings: Mapping[str, Any] = field(default_factory=dict)
    """Any other setting of the master, passed through unchanged.

    These win over the settings this class translates, so a setting named both
    here and by the class takes the value given here. For a master that is not an
    outer approximation, this is the whole of its configuration.
    """

    def __post_init__(self) -> None:
        """Check the settings.

        Raises:
            ValueError: When a setting of the outer approximation is given to a
                master that does not declare it, on top of what
                :meth:`.BaseBoxSubdivisionSettings.__post_init__` refuses.
        """
        super().__post_init__()

        if self.options:
            warn(
                "The setting 'options' is deprecated; "
                "use 'master_algo_settings' instead.",
                FutureWarning,
                stacklevel=2,
            )
            self.master_algo_settings = {**self.options, **self.master_algo_settings}

        _check_the_master_can_solve_it(self.master_algo_name)
        self._check_the_master_takes_the_method_s_terms()
        _check_settings_names(
            self.master_algo_name, self.to_master_settings(), "master problem"
        )

    @property
    def convexity_value(self) -> float:
        """The value of the convexity setting the mechanism calibrates."""
        if self.mechanism == "adaptive":
            return self.convexity_margin

        return self.convexification_constant

    def _check_the_master_takes_the_method_s_terms(self) -> None:
        """Refuse a setting of the method the master cannot take.

        A master that is not an outer approximation has no mechanism, no
        convexity and no trust region, so a value given for one of them would go
        nowhere. Leaving them at their defaults is how such a master is named;
        setting one is a contradiction, and it is refused here rather than
        dropped silently on the way to a master that never sees it.

        What counts as *set* is a value differing from the default, which is all
        a dataclass can tell: passing a default explicitly is indistinguishable
        from not passing it, and is dropped rather than refused.

        Raises:
            ValueError: When the master does not declare a setting that was set.
        """
        declared = set(_get_settings_class(self.master_algo_name).model_fields)
        defaults = {field.name: field.default for field in fields(self)}
        refused = {
            name: term
            for name, term in self.MASTER_TERMS.items()
            if term not in declared and getattr(self, name) != defaults[name]
        }
        if "max_step" not in declared:
            refused.update({
                name: "max_step"
                for name in (
                    "trust_region_metric",
                    "trust_region_anchor",
                    "trust_region_schedule",
                )
                if getattr(self, name) != defaults[name]
            })

        if refused:
            named = ", ".join(
                f"{name!r} ({term!r})" for name, term in sorted(refused.items())
            )
            msg = (
                f"The algorithm {self.master_algo_name!r} of the master problem does "
                f"not take {named}; a master that is not an outer approximation is "
                "configured by 'master_algo_settings', under the names it declares."
            )
            raise ValueError(msg)

    def to_master_settings(self, radius: int | None = None) -> dict[str, Any]:
        """Return the settings of the master problem.

        For an outer approximation, the settings this class names are translated
        into the master's own terms, the mechanism deciding which of the two
        constants is passed and which is switched off, so that the two can never
        be active at once. For any other master, none of them is: it is driven by
        :attr:`.master_algo_settings` alone. ``max_iter`` and ``ub_tol`` are sent
        under those names or not at all, so a master calling its iteration count
        or its tolerance anything else takes them from
        :attr:`.master_algo_settings` like the rest.

        Args:
            radius: The radius of the trust region, overriding
                :attr:`.trust_region_radius`. Used by the encodings whose
                distance counts something other than design variables.

        Returns:
            The settings of the master problem.
        """
        settings = self._to_outer_approximation_settings(radius)
        declared = set(_get_settings_class(self.master_algo_name).model_fields)
        settings = {name: value for name, value in settings.items() if name in declared}
        settings.update(self.master_algo_settings)
        return settings


def triangular_levels(n_probes: int) -> int | None:
    """Return the number of radii of a triangular design of some probes.

    Args:
        n_probes: The number of probes.

    Returns:
        The number $m$ such that ``n_probes`` is $m(m+1)/2$, or ``None`` when
        ``n_probes`` is not a triangular number.
    """
    levels = 0
    while levels * (levels + 1) // 2 < n_probes:
        levels += 1

    return levels if levels * (levels + 1) // 2 == n_probes else None


def triangular_assignment(n_probes: int, probe: int) -> tuple[int, int, int]:
    """Return the radius and the rung of a probe of a triangular design.

    The probes go by increasing radius, and by increasing rung at a radius, so
    that the last probe is the widest radius at the top rung, the conservative
    end where a solve made outside the probing loop belongs.

    Args:
        n_probes: The number of probes, a triangular number.
        probe: The index of the probe.

    Returns:
        The index of the radius, from the tightest, the index of the rung, from
        the lowest, and the number $m$ of radii, which is also that of rungs.
    """
    levels = triangular_levels(n_probes) or 1
    probe = min(max(probe, 0), levels * (levels + 1) // 2 - 1)
    radius = 0
    while (radius + 1) * (radius + 2) // 2 <= probe:
        radius += 1

    return radius, probe - radius * (radius + 1) // 2, levels


@dataclass(kw_only=True)
class SweptBoxSubdivisionSettings(BaseBoxSubdivisionSettings):
    r"""The settings of a run that **sweeps** the convexity instead of choosing it.

    The convexity is the one quantity of this method with no value that
    transfers between problems, and this is the entry point that does not ask
    for one. The master probes a ladder of convexity values across the parallel
    points it already spends on trust-region radii, the low rungs proposing the
    box next door and the high rungs the box across the design space, and
    redeploys a rung higher every probe that proposes nothing new.

    **The sweep is the master's**, so this names no master: it drives the one
    that implements it, under its own settings ``convexity_sweep_points`` and
    ``convexity_sweep_max``. There is nothing to pass through either, since the
    parameters of the master are chosen here rather than supplied:

    :attr:`.n_parallel_points`
        the probes *and* the rungs. A probe per rung is the whole construction,
        so the two are one number rather than two that can disagree; a single
        probe is given the top rung, the conservative end, since there is no
        ladder to span.

    :attr:`.max_value`
        the top of the ladder, or zero to read it off the objective as the run
        observes it, lifted by a decade of headroom.

    What is **not** here is as much of the point as what is: no convexity
    margin, no convexification constant, and no master to name. Those live on
    :class:`.BoxSubdivisionSettings`, which is the general construction, and
    supplying one alongside a sweep is the contradiction this split removes.
    """

    max_value: float = 0.0
    """The upper bound of the ladder, or zero to read it off the objective.

    Zero asks the master for the bound the run observes, the spread of the
    objective over the boxes already solved, lifted by :data:`.HEADROOM`. That
    spread is a lower estimate of the spread over the design space, and reading
    it literally is circular, which is what the headroom answers.
    """

    headroom: float = 0.0
    """The factor lifting the observed spread to the upper bound of the ladder.

    Zero takes :data:`.HEADROOM`. Used only where :attr:`.max_value` is zero,
    and only where the master does not sweep the convexity itself, see
    :data:`.MASTER_SWEEPS_CONVEXITY`.
    """

    probe_design: str = "paired"
    """How the probes of an iteration combine trust-region radii and rungs.

    ``"paired"`` gives probe $k$ the $k$-th radius of the master and the $k$-th
    rung of a ladder of as many rungs as probes, so that the tight region goes
    with the raw cuts and the wide region with the dominated ones.

    ``"triangular"`` decouples the two ladders: with $m$ radii and $m$ rungs,
    radius $i$, from the tightest, is probed at rungs $0$ to $i$, so that the
    wide regions are probed both with the raw cuts and with the dominated ones,
    and the tight regions only with the raw cuts. The number of probes is then
    the triangular number $m(m+1)/2$. With the Hamming metric of the trust
    region, the radii are distinct integers where the interval they span holds
    enough of them, since radii with the same integer part bound the same boxes.

    Any design but ``"paired"`` requires the convexity to be swept from outside
    the master, see :data:`.MASTER_SWEEPS_CONVEXITY`.
    """

    radius_span: float = 0.0
    """The ratio of the widest radius of an iteration to its tightest.

    Zero keeps the spread of the master, a ratio of two. Used only by the
    triangular design, whose radii are then spread over
    ``geomspace(max(R / radius_span, R_min), R)``.
    """

    master_time_limit: int = 0
    """The time limit of each mixed-integer solve of the master, in milliseconds.

    Zero for none. At the limit, the master takes the best box the solver has
    found, which is then no longer proved optimal for the cut model.
    """

    master_milp_solver: str = "cbc"
    """The solver of the mixed-integer problems of the master.

    ``"cbc"``, through OR-Tools, or ``"highs"``, through SciPy.
    """

    master_node_limit: int = 0
    """The node limit of each mixed-integer solve of the master, or zero for none.

    Unlike a time limit, it gives the same search on any machine. Only HiGHS
    takes it, so it requires :attr:`.master_milp_solver` to be ``"highs"``.
    """

    def __post_init__(self) -> None:
        """Check the settings.

        Raises:
            ValueError: When the upper bound is negative, on top of what
                :meth:`.BaseBoxSubdivisionSettings.__post_init__` refuses.
        """
        super().__post_init__()

        if self.master_milp_solver not in {"cbc", "highs"}:
            msg = (
                "The solver of the master must be 'cbc' or 'highs'; "
                f"got {self.master_milp_solver!r}."
            )
            raise ValueError(msg)

        if self.master_node_limit < 0 or (
            self.master_node_limit and self.master_milp_solver != "highs"
        ):
            msg = (
                "The node limit of the master must be positive, or zero for none, "
                "and only HiGHS takes one; "
                f"got {self.master_node_limit} with {self.master_milp_solver!r}."
            )
            raise ValueError(msg)

        if self.master_time_limit < 0:
            msg = (
                "The time limit of the master must be positive, or zero for none; "
                f"got {self.master_time_limit}."
            )
            raise ValueError(msg)

        if self.headroom < 0.0 or self.radius_span < 0.0:
            msg = (
                "The headroom and the radius span must be positive, or zero for "
                f"the defaults; got {self.headroom} and {self.radius_span}."
            )
            raise ValueError(msg)

        if self.probe_design not in {"paired", "triangular"}:
            msg = (
                "The probe design must be 'paired' or 'triangular'; "
                f"got {self.probe_design!r}."
            )
            raise ValueError(msg)

        if MASTER_SWEEPS_CONVEXITY and (
            self.probe_design != "paired" or self.radius_span or self.headroom
        ):
            # These shape the ladder the driver builds, and a master sweeping
            # on its own builds its own: they would be silently ignored.
            msg = (
                "The probe design, the radius span and the headroom apply only "
                "where the convexity is swept from outside the master, and this "
                "master sweeps it itself."
            )
            raise ValueError(msg)

        if (
            self.probe_design == "triangular"
            and triangular_levels(self.n_parallel_points) is None
        ):
            msg = (
                "The triangular design needs a triangular number of probes, "
                f"such as 3, 6, 10 or 15; got {self.n_parallel_points}."
            )
            raise ValueError(msg)

        if self.max_value < 0.0:
            msg = (
                "The upper bound of the sweep must be positive, or zero to read "
                f"it off the objective; got {self.max_value}."
            )
            raise ValueError(msg)

        _check_the_master_can_solve_it(self.master_algo_name)
        _check_settings_names(
            self.master_algo_name, self.to_master_settings(), "master problem"
        )

    @property
    def master_algo_name(self) -> str:
        """The name of the algorithm solving the master problem.

        The sweep is implemented in the master, so this entry point drives that
        master rather than one of the caller's choosing. A master to name, and
        settings to pass it, are what :class:`.BoxSubdivisionSettings` is for.
        """
        return MASTER_ALGO_NAME

    @property
    def convexity_value(self) -> float | None:
        """The value the mechanism takes before the ladder is there.

        The **top rung** of a bounded sweep, which is what the master uses in the
        first iterations, before it has solved enough boxes to have a ladder at
        all, and what a master predating the sweep uses throughout. The tuning
        says an over-large margin costs sub-problems rather than quality, so the
        conservative end is where a lone value belongs.

        An unbounded sweep has no such value: its bound is the spread of the
        objective, which the run has not measured yet, so the master keeps
        whatever it uses by default until :meth:`.create_sweep` can compute one.
        """
        return self.max_value or None

    @contextmanager
    def drive_the_master(self) -> Iterator[None]:
        """Sweep the convexity from outside a master that does not sweep.

        Where :data:`.MASTER_SWEEPS_CONVEXITY` is ``True`` the master varies the
        setting itself and this yields as the base does. Where it is ``False``,
        leaving the master to its own value would leave it at zero, which is a
        run with its cuts unguarded rather than a run without a sweep, so the
        ladder is driven around its mixed-integer solve instead; see
        :mod:`~gemseo_box_subdivision._convexity_sweep_driver`.

        Yields:
            Nothing.
        """
        with super().drive_the_master():
            if MASTER_SWEEPS_CONVEXITY:
                yield
                return

            # Imported here: it patches the master, which nothing else needs, and
            # both it and the patching go when the master ships the sweep.
            from gemseo_box_subdivision._convexity_sweep_driver import drive_the_sweep  # noqa: PLC0415

            with drive_the_sweep(self):
                yield

    def master_settings_the_run_needs(self) -> dict[str, Any]:
        """Return the sweep, which a run configuring its own master still needs.

        The sweep is what this entry point is, so a swept run reaching the master
        without it solves at the master's own convexity, which is zero: the sweep
        is what the run needs of its master rather than one of the settings a
        caller overrides. Where the master does not sweep there is nothing to
        pass, :meth:`.drive_the_master` applying the ladder around its solves
        instead; where it does, the two settings carrying the sweep are what must
        reach it whichever way the run is executed.

        Returns:
            The settings a caller configuring the master does not override.
        """
        if not MASTER_SWEEPS_CONVEXITY:
            return {}

        return {
            "convexity_sweep_points": self.n_parallel_points,
            "convexity_sweep_max": self.max_value,
        }

    def create_sweep(
        self, observed_scale: float = 0.0, n_points: int = 0
    ) -> ConvexitySweep | None:
        """Return the ladder this run asks for.

        This is the only place a ladder is built, so that the rungs are never
        counted twice: the driver passes the probes the master actually runs,
        which is what a probe per rung means, and a caller with no master to ask
        gets the probes this run would request of one.

        Args:
            observed_scale: The variation of the objective over the boxes already
                solved, which is the upper bound of a sweep given none. See
                :func:`.objective_scale`.
            n_points: The rungs, which are the probes of the master. Zero takes
                :attr:`.n_parallel_points`, the number this run asks a master
                for, which is what a master left to these settings runs.

        Returns:
            The ladder, or ``None`` when its upper bound is neither given nor
            observed yet.
        """
        # Read from the module, as the driver does, so that a benchmark
        # changing the headroom changes this ladder too.
        headroom = self.headroom or _policy.HEADROOM
        max_value = self.max_value or observed_scale * headroom
        if max_value <= 0.0:
            return None

        return ConvexitySweep(
            convexity_ladder(max_value, n_points or self.n_parallel_points)
        )

    def to_master_settings(self, radius: int | None = None) -> dict[str, Any]:
        """Return the settings of the master problem.

        The sweep is asked for under the master's own two settings, the rungs
        being the parallel points. Against a master predating the sweep, see
        :data:`.MASTER_SWEEPS_CONVEXITY`, those two are not declared and are not
        passed. A bounded sweep is then left with its top rung, the conservative
        end, so it loses the cheap rungs rather than the result; an unbounded one
        has no rung to be left with and gives the master nothing rather than a
        guard of zero, as :attr:`.convexity_value` describes.

        Args:
            radius: The radius of the trust region, overriding
                :attr:`.trust_region_radius`. Used by the encodings whose
                distance counts something other than design variables.

        Returns:
            The settings of the master problem.
        """
        settings = self._to_outer_approximation_settings(radius, swept=True)
        if self.master_time_limit:
            settings["time_limit_milliseconds"] = self.master_time_limit
        if self.master_milp_solver == "highs":
            settings["scipy"] = True
        if self.master_node_limit:
            settings["node_limit"] = self.master_node_limit
        if MASTER_SWEEPS_CONVEXITY:
            settings["convexity_sweep_points"] = self.n_parallel_points
            settings["convexity_sweep_max"] = self.max_value

        return settings


@dataclass(kw_only=True)
class SurrogateBoxSubdivisionSettings(BaseBoxSubdivisionSettings):
    r"""The settings of a run whose master learns the values of the boxes.

    The master fits a Gaussian process to the values of the boxes solved, over
    their interval indices, and solves next the boxes minimizing its lower
    confidence bound; see :mod:`~gemseo_box_subdivision._surrogate_master`. No
    quantity in the units of the objective has to be chosen, and neither the
    slopes of the values nor a trust region is used, so that the settings of the
    outer approximation do not apply and are refused.

    A run stops after :attr:`.max_iter` iterations, or once every box is solved.
    An iteration solves :attr:`.n_parallel_points` boxes, the first one solving
    the initial boxes instead.

    Boxes without feasible design are not supported: a constraint declared with
    ``main_level=True`` requires the outer approximation, that is
    :class:`.BoxSubdivisionSettings` or :class:`.SweptBoxSubdivisionSettings`.
    So does the multi-resolution encoding, whose digits are not ordered.
    """

    max_iter: int = 35
    """The number of iterations of the master.

    With the default settings, this solves about 150 boxes, the number the
    benchmark solves in ten and twenty variables.
    """

    sub_problem_max_iter: int = 10
    """The number of iterations of each sub-problem.

    The boxes only have to be compared, so that a few iterations are enough; the
    best design is then improved by a local optimization over the whole design
    space, see :meth:`.BoxSubdivisionScenario.get_best_design`.
    """

    stall_before_stop: int = 1_000_000
    """The iterations without improvement after which the master stops.

    The default never stops the run before :attr:`.max_iter`.
    """

    n_initial_covers: int = 2
    """The number of covers of the intervals by the initial boxes.

    With ten intervals per component, a cover is made of ten boxes visiting each
    interval of each component once.
    """

    max_confidence_weight: float = 3.0
    """The largest weight of the standard deviation in the confidence bound.

    The weights of the probes of an iteration are spread from zero, for the first
    one, to this value, for the last one.
    """

    compute_sensitivities: bool = False
    """Whether to compute the sensitivity of the value of each box solved.

    The surrogate does not use it, and it costs a gradient per box. It is needed
    by :func:`.read_solved_boxes`, for the hierarchical subdivision.
    """

    _UNUSED: ClassVar[tuple[str, ...]] = (
        "mechanism",
        "adaptive_correction",
        "stall_before_shrink",
        "trust_region_radius",
        "trust_region_metric",
        "trust_region_anchor",
        "trust_region_schedule",
        "tolerance",
    )
    """The settings of the outer approximation, which this master does not use."""

    def __post_init__(self) -> None:
        """Check the settings.

        Raises:
            ValueError: When a setting of the outer approximation is set, when
                the number of covers is not positive, or when the weight is
                negative.
        """
        super().__post_init__()

        defaults = {field.name: field.default for field in fields(self)}
        if used := [n for n in self._UNUSED if getattr(self, n) != defaults[n]]:
            msg = (
                f"The surrogate master does not use {used}, which are settings of "
                "the outer approximation; use BoxSubdivisionSettings or "
                "SweptBoxSubdivisionSettings to set them."
            )
            raise ValueError(msg)

        if self.n_initial_covers < 1:
            msg = f"n_initial_covers must be positive; got {self.n_initial_covers}."
            raise ValueError(msg)

        if self.max_confidence_weight < 0.0:
            msg = (
                "max_confidence_weight must not be negative; "
                f"got {self.max_confidence_weight}."
            )
            raise ValueError(msg)

        _check_settings_names(
            self.master_algo_name, self.to_master_settings(), "master problem"
        )

    @property
    def master_algo_name(self) -> str:
        """The name of the algorithm solving the master problem.

        The surrogate replaces the choice of the boxes in the loop of the outer
        approximation, so that this names the algorithm providing the loop.
        """
        return MASTER_ALGO_NAME

    @property
    def convexity_value(self) -> None:
        """The value of the convexity setting: the master has none."""
        return None

    @contextmanager
    def drive_the_master(self) -> Iterator[None]:
        """Choose the boxes with the surrogate.

        Yields:
            Nothing.
        """
        from gemseo_box_subdivision._surrogate_master import surrogate_master  # noqa: PLC0415

        with surrogate_master(self.n_initial_covers, self.max_confidence_weight):
            yield

    def master_settings_the_run_needs(self) -> dict[str, Any]:
        """Return what the loop of the master needs whatever a caller overrides.

        Returns:
            The settings a caller configuring the master does not override.
        """
        return {
            "gradient_free": not self.compute_sensitivities,
            # Boxes of close values are no sign of convergence: this disables the
            # tolerances of GEMSEO on the last points of the master.
            "stop_crit_n_x": NO_TOLERANCE_WINDOW,
        }

    def to_master_settings(self, radius: int | None = None) -> dict[str, Any]:  # noqa: ARG002
        """Return the settings of the master problem.

        Args:
            radius: Ignored, there is no trust region.

        Returns:
            The settings of the master problem.
        """
        return {
            "max_iter": self.max_iter,
            "number_of_parallel_points": self.n_parallel_points,
            "upper_bound_stall": self.stall_before_stop,
            **self.master_settings_the_run_needs(),
        }


def _check_the_master_can_solve_it(algo_name: str) -> None:
    """Check that an algorithm can solve the master problem at all.

    Two things are asked of it, and a master failing either would fail in the
    middle of a run rather than where it is named.

    The master chooses a box, and a box is a one-hot assignment of binaries, so
    the master problem is a **relaxable mixed-integer non-linear** one whatever
    the algorithm solving it: the cuts and the convexification make it non-linear,
    and its continuous relaxation is what the outer approximation solves before
    recovering the integers from it. Relaxing is therefore the method working, not
    a solver falling short — but an algorithm that cannot hold an integer variable
    has no integers to recover and returns the relaxation itself, which is not a
    box. That is refused where the master is named rather than at the first
    iteration.

    Args:
        algo_name: The name of the algorithm.

    Raises:
        ValueError: When the algorithm does not handle integer variables.
    """
    factory = OptimizationLibraryFactory()
    if not factory.is_available(algo_name):
        msg = (
            f"The optimization algorithm {algo_name!r} is not available; "
            f"the available ones are {sorted(factory.algorithms)}."
        )
        raise ValueError(msg)

    library = factory.get_class(factory.algo_names_to_libraries[algo_name])
    description = library.ALGORITHM_INFOS[algo_name]
    if not description.handle_integer_variables:
        msg = (
            f"The algorithm {algo_name!r} of the master problem does not handle "
            "integer variables, so it returns the relaxation rather than a box; "
            "the master problem is a relaxable mixed-integer non-linear one "
            "whatever solves it."
        )
        raise ValueError(msg)

    if description.for_linear_problems:
        msg = (
            f"The algorithm {algo_name!r} of the master problem solves linear "
            "problems only, and the master problem is a relaxable mixed-integer "
            "**non-linear** one: the cuts and the convexification are what make "
            "it so. GEMSEO would refuse it in the middle of the run."
        )
        raise ValueError(msg)


def _get_settings_class(algo_name: str) -> type[BaseAlgorithmSettings]:
    """Return the class of the settings of an optimization algorithm.

    Args:
        algo_name: The name of the algorithm, as the GEMSEO factory knows it.

    Returns:
        The class of its settings.

    Raises:
        ValueError: When no optimization algorithm goes by that name.
    """
    factory = OptimizationLibraryFactory()
    if not factory.is_available(algo_name):
        msg = (
            f"The optimization algorithm {algo_name!r} is not available; "
            f"the available ones are {sorted(factory.algorithms)}."
        )
        raise ValueError(msg)

    library = factory.get_class(factory.algo_names_to_libraries[algo_name])
    return library.ALGORITHM_INFOS[algo_name].Settings


def _check_settings_names(
    algo_name: str, settings: Mapping[str, Any], level: str
) -> None:
    """Check that an algorithm takes every setting it is given.

    The names are checked here so that a setting of one algorithm passed to
    another is refused where it is written, rather than in the middle of a run.

    Args:
        algo_name: The name of the algorithm.
        settings: The settings it is to be given.
        level: The level of the method it solves, for the error message.

    Raises:
        ValueError: When the algorithm does not take one of the settings.
    """
    unknown = set(settings) - set(_get_settings_class(algo_name).model_fields)
    if unknown:
        msg = (
            f"The algorithm {algo_name!r} of the {level} does not take "
            f"the following settings: {sorted(unknown)}."
        )
        raise ValueError(msg)


def _check_sub_problem_settings_model(algo_name: str) -> None:
    """Check that the settings of an algorithm select that very algorithm.

    A settings model carries the name of the algorithm it selects, and it is that
    name, not the one asked for here, that the ``Benders`` formulation executes.
    The two differ for an algorithm whose plugin declares them inconsistently, in
    which case naming it would silently run something else.

    Args:
        algo_name: The name of the algorithm.

    Raises:
        ValueError: When the settings of the algorithm select another one.
    """
    selected = _get_settings_class(algo_name)._TARGET_CLASS_NAME
    if selected != algo_name:
        msg = (
            f"The settings of the algorithm {algo_name!r} select {selected!r} "
            "instead, so the sub-problems would be solved by another algorithm "
            "than the one named; this is a defect of the plugin providing it."
        )
        raise ValueError(msg)
