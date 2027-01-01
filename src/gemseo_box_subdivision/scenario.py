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
r"""A scenario solving a problem by subdividing its design space.

Composing a run by hand means chaining the mapping before the objective, building
the design space from the *same* subdivision, naming the one-hot variables of the
master, choosing the formulation and sizing the trust region. None of those is a
decision: they are invariants, and every one of them is a way to get a silently
wrong run.

:class:`.BoxSubdivisionScenario` owns them. What it leaves to the caller is what
the measurements say actually matters: **which variables to subdivide and how
finely**, and the **convexity margin**, which is in the units of the objective
and transfers between problems no better than a length does.
"""

from __future__ import annotations

from logging import getLogger
from types import MappingProxyType
from typing import TYPE_CHECKING
from typing import Any

from gemseo.core.chains.chain import MDOChain
from gemseo.scenarios.mdo_scenario import MDOScenario
from gemseo.settings.formulations import DisciplinaryOpt_Settings
from gemseo_bilevel_outer_approximation.disciplines.scenario_adapters.mdo_scenario_adapter_benders import (  # noqa: E501
    MDOScenarioAdapterBenders,
)
from numpy import atleast_1d

from gemseo_box_subdivision import _secant_fix
from gemseo_box_subdivision._box_memory import BoxMemory
from gemseo_box_subdivision._box_memory import create_recording_adapter_class
from gemseo_box_subdivision._fitted_master import fitted_master
from gemseo_box_subdivision._master_fixes import master_fixes
from gemseo_box_subdivision.constraints import guard_renamed_constraints
from gemseo_box_subdivision.design_spaces import create_box_design_space
from gemseo_box_subdivision.design_spaces import create_normalized_box_design_space
from gemseo_box_subdivision.diagnostics import log_margin_report
from gemseo_box_subdivision.disciplines.box_constraint import BoxConstraint
from gemseo_box_subdivision.disciplines.box_mapping import BoxMapping
from gemseo_box_subdivision.disciplines.couplings import (
    keep_every_mda_couplings_internal,
)
from gemseo_box_subdivision.disciplines.multi_resolution_mapping import (
    MultiResolutionMapping,
)
from gemseo_box_subdivision.disciplines.scenario_adapters.box_start import (
    create_box_start_adapter_class,
)
from gemseo_box_subdivision.settings import FITTED
from gemseo_box_subdivision.settings import BaseBoxSubdivisionSettings
from gemseo_box_subdivision.settings import BoxSubdivisionSettings
from gemseo_box_subdivision.settings import SurrogateBoxSubdivisionSettings
from gemseo_box_subdivision.subdivisions.box import BoxSubdivision
from gemseo_box_subdivision.subdivisions.multi_resolution import MultiResolution

if TYPE_CHECKING:
    from collections.abc import Iterable
    from collections.abc import Mapping
    from collections.abc import Sequence

    from gemseo.algos.design_space import DesignSpace
    from gemseo.core.discipline import Discipline
    from numpy import ndarray

LOGGER = getLogger(__name__)

FORMULATIONS: tuple[str, ...] = ("normalized", "constraint")
"""The two ways of confining a sub-problem to its box."""


class BoxSubdivisionScenario(MDOScenario):
    r"""A scenario exploring a design space by subdividing it into boxes.

    It is an ordinary GEMSEO scenario, executed the same way:

    .. code-block:: python

        scenario = BoxSubdivisionScenario(
            [objective_discipline], "f", design_space, n_subdivisions=10
        )
        scenario.execute()

    Executing it without arguments uses the settings it was built with, so the
    master of the outer approximation never has to be configured by hand. Passing
    settings explicitly overrides them, as for any scenario.

    The algorithm of each of the two levels, and its settings, come from
    :class:`.BoxSubdivisionSettings`: the master from
    :attr:`~.BoxSubdivisionSettings.master_algo_name` and
    :attr:`~.BoxSubdivisionSettings.master_algo_settings`, each sub-problem from
    :attr:`~.BoxSubdivisionSettings.sub_problem_algo_name` and
    :attr:`~.BoxSubdivisionSettings.sub_problem_algo_settings`.

    The four constructions share this one entry point:

    - a **flat** subdivision, the default;
    - **subdividing some variables only**, by passing a mapping of
      ``n_subdivisions`` whose keys are the variables to subdivide, or by naming
      them in ``variable_names``;
    - the **multi-resolution encoding**, by asking for more than one ``level``;
    - the box as a **constraint** of the sub-problem rather than its bounds, by
      asking for the ``"constraint"`` formulation.
    """

    subdivision: BoxSubdivision | MultiResolution
    """The subdivision of the design space the scenario explores."""

    box_settings: BaseBoxSubdivisionSettings
    """The settings of the run."""

    def __init__(
        self,
        disciplines: Sequence[Discipline],
        objective_name: str,
        design_space: DesignSpace,
        n_subdivisions: int | Mapping[str, int] = 10,
        variable_names: Iterable[str] = (),
        levels: int = 1,
        formulation: str = "normalized",
        weights: Mapping[str, ndarray] = MappingProxyType({}),
        settings: BaseBoxSubdivisionSettings | None = None,
        scenario_adapter_cls: type[MDOScenarioAdapterBenders] | None = None,
        name: str = "",
    ) -> None:
        """
        Args:
            disciplines: The disciplines computing the objective, and the
                constraints if any. The mapping of the boxes is chained in front
                of them, so they keep receiving the design variables under their
                own names. **They are chained**, and a chain evaluates each of
                them once in order, so a *coupled* problem is posed by building
                its MDA and handing that over among them; the couplings of such
                an MDA are then internal to the chain, which
                :func:`.keep_couplings_internal` is what makes true.
            objective_name: The name of the objective output.
            design_space: The design space of the original problem.
            n_subdivisions: The number of subdivisions of every subdivided
                variable, or a mapping of the number of subdivisions of each.
                **A mapping also selects the variables to subdivide**, its keys
                being those variables, so that subdividing two variables of five
                finely is one argument rather than two. With ``levels`` above
                one this is the branching of a level.
            variable_names: The variables to subdivide, when
                ``n_subdivisions`` is a single number. If empty, subdivide every
                variable of the design space. Ignored when ``n_subdivisions``
                is a mapping, which names them itself.
            levels: The number of levels of the multi-resolution encoding. One,
                the default, is the flat subdivision. Above one, a box is chosen
                by one categorical variable per level, which reaches a
                resolution of ``n_subdivisions ** levels`` for ``levels`` times
                the binaries of a single level.
            formulation: ``"normalized"``, the recommended one, in which the
                sub-problem is written in the normalized variables of its box,
                or ``"constraint"``, in which the box is a constraint of the
                sub-problem.
            weights: The weights of the subdivisions of each variable, which set
                the distance the trust region of the master measures. If empty,
                weigh every subdivision alike, so that the distance is the
                number of components a candidate changes. This is the metric the
                measurements support; the alternative exists to be swept.
            settings: The settings of the run, which select the master:
                :class:`.SurrogateBoxSubdivisionSettings` for the surrogate of the
                values of the boxes, :class:`.BoxSubdivisionSettings` for the
                outer approximation with a given convexity, or with the fitted
                cuts where ``adaptive_correction`` is ``"fitted"``, or
                :class:`.SweptBoxSubdivisionSettings` for the outer approximation
                with a swept convexity. If ``None``, use the fitted cuts where they
                apply; the defaults of :class:`.BoxSubdivisionSettings`, the
                classic outer approximation, with several levels or with weights;
                and those of :class:`.SurrogateBoxSubdivisionSettings` with the
                constraint formulation, unless a constraint is declared with
                ``main_level=True``, which needs the classic outer approximation.
            scenario_adapter_cls: The adapter running the sub-problem of a box,
                which is where its **starting point** is decided. If ``None``,
                start each sub-problem at the center of its box, which is the
                policy every measurement here was taken with. Pass a class of
                your own when the center of a box is not a point your problem
                can be evaluated at: a local solver started at a point its
                disciplines reject returns that point unchanged, and the master
                then cuts on a value that was never computed.
            name: The name of the scenario.

        Raises:
            ValueError: When the formulation is unknown, or when the
                multi-resolution encoding is asked for together with the
                constraint formulation or the surrogate master, which it does
                not support.
        """  # noqa: D205, D212
        self.__has_default_settings = settings is None
        if settings is None:
            if levels > 1 or weights:
                # The two other masters need ordered intervals, and have no trust
                # region for the weights to measure.
                settings = BoxSubdivisionSettings()
            elif formulation == "constraint":
                # The fitted cuts use the position in the box.
                settings = SurrogateBoxSubdivisionSettings()
            else:
                settings = BoxSubdivisionSettings(adaptive_correction=FITTED)
        elif levels > 1 and isinstance(settings, SurrogateBoxSubdivisionSettings):
            msg = (
                "The surrogate master does not support the multi-resolution "
                "encoding; use BoxSubdivisionSettings or "
                "SweptBoxSubdivisionSettings."
            )
            raise ValueError(msg)

        self.box_settings = settings
        self.__original_design_space = design_space
        # The disciplines are collapsed into one chain, which would otherwise
        # ask an MDA for the derivatives of its couplings with respect to
        # themselves; inside a chain those couplings are internal.
        disciplines = keep_every_mda_couplings_internal(disciplines)
        if formulation not in FORMULATIONS:
            msg = (
                f"The formulation must be one of {list(FORMULATIONS)}; "
                f"got {formulation!r}."
            )
            raise ValueError(msg)

        names = _subdivided_names(design_space, n_subdivisions, variable_names)
        if levels > 1:
            if self.__is_fitted:
                msg = "The fitted cuts do not support the multi-resolution encoding."
                raise ValueError(msg)

            if formulation == "constraint":
                msg = (
                    "The multi-resolution encoding supports the normalized "
                    "formulation only."
                )
                raise ValueError(msg)

            self.__init_multi_resolution(
                disciplines,
                objective_name,
                design_space,
                n_subdivisions,
                names,
                levels,
                scenario_adapter_cls,
                name,
            )
            guard_renamed_constraints(self.formulation)
            return

        self.subdivision = BoxSubdivision.from_design_space(
            design_space, n_subdivisions, names
        )
        # The names the master optimizes over are the one-hot variables of the
        # subdivision, never a literal: they follow the design space.
        settings_of_formulation: dict[str, Any] = {
            "formulation_name": "Benders",
            "main_problem_design_variables": list(
                self.subdivision.get_one_hot_names({}).values()
            ),
            "sub_problem_algo_settings": (
                self.box_settings.create_sub_problem_settings_model()
            ),
            "sub_problem_formulation_settings": DisciplinaryOpt_Settings(),
        }
        if scenario_adapter_cls is not None:
            settings_of_formulation["scenario_adapter_cls"] = scenario_adapter_cls

        if self.__is_fitted:
            if formulation != "normalized":
                msg = "The fitted cuts support the normalized formulation only."
                raise ValueError(msg)

            if weights:
                msg = "The fitted cuts do not support weights."
                raise ValueError(msg)

            settings_of_formulation["scenario_adapter_cls"] = (
                create_recording_adapter_class(
                    scenario_adapter_cls or MDOScenarioAdapterBenders,
                    BoxMemory(self.subdivision),
                )
            )

        if formulation == "normalized":
            # The mapping is chained *before* the objective, so the sub-problem
            # solves for the normalized variables while the disciplines keep
            # receiving the design variables.
            super().__init__(
                [MDOChain([BoxMapping(self.subdivision), *disciplines])],
                objective_name,
                create_normalized_box_design_space(
                    self.subdivision, design_space, weights=weights
                ),
                name=name,
                **settings_of_formulation,
            )
        else:
            super().__init__(
                [*disciplines, BoxConstraint(self.subdivision)],
                objective_name,
                create_box_design_space(
                    self.subdivision, design_space, weights=weights
                ),
                name=name,
                **{
                    "scenario_adapter_cls": create_box_start_adapter_class(
                        self.subdivision
                    ),
                    **settings_of_formulation,
                },
            )
            # The box is enforced by a constraint of the sub-problem, which the
            # formulation only knows about once it is declared.
            self.formulation.add_constraint(BoxConstraint.DEFAULT_OUTPUT_NAME)

        # A constraint the sub-problem adapter cannot linearize is refused where
        # it is written, rather than as a KeyError several master iterations in.
        guard_renamed_constraints(self.formulation)

    def __init_multi_resolution(
        self,
        disciplines: Sequence[Discipline],
        objective_name: str,
        design_space: DesignSpace,
        branching: int | Mapping[str, int],
        names: tuple[str, ...],
        levels: int,
        scenario_adapter_cls: type[MDOScenarioAdapterBenders] | None,
        name: str,
    ) -> None:
        """Build the scenario of a multi-resolution encoding.

        Args:
            disciplines: The disciplines computing the objective.
            objective_name: The name of the objective output.
            design_space: The design space of the original problem.
            branching: The number of subdivisions of a component at each level.
            names: The variables to subdivide.
            levels: The number of levels.
            scenario_adapter_cls: The adapter running the sub-problem of a box,
                or ``None`` to use the default one.
            name: The name of the scenario.

        Raises:
            ValueError: When the branching differs between variables, which this
                encoding does not support.
        """
        if not isinstance(branching, int):
            values = {branching[variable_name] for variable_name in names}
            if len(values) > 1:
                msg = (
                    "The multi-resolution encoding needs the same branching for "
                    f"every variable; got {sorted(values)}."
                )
                raise ValueError(msg)

            branching = values.pop()

        self.subdivision = MultiResolution(
            {n: design_space.get_lower_bounds([n]) for n in names},
            {n: design_space.get_upper_bounds([n]) for n in names},
            branching,
            levels,
        )
        super().__init__(
            [MDOChain([MultiResolutionMapping(self.subdivision), *disciplines])],
            objective_name,
            # The run starts from the box of the initial design, as with the flat
            # encoding, and from the central one where the design space has none.
            self.subdivision.create_design_space(
                design_space, design_space.get_current_value(as_dict=True)
            ),
            name=name,
            formulation_name="Benders",
            main_problem_design_variables=[
                self.subdivision.get_one_hot_name(variable_name, level)
                for variable_name in names
                for level in range(1, levels + 1)
            ],
            sub_problem_algo_settings=(
                self.box_settings.create_sub_problem_settings_model()
            ),
            sub_problem_formulation_settings=DisciplinaryOpt_Settings(),
            **(
                {}
                if scenario_adapter_cls is None
                else {"scenario_adapter_cls": scenario_adapter_cls}
            ),
        )

    @property
    def __is_fitted(self) -> bool:
        """Whether the cuts of the master are fitted to the sub-problems."""
        return self.box_settings.adaptive_correction == FITTED

    def __check_the_surrogate_applies(self) -> None:
        """Leave a problem with infeasible boxes to the outer approximation.

        Raises:
            ValueError: When the surrogate master was asked for and a constraint
                is declared at the main level.
        """
        problem = self.formulation.optimization_problem
        if not isinstance(self.box_settings, SurrogateBoxSubdivisionSettings) or not (
            len(problem.constraints)
        ):
            return

        if not self.__has_default_settings:
            msg = (
                "The surrogate master does not support boxes without feasible "
                "design, which 'main_level=True' declares; use "
                "BoxSubdivisionSettings or SweptBoxSubdivisionSettings."
            )
            raise ValueError(msg)

        LOGGER.info(
            "A constraint is declared at the main level: the master is the outer "
            "approximation, with the default BoxSubdivisionSettings."
        )
        self.box_settings = BoxSubdivisionSettings()
        self.formulation.sub_problem_scenario_adapter.scenario.set_algorithm(
            self.box_settings.create_sub_problem_settings_model()
        )

    def get_best_design(self) -> dict[str, ndarray]:
        """Return the best design found, in the variables of the original problem.

        It is the best result of the sub-problems, a starting point for a local
        optimization over the whole design space.

        Returns:
            The value of each design variable.

        Raises:
            ValueError: When the scenario has not found any feasible design.
        """
        problem = self.formulation.optimization_problem
        name = problem.objective.name
        best = None
        for one_hot, outputs in problem.database.items():
            if (
                name in outputs
                and problem.constraints.is_point_feasible(outputs)
                and (best is None or outputs[name] < best[1][name])
            ):
                best = one_hot, outputs

        if best is None:
            msg = "The scenario has not found any feasible design."
            raise ValueError(msg)

        one_hot, outputs = best
        sub_problem = self.formulation.sub_problem_scenario_adapter.scenario
        data = {
            **problem.design_space.convert_array_to_dict(one_hot.unwrap()),
            **sub_problem.formulation.design_space.convert_array_to_dict(
                atleast_1d(outputs[MDOScenarioAdapterBenders.X_OPT_NAME])
            ),
        }
        names = self.__original_design_space.variable_names
        if any(variable_name not in data for variable_name in names):
            mapping = (
                MultiResolutionMapping
                if isinstance(self.subdivision, MultiResolution)
                else BoxMapping
            )(self.subdivision)
            data.update(mapping.execute(data))

        return {variable_name: data[variable_name] for variable_name in names}

    def execute(self, algo_settings_model: Any = None, **algo_settings: Any) -> None:
        """Execute the scenario.

        Without arguments, run the master named by the settings the scenario was
        built with, with those settings, the radius of the trust region scaled
        where the distance counts something other than design variables: the
        multi-resolution encoding has one one-hot group per level per variable,
        so two whole variables is twice the number of levels.

        Args:
            algo_settings_model: The settings of the master, overriding those of
                the scenario, the model naming the algorithm to execute.
            **algo_settings: The settings of the master, as keyword arguments.

        Returns:
            Whatever a GEMSEO scenario returns.
        """
        try:
            return self.__execute(algo_settings_model, **algo_settings)
        finally:
            # What a margin was doing is only knowable once the run is over,
            # and a run it could not govern is indistinguishable from one it
            # governed well -- which is the whole reason for saying so.
            log_margin_report(self.formulation.optimization_problem)

    def __execute(self, algo_settings_model: Any, **algo_settings: Any) -> None:
        """Execute the scenario, without reporting on the margin.

        Args:
            algo_settings_model: The settings of the master, or ``None``.
            **algo_settings: The settings of the master, as keyword arguments.

        Returns:
            Whatever a GEMSEO scenario returns.
        """
        # Whatever the run supplies its master applies to every execution, not
        # only to the one this class configures: settings given here override
        # what the master is told, never what the run needs of it. The fixes of
        # the master last for the run only, not for the process.
        if (
            isinstance(self.subdivision, MultiResolution)
            and self.box_settings.trust_region_metric == "euclidean"
        ):
            msg = (
                "The Euclidean trust region measures the distance between box "
                "centres, which the digits of a multi-resolution encoding do not "
                "encode; use the Hamming trust region with this encoding."
            )
            raise ValueError(msg)

        self.__check_the_surrogate_applies()
        if self.__is_fitted:
            context = fitted_master(self.formulation.sub_problem_scenario_adapter)
        else:
            context = _secant_fix.correction(self.box_settings.adaptive_correction)
        with master_fixes(), context, self.box_settings.drive_the_master():
            if algo_settings_model is None and not algo_settings:
                radius = None
                if isinstance(self.subdivision, MultiResolution):
                    radius = (
                        self.box_settings.trust_region_radius * self.subdivision.levels
                    )

                # The master is selected by its name rather than by a settings
                # model: a model names the algorithm to execute itself, and the
                # settings of ``OUTER_APPROXIMATION`` name one no library
                # provides, so a model would not run ``master_algo_name``.
                return super().execute(
                    algo_name=self.box_settings.master_algo_name,
                    **self.box_settings.to_master_settings(radius),
                )

            # What the run needs of its master is not among the settings a
            # caller overrides: a swept run reaching the master without its
            # sweep solves at the master's own convexity, which is zero.
            needed = self.box_settings.master_settings_the_run_needs()
            if algo_settings_model is None:
                return super().execute(None, **algo_settings, **needed)

            return super().execute(
                _keeping(algo_settings_model, needed), **algo_settings
            )


def _keeping(algo_settings_model: Any, settings: Mapping[str, Any]) -> Any:
    """Return a settings model carrying what the run needs of its master.

    The model is the caller's, so it is copied rather than changed: a caller
    reusing it for another run is not configuring this one.

    Args:
        algo_settings_model: The settings the caller gave the master.
        settings: What the run needs of it, whatever the caller overrides.

    Returns:
        The settings model, with those settings set on it.

    Raises:
        ValueError: When the model does not declare them, the master it names
            being one that cannot do what the run needs.
    """
    if not settings:
        return algo_settings_model

    declared = type(algo_settings_model).model_fields
    missing = sorted(name for name in settings if name not in declared)
    if missing:
        msg = (
            f"The settings given to the master do not declare {missing}, which "
            "this run needs of it; the algorithm they name cannot run it as "
            "constructed."
        )
        raise ValueError(msg)

    return algo_settings_model.model_copy(update=dict(settings))


def _subdivided_names(
    design_space: DesignSpace,
    n_subdivisions: int | Mapping[str, int],
    variable_names: Iterable[str],
) -> tuple[str, ...]:
    """Return the variables to subdivide.

    A mapping of the number of subdivisions names the variables by its keys,
    which is the natural way of asking for a few of them to be subdivided
    finely; a single number leaves that to ``variable_names``.

    Args:
        design_space: The design space of the original problem.
        n_subdivisions: The number of subdivisions, or of each variable.
        variable_names: The variables to subdivide, for a single number.

    Returns:
        The names of the variables to subdivide.

    Raises:
        ValueError: When a mapping is empty, or names a variable that is not in
            the design space.
    """
    if isinstance(n_subdivisions, int):
        return tuple(variable_names) or tuple(design_space.variable_names)

    names = tuple(n_subdivisions)
    if not names:
        msg = "The mapping of the numbers of subdivisions is empty."
        raise ValueError(msg)

    if unknown := set(names) - set(design_space.variable_names):
        msg = f"The following variables are not in the design space: {sorted(unknown)}."
        raise ValueError(msg)

    return names


def create_box_subdivision_scenario(
    disciplines: Sequence[Discipline],
    objective_name: str,
    design_space: DesignSpace,
    **settings: Any,
) -> BoxSubdivisionScenario:
    """Return a scenario solving a problem by subdividing its design space.

    The factory of :class:`.BoxSubdivisionScenario`, for the ``create_`` idiom of
    GEMSEO. The two are interchangeable.

    Args:
        disciplines: The disciplines computing the objective.
        objective_name: The name of the objective output.
        design_space: The design space of the original problem.
        **settings: The settings of :class:`.BoxSubdivisionScenario`.

    Returns:
        The scenario, ready to execute.
    """
    return BoxSubdivisionScenario(disciplines, objective_name, design_space, **settings)
