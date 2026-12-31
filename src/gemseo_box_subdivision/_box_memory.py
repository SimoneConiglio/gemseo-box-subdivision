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
r"""Keep what the sub-problems of a run computed, and run descents between boxes.

The adapter of the sub-problems returns the optimal value of a box to the master
and forgets the rest. The adapter created here also keeps every value and gradient
of the objective computed in the box, in the coordinates of the unit cube, for the
master to fit its cuts to them, see :mod:`gemseo_box_subdivision._fitted_master`.

It also runs descents without the bounds of the box. The variables of a
sub-problem are the positions $t$ in the box, with the design variables affine in
$t$, so that such a descent is the same sub-problem over
$t_j \in [-i_j, m_j - i_j]$, with $i_j$ the interval of the box and $m_j$ the number
of intervals: its constraints, its algorithm and its outputs are those of any
sub-problem. Its result belongs to the box it ends in.
"""

from __future__ import annotations

from dataclasses import dataclass
from dataclasses import field
from typing import TYPE_CHECKING
from typing import Any

from numpy import array
from numpy import asarray
from numpy import atleast_1d
from numpy import concatenate
from numpy import eye
from numpy import full
from numpy import int64
from numpy import maximum
from numpy import minimum
from numpy import ndarray
from numpy import ones
from numpy import ravel
from numpy import zeros

if TYPE_CHECKING:
    from collections.abc import Mapping

    from gemseo_bilevel_outer_approximation.disciplines.scenario_adapters.mdo_scenario_adapter_benders import (  # noqa: E501
        MDOScenarioAdapterBenders,
    )

    from gemseo_box_subdivision.subdivisions.box import BoxSubdivision

DESCENT_ITERATIONS: int = 1000
"""The maximum number of iterations of a descent without the bounds of a box."""

_VIOLATION = 1e-12
"""The least violation of an infeasible result, for it to rank after the others."""


@dataclass
class Box:
    """The best result known in a box."""

    intervals: ndarray
    """The interval of each variable."""

    value: float
    """The value of the objective, to be minimized."""

    violation: float
    """The violation of the constraints, zero where the result is feasible."""

    position: ndarray
    """The solution in the unit cube."""

    variables: ndarray
    """The solution in the variables of the sub-problem."""

    gradient: ndarray | None
    """The gradient of the objective at the solution, if it was computed."""

    outputs: dict[str, Any] = field(default_factory=dict)
    """The outputs of the sub-problem."""

    @property
    def rank(self) -> tuple[float, float]:
        """The key sorting the boxes: the feasible ones first, then the value."""
        return self.violation, self.value


class BoxMemory:
    """The values, the gradients and the boxes computed by the sub-problems."""

    def __init__(self, subdivision: BoxSubdivision) -> None:
        """
        Args:
            subdivision: The subdivision of the design space.
        """  # noqa: D205, D212
        self.one_hot_names = subdivision.get_one_hot_names({})
        self.normalized_names = subdivision.get_normalized_names({})
        self.sizes = concatenate([
            full(subdivision.sizes[name], subdivision.n_subdivisions[name])
            for name in subdivision.variable_names
        ]).astype(int64)
        self.clear()

    def clear(self) -> None:
        """Forget everything."""
        self.positions: list[ndarray] = []
        self.values: list[float] = []
        self.gradient_positions: list[ndarray] = []
        self.gradients: list[ndarray] = []
        self.boxes: dict[bytes, Box] = {}
        self.starts: dict[bytes, ndarray] = {}
        self.replayed: dict[str, Any] | None = None

    @property
    def n_calls(self) -> int:
        """The number of values and gradients computed."""
        return len(self.values) + len(self.gradients)

    def decode(self, data: Mapping[str, ndarray]) -> ndarray:
        """Return the intervals of a box given by its one-hot variables."""
        return self.split(
            concatenate([ravel(data[name]) for name in self.one_hot_names.values()])
        )

    def split(self, one_hot: ndarray) -> ndarray:
        """Return the intervals of a box given by its one-hot vector."""
        vector, start, intervals = asarray(one_hot).real, 0, []
        for size in self.sizes:
            intervals.append(int(vector[start : start + size].argmax()))
            start += size
        return array(intervals, dtype=int64)

    def encode(self, intervals: ndarray) -> ndarray:
        """Return the one-hot vector of a box."""
        return concatenate([
            eye(size)[i] for i, size in zip(intervals, self.sizes, strict=True)
        ])

    def add(self, box: Box) -> None:
        """Keep a result if it is the best one of its box."""
        key = box.intervals.tobytes()
        if key not in self.boxes or box.rank < self.boxes[key].rank:
            self.boxes[key] = box


def create_recording_adapter_class(
    base: type[MDOScenarioAdapterBenders], memory: BoxMemory
) -> type[MDOScenarioAdapterBenders]:
    """Return an adapter filling a memory, and able to leave its box.

    Args:
        base: The adapter to extend, which decides the starting point of a box
            where the master does not suggest one.
        memory: The memory to fill.

    Returns:
        The class of the adapter.
    """

    class RecordingAdapter(base):  # type: ignore[misc,valid-type]
        """An adapter keeping what its sub-problems compute."""

        def __init__(self, *args: Any, **kwargs: Any) -> None:
            super().__init__(*args, **kwargs)
            self.memory = memory
            self.__descent = None
            space = self.scenario.formulation.optimization_problem.design_space
            self.__indices = concatenate([
                space.get_variables_indexes([name])
                for name in memory.normalized_names.values()
            ])

        def _execute(self) -> None:
            if memory.replayed is None:
                super()._execute()
            else:
                self.io.data.update(memory.replayed)

        def _pre_run(self) -> None:
            super()._pre_run()
            space = self.scenario.formulation.optimization_problem.design_space
            intervals = memory.decode(self.io.data)
            if self.__descent is not None:
                self.__set_bounds(-intervals, memory.sizes - intervals)
                space.set_current_value(self.__descent.variables)
                return

            start = memory.starts.pop(intervals.tobytes(), None)
            if start is not None:
                value = space.get_current_value().real.copy()
                value[self.__indices] = (start * memory.sizes - intervals).clip(0, 1)
                space.set_current_value(value)

        def __set_bounds(self, lower: ndarray, upper: ndarray) -> None:
            """Set the bounds of the positions in the box."""
            space = self.scenario.formulation.optimization_problem.design_space
            start = 0
            for name in memory.normalized_names.values():
                block = slice(start, start + space.get_size(name))
                space.set_lower_bound(name, lower[block].astype(float))
                space.set_upper_bound(name, upper[block].astype(float))
                start = block.stop

        def _post_run(self) -> None:
            problem = self.scenario.formulation.optimization_problem
            intervals = memory.decode(self.io.data)
            name = problem.objective.name
            solution = problem.solution
            gradient = None
            for x, outputs in problem.database.items():
                x = x.unwrap().real
                position = (intervals + x[self.__indices]) / memory.sizes
                if name in outputs:
                    memory.positions.append(position)
                    memory.values.append(float(atleast_1d(outputs[name]).real[0]))
                if "@" + name in outputs:
                    slope = ravel(outputs["@" + name]).real[self.__indices]
                    memory.gradient_positions.append(position)
                    memory.gradients.append(slope * memory.sizes)
                    if (x == solution.x_opt).all():
                        gradient = memory.gradients[-1]

            super()._post_run()

            variables = asarray(solution.x_opt).real.copy()
            position = (intervals + variables[self.__indices]) / memory.sizes
            position = position.clip(0.0, 1.0)
            if self.__descent is not None:
                # The result belongs to the box the descent ends in.
                ends = minimum(
                    maximum((position * memory.sizes).astype(int64), 0),
                    memory.sizes - 1,
                )
                variables[self.__indices] += intervals - ends
                intervals = ends
            violation = (
                0.0
                if solution.is_feasible
                else max(
                    float(abs(self.io.data[self.CONSTRAINT_VIOLATION_NAME]).sum()),
                    _VIOLATION,
                )
            )
            outputs = {n: self.io.data[n] for n in self._output_names}
            if self.__descent is not None:
                values = problem.design_space.convert_array_to_dict(variables)
                outputs.update({n: v for n, v in values.items() if n in outputs})
                outputs[self.X_OPT_NAME] = variables
            box = Box(
                intervals,
                float(atleast_1d(solution.f_opt).real[0]),
                violation,
                position,
                variables,
                gradient,
                outputs,
            )
            memory.add(box)
            self.last_box = box

        def forget(self) -> None:
            """Clear the cache, if any."""
            if self.cache is not None:
                self.cache.clear()

        def descend(self, box: Box) -> Box:
            """Run a descent without the bounds of a box, from its solution.

            Args:
                box: The box to start from.

            Returns:
                The result, in the box the descent ends in.
            """
            scenario = self.scenario
            space = scenario.formulation.optimization_problem.design_space
            settings = scenario._settings
            algorithm = dict(settings.algo_settings)
            if "settings_model" in algorithm:
                algorithm["settings_model"] = algorithm["settings_model"].model_copy(
                    update={"max_iter": DESCENT_ITERATIONS}
                )
            else:
                algorithm["max_iter"] = DESCENT_ITERATIONS
            value = space.get_current_value().copy()
            n = len(memory.sizes)
            self.__descent = box
            scenario._settings = settings.model_copy(
                update={"algo_settings": algorithm}
            )
            one_hot, start, data = memory.encode(box.intervals), 0, {}
            for name in memory.one_hot_names.values():
                size = len(self.io.input_grammar.defaults[name])
                data[name] = one_hot[start : start + size]
                start += size
            # A descent has the inputs of its box and not its outputs. The cache is
            # needed otherwise: the master executes the adapter for each output.
            self.forget()
            try:
                self.execute(data)
            finally:
                self.forget()
                self.__descent = None
                scenario._settings = settings
                space.set_current_value(value)
                self.__set_bounds(zeros(n), ones(n))
            return self.last_box

    return RecordingAdapter
