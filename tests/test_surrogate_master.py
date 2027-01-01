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
"""Tests for the master minimizing a surrogate of the values of the boxes."""

from __future__ import annotations

from itertools import product

import pytest
from gemseo import create_scenario
from gemseo.algos.design_space import DesignSpace
from gemseo.disciplines.analytic import AnalyticDiscipline
from gemseo_bilevel_outer_approximation.algos.opt.core.outer_approximation_optimizer import (  # noqa: E501
    OuterApproximationOptimizer,
)
from numpy import arange
from numpy import array
from numpy import array_equal
from numpy import unique
from numpy import zeros
from numpy.testing import assert_allclose

from gemseo_box_subdivision import BoxSubdivisionScenario
from gemseo_box_subdivision import BoxSubdivisionSettings
from gemseo_box_subdivision import SurrogateBoxSubdivisionSettings
from gemseo_box_subdivision import read_solved_boxes
from gemseo_box_subdivision._surrogate_master import IntervalSurrogate
from gemseo_box_subdivision._surrogate_master import create_covering_boxes
from gemseo_box_subdivision._surrogate_master import minimize_surrogate
from tests.test_scenario import Rastrigin
from tests.test_scenario import design_space

SIZES = array([4, 3, 5])


def fitted_surrogate() -> tuple[IntervalSurrogate, object, object]:
    """Return a surrogate of a separable function, its boxes and their values."""
    boxes = create_covering_boxes(zeros(3, dtype=int), SIZES, 3)
    values = ((boxes - array([2, 1, 3])) ** 2).sum(1).astype(float)
    surrogate = IntervalSurrogate(SIZES)
    surrogate.fit(boxes, values, True)
    return surrogate, boxes, values


def test_the_initial_boxes_cover_every_interval() -> None:
    """The first box must be the starting one, and a cover visit all intervals."""
    start = array([2, 7, 0, 5])
    boxes = create_covering_boxes(start, array([10] * 4), 1)
    assert_allclose(boxes[0], start)
    for column in boxes.T:
        assert_allclose(sorted(column), arange(10))


def test_the_initial_boxes_are_distinct_and_within_the_subdivision() -> None:
    """Components of different numbers of intervals must be supported."""
    boxes = create_covering_boxes(array([3, 2, 4]), SIZES, 3)
    assert len(unique(boxes, axis=0)) == len(boxes)
    assert (boxes >= 0).all()
    assert (boxes < SIZES).all()


def test_the_surrogate_interpolates_a_smooth_function() -> None:
    """The prediction at a box solved must be close to its value."""
    surrogate, boxes, values = fitted_surrogate()
    # The largest values are capped, on purpose.
    low = values <= sorted(values)[len(values) // 2]
    assert_allclose(surrogate.predict(boxes)[low], values[low], atol=0.5)


def test_the_confidence_bound_is_below_the_mean() -> None:
    """The weight must lower the prediction."""
    surrogate, _, _ = fitted_surrogate()
    boxes = array(list(product(*map(range, SIZES))))
    assert (surrogate.predict(boxes, 2.0) <= surrogate.predict(boxes)).all()


@pytest.mark.parametrize("weight", [0.0, 3.0])
def test_the_minimization_finds_the_best_box_not_excluded(weight) -> None:
    """The box returned must be the best of a complete enumeration."""
    surrogate, boxes, _ = fitted_surrogate()
    excluded = {box.tobytes() for box in boxes}
    others = array([
        box
        for box in product(*map(range, SIZES))
        if array(box).tobytes() not in excluded
    ])
    box = minimize_surrogate(surrogate, weight, excluded, list(boxes[:3]))
    assert box.tobytes() not in excluded
    bounds = surrogate.predict(others, weight)
    assert surrogate.predict(box[None], weight)[0] == pytest.approx(bounds.min())


def test_the_surrogate_is_the_default_of_the_constraint_formulation() -> None:
    """The constraint formulation, without settings, must use the surrogate."""
    scenario = BoxSubdivisionScenario(
        [Rastrigin()], "f", design_space(), formulation="constraint"
    )
    assert isinstance(scenario.box_settings, SurrogateBoxSubdivisionSettings)


def test_a_run_is_deterministic_and_restores_the_master() -> None:
    """Two runs must solve the same boxes, and leave the master unchanged."""
    original = (
        OuterApproximationOptimizer._solve_milp,
        OuterApproximationOptimizer.build_doe,
    )
    histories = []
    for _ in range(2):
        scenario = BoxSubdivisionScenario(
            [Rastrigin()],
            "f",
            design_space(),
            settings=SurrogateBoxSubdivisionSettings(max_iter=4),
        )
        scenario.execute()
        database = scenario.formulation.optimization_problem.database
        histories.append(array([x.unwrap() for x in database]))
    # Twenty initial boxes less the duplicates, then three iterations of four.
    assert len(histories[0]) > 20
    assert array_equal(*histories)
    assert original == (
        OuterApproximationOptimizer._solve_milp,
        OuterApproximationOptimizer.build_doe,
    )


def test_a_run_ends_once_every_box_is_solved() -> None:
    """Solving all boxes must end the run without an error."""
    scenario = BoxSubdivisionScenario(
        [Rastrigin()], "f", design_space(), n_subdivisions=3
    )
    scenario.execute()
    assert len(scenario.formulation.optimization_problem.database) == 9


def test_boxes_of_equal_values_do_not_end_a_run() -> None:
    """The tolerances of GEMSEO must not stop the master."""
    space = DesignSpace()
    space.add_variable("x", size=2, lower_bound=0.0, upper_bound=1.0, value=0.5)
    scenario = BoxSubdivisionScenario(
        [_Constant()],
        "f",
        space,
        n_subdivisions=5,
    )
    scenario.execute()
    assert len(scenario.formulation.optimization_problem.database) == 25


class _Constant(Rastrigin):
    """A constant objective."""

    def _run(self, input_data):  # noqa: ANN001, ANN202, ARG002
        return {"f": array([1.0])}

    def _compute_jacobian(self, input_names=(), output_names=()) -> None:  # noqa: ANN001
        self._init_jacobian(input_names, output_names)


def test_variables_of_different_subdivisions() -> None:
    """Variables may have different numbers of intervals, or none."""
    space = DesignSpace()
    for name in "abc":
        space.add_variable(name, lower_bound=-1.0, upper_bound=1.0, value=0.9)
    scenario = BoxSubdivisionScenario(
        [AnalyticDiscipline({"f": "(a-0.3)**2+(b+0.4)**2+(c-0.1)**2"})],
        "f",
        space,
        n_subdivisions={"a": 4, "b": 7},
    )
    scenario.execute()
    best = scenario.get_best_design()
    assert list(best) == ["a", "b", "c"]
    assert_allclose([best[n][0] for n in "abc"], [0.3, -0.4, 0.1], atol=1e-4)


@pytest.mark.parametrize(
    "arguments", [{}, {"formulation": "constraint"}, {"levels": 2, "n_subdivisions": 3}]
)
def test_the_best_design_has_the_best_value(arguments) -> None:
    """The design returned must give the best objective of the run."""
    scenario = BoxSubdivisionScenario(
        [Rastrigin()], "f", design_space(), **{"n_subdivisions": 5, **arguments}
    )
    scenario.execute()
    database = scenario.formulation.optimization_problem.database
    best = min(float(v["f"]) for v in database.values() if "f" in v)
    value = Rastrigin().execute(scenario.get_best_design())["f"][0]
    assert value == pytest.approx(best, abs=1e-8)


def test_the_final_local_optimization_starts_from_the_best_design() -> None:
    """The best design must be a valid starting point of an ordinary scenario."""
    space = design_space()
    scenario = BoxSubdivisionScenario([Rastrigin()], "f", space)
    scenario.execute()
    space.set_current_value(scenario.get_best_design())
    final = create_scenario(
        [Rastrigin()], "f", space, formulation_name="DisciplinaryOpt"
    )
    final.execute(algo_name="L-BFGS-B", max_iter=100)
    assert final.optimization_result.f_opt == pytest.approx(0.0, abs=1e-6)


def test_the_sensitivities_are_computed_on_demand() -> None:
    """The hierarchical subdivision needs them, the surrogate does not."""
    for compute in (False, True):
        scenario = BoxSubdivisionScenario(
            [Rastrigin()],
            "f",
            design_space(),
            n_subdivisions=3,
            settings=SurrogateBoxSubdivisionSettings(compute_sensitivities=compute),
        )
        scenario.execute()
        problem = scenario.formulation.optimization_problem
        if compute:
            assert len(read_solved_boxes(problem)) == 9
        else:
            with pytest.raises(ValueError, match="compute_sensitivities"):
                read_solved_boxes(problem)


def test_the_best_design_needs_a_run() -> None:
    """Asking for the best design before a run must be refused."""
    scenario = BoxSubdivisionScenario([Rastrigin()], "f", design_space())
    with pytest.raises(ValueError, match="has not found any feasible design"):
        scenario.get_best_design()


def constrained_scenario(settings=None, **options) -> BoxSubdivisionScenario:  # noqa: ANN001
    """Return a scenario some boxes of which have no feasible design."""
    space = DesignSpace()
    space.add_variable("x", lower_bound=0.0, upper_bound=1.0, value=0.9)
    scenario = BoxSubdivisionScenario(
        [AnalyticDiscipline({"f": "x", "g": "0.5-x"})],
        "f",
        space,
        n_subdivisions=4,
        settings=settings,
        **options,
    )
    scenario.formulation.add_constraint("g", constraint_type="ineq", main_level=True)
    return scenario


@pytest.mark.parametrize(
    ("formulation", "correction"), [("normalized", "fitted"), ("constraint", "hamming")]
)
def test_infeasible_boxes_are_left_to_the_outer_approximation(
    formulation, correction
) -> None:
    """The default master must be an outer approximation with such a constraint."""
    scenario = constrained_scenario(formulation=formulation)
    scenario.execute()
    assert isinstance(scenario.box_settings, BoxSubdivisionSettings)
    assert scenario.box_settings.adaptive_correction == correction
    assert scenario.get_best_design()["x"][0] == pytest.approx(0.5, abs=1e-3)


def test_infeasible_boxes_are_refused_by_the_surrogate() -> None:
    """Asking for the surrogate with such a constraint must be refused."""
    scenario = constrained_scenario(SurrogateBoxSubdivisionSettings())
    with pytest.raises(ValueError, match="without feasible design"):
        scenario.execute()


def test_the_encodings_the_surrogate_does_not_support() -> None:
    """The digits of several levels are not ordered intervals."""
    with pytest.raises(ValueError, match="multi-resolution"):
        BoxSubdivisionScenario(
            [Rastrigin()],
            "f",
            design_space(),
            n_subdivisions=2,
            levels=2,
            settings=SurrogateBoxSubdivisionSettings(),
        )
    scenario = BoxSubdivisionScenario(
        [Rastrigin()], "f", design_space(), n_subdivisions=2, levels=2
    )
    assert isinstance(scenario.box_settings, BoxSubdivisionSettings)


@pytest.mark.parametrize(
    ("settings", "message"),
    [
        ({"mechanism": "convexification"}, "does not use"),
        ({"trust_region_radius": 3}, "does not use"),
        ({"n_initial_covers": 0}, "n_initial_covers"),
        ({"max_confidence_weight": -1.0}, "max_confidence_weight"),
    ],
)
def test_the_settings_refused(settings, message) -> None:
    """A setting the surrogate does not use, or out of range, must be refused."""
    with pytest.raises(ValueError, match=message):
        SurrogateBoxSubdivisionSettings(**settings)
