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
"""Tests for the outer approximation with cuts fitted to the sub-problems."""

from __future__ import annotations

import pytest
from gemseo.algos.design_space import DesignSpace
from gemseo.disciplines.analytic import AnalyticDiscipline
from gemseo_bilevel_outer_approximation.algos.opt.core.outer_approximation_optimizer import (  # noqa: E501
    OuterApproximationOptimizer,
)
from numpy import array
from numpy import cos
from numpy import eye
from numpy import inf
from numpy import isclose
from numpy import pi
from numpy import sin
from numpy import unique
from numpy.random import default_rng
from numpy.testing import assert_allclose

from gemseo_box_subdivision import BoxSubdivisionScenario
from gemseo_box_subdivision import BoxSubdivisionSettings
from gemseo_box_subdivision import SurrogateBoxSubdivisionSettings
from gemseo_box_subdivision import SweptBoxSubdivisionSettings
from gemseo_box_subdivision._box_memory import BoxMemory
from gemseo_box_subdivision._fitted_master import Splines
from gemseo_box_subdivision._fitted_master import _scale
from gemseo_box_subdivision.subdivisions.box import BoxSubdivision

RASTRIGIN = "x**2 - 10*cos(6.283185307179586*x) + y**2 - 10*cos(6.283185307179586*y)"
LOWER, WIDTH = -4.4, 9.0
SIZES = {"x": 9, "y": 10}


def _space(names: str = "xy") -> DesignSpace:
    """Return a design space on which the function above has many minima."""
    space = DesignSpace()
    for name in names:
        space.add_variable(
            name, lower_bound=LOWER, upper_bound=LOWER + WIDTH, value=3.0
        )
    return space


def _scenario(
    expressions=None, max_iter: int = 12, **settings
) -> BoxSubdivisionScenario:  # noqa: ANN001, ANN003, E501
    """Return a scenario with the fitted cuts."""
    return BoxSubdivisionScenario(
        [AnalyticDiscipline(expressions or {"f": RASTRIGIN})],
        "f",
        _space(),
        n_subdivisions=SIZES,
        settings=BoxSubdivisionSettings(
            adaptive_correction="fitted", max_iter=max_iter, stall_before_stop=100
        ),
        **settings,
    )


@pytest.fixture(scope="module")
def unconstrained() -> BoxSubdivisionScenario:
    """A scenario executed on the unconstrained problem."""
    scenario = _scenario()
    scenario.execute()
    return scenario


def _memory(scenario: BoxSubdivisionScenario) -> BoxMemory:
    return scenario.formulation.sub_problem_scenario_adapter.memory


def test_optimum(unconstrained) -> None:  # noqa: ANN001
    """The run finds the best minimum, and its result is the one of the database."""
    problem = unconstrained.formulation.optimization_problem
    assert_allclose(problem.solution.f_opt, -20.0, atol=1e-5)
    best = unconstrained.get_best_design()
    assert_allclose([best["x"][0], best["y"][0]], 0.0, atol=1e-3)


def test_boxes_solved_once(unconstrained) -> None:  # noqa: ANN001
    """The best result of each box is the one of the database, box by box."""
    memory = _memory(unconstrained)
    database = unconstrained.formulation.optimization_problem.database
    assert len(database) == len(memory.boxes)
    for one_hot, outputs in database.items():
        box = memory.boxes[memory.split(one_hot.unwrap()).tobytes()]
        assert_allclose(outputs["f"], box.value)
        assert_allclose(outputs["x_opt"], box.variables)


def test_memory(unconstrained) -> None:  # noqa: ANN001
    """The values and the gradients kept are those of the objective."""
    memory = _memory(unconstrained)
    x = LOWER + WIDTH * array(memory.positions)
    assert_allclose(memory.values, (x**2 - 10 * cos(2 * pi * x)).sum(axis=1))
    x = LOWER + WIDTH * array(memory.gradient_positions)
    expected = WIDTH * (2 * x + 20 * pi * sin(2 * pi * x))
    assert_allclose(memory.gradients, expected, atol=1e-6)


def test_descent() -> None:
    """A descent leaves its box, and leaves the sub-problems as they were."""
    scenario = _scenario({"f": "(x-1)**2 + (y+2)**2"})
    adapter = scenario.formulation.sub_problem_scenario_adapter
    memory = adapter.memory
    space = adapter.scenario.formulation.optimization_problem.design_space
    {
        "x_onehot": array([1.0, 0, 0, 0, 0, 0]),
        "y_onehot": array([0, 0, 0, 0, 1.0]),
    }
    names = list(memory.one_hot_names.values())
    data = dict(zip(names, (eye(9)[0], eye(10)[4]), strict=True))
    adapter.execute(data)
    start = adapter.last_box
    assert start.intervals.tolist() == [0, 4]
    result = adapter.descend(start)
    x = LOWER + WIDTH * result.position
    assert_allclose(x, [1.0, -2.0], atol=1e-5)
    assert result.intervals.tolist() == [5, 2]
    inside = result.position * memory.sizes - result.intervals
    assert_allclose(result.outputs["x_opt"], inside, atol=1e-9)
    assert_allclose(space.get_lower_bounds(), 0.0)
    assert_allclose(space.get_upper_bounds(), 1.0)
    # The outputs of the box are not those of the descent.
    assert_allclose(adapter.execute(data)["f"], start.value)


@pytest.mark.parametrize("main_level", [False, True])
def test_constraint(main_level: bool) -> None:
    """The boxes and the descents satisfy a constraint of the sub-problem."""
    scenario = _scenario({"f": RASTRIGIN, "g": "2.2 - x - y"}, max_iter=20)
    scenario.add_constraint("g", constraint_type="ineq", main_level=main_level)
    scenario.execute()
    memory = _memory(scenario)
    feasible = [box for box in memory.boxes.values() if not box.violation]
    assert len(feasible) < len(memory.boxes)
    for box in feasible:
        assert (LOWER + WIDTH * box.position).sum() >= 2.2 - 1e-3  # noqa: PLR2004
    if main_level:
        best = scenario.get_best_design()
        x, y = best["x"][0], best["y"][0]
        assert x + y >= 2.2 - 1e-3  # noqa: PLR2004
        value = x**2 - 10 * cos(2 * pi * x) + y**2 - 10 * cos(2 * pi * y)
        # The best value over a fine grid of the feasible set.
        grid = LOWER + WIDTH * (array(range(901)) / 900)
        u, v = grid[:, None], grid[None]
        table = u**2 - 10 * cos(2 * pi * u) + v**2 - 10 * cos(2 * pi * v)
        reference = table[u + v >= 2.2].min()  # noqa: PLR2004
        assert value <= reference + 1e-2


def test_every_box_solved() -> None:
    """The run stops when no box is left."""
    scenario = BoxSubdivisionScenario(
        [AnalyticDiscipline({"f": RASTRIGIN})],
        "f",
        _space(),
        n_subdivisions=3,
        settings=BoxSubdivisionSettings(
            adaptive_correction="fitted", max_iter=50, stall_before_stop=100
        ),
    )
    scenario.execute()
    assert len(_memory(scenario).boxes) == 9  # noqa: PLR2004


def test_initial_boxes() -> None:
    """The initial boxes visit every interval, from the one of the design."""
    scenario = _scenario(max_iter=2)
    scenario.execute()
    boxes = array([box.intervals for box in _memory(scenario).boxes.values()])[:10]
    assert boxes[0].tolist() == [7, 8]
    assert unique(boxes[:, 0]).size == 9  # noqa: PLR2004
    assert unique(boxes[:, 1]).size == 10  # noqa: PLR2004


@pytest.mark.parametrize("length", [inf, 0.3])
def test_splines(length: float) -> None:
    """The splines recover a separable function from values and gradients."""
    memory = BoxMemory(BoxSubdivision.from_design_space(_space(), SIZES))
    points = default_rng(1).uniform(size=(300, 2))
    memory.positions = memory.gradient_positions = list(points)

    def compute(u):  # noqa: ANN001, ANN202
        return sin(7 * u[..., 0]) + (u[..., 1] - 0.4) ** 2

    memory.values = list(compute(points))
    memory.gradients = [array([7 * cos(7 * a), 2 * (b - 0.4)]) for a, b in points]
    splines = Splines(memory)
    splines.update()
    centre = array([0.5, 0.5])
    coefficients = splines.fit(centre, length, 1e-4)
    minima, positions = splines.tabulate(coefficients)
    assert minima.shape == positions.shape == (19,)
    other = array([0.6, 0.45])
    change = splines.predict(coefficients, other) - splines.predict(
        coefficients, centre
    )
    assert isclose(change, compute(other) - compute(centre), atol=0.02)
    # The minimum of the second variable is at the bound of its fourth interval.
    assert minima[9:].argmin() in {3, 4}


def test_restored(unconstrained) -> None:  # noqa: ANN001, ARG001
    """The master is left as it was once the run is over."""
    name = OuterApproximationOptimizer._solve_milp.__qualname__
    assert name == "OuterApproximationOptimizer._solve_milp"


def test_unsupported_mechanism() -> None:
    """The pure convexification, which probes one box at a time, is refused."""
    with pytest.raises(ValueError, match="fitted cuts require the 'adaptive'"):
        BoxSubdivisionSettings(
            adaptive_correction="fitted", mechanism="convexification"
        )


@pytest.mark.parametrize(
    "settings",
    [{"levels": 2}, {"formulation": "constraint"}, {"weights": {"x": array([1.0])}}],
)
def test_unsupported(settings) -> None:  # noqa: ANN001
    """The encodings without positions in a box and the weights are refused."""
    with pytest.raises(ValueError, match="fitted cuts"):
        BoxSubdivisionScenario(
            [AnalyticDiscipline({"f": RASTRIGIN})],
            "f",
            _space(),
            n_subdivisions=3,
            settings=BoxSubdivisionSettings(adaptive_correction="fitted"),
            **settings,
        )


@pytest.mark.parametrize("factor", [1e-6, 1e8])
def test_objective_scale(factor) -> None:  # noqa: ANN001
    """The master is solved whatever the magnitude of the objective."""
    scenario = _scenario({"f": f"{factor}*({RASTRIGIN})"}, max_iter=6)
    scenario.execute()
    # The initial design has 10 boxes, and each iteration adds at least one.
    assert len(_memory(scenario).boxes) > 15


def test_scale() -> None:
    """The scaled cuts have the same order at every box, and coefficients of one."""
    generator, sizes = default_rng(1), array([3, 4])
    slopes = 1e9 * generator.random((5, 7))
    offsets = 1e9 * generator.random(5)
    scaled_slopes, scaled_offsets = _scale(slopes, offsets, sizes)
    assert_allclose(abs(scaled_slopes).max(), 1.0)
    boxes = array([[*eye(3)[i], *eye(4)[j]] for i in range(3) for j in range(4)])
    values = (boxes @ slopes.T + offsets).max(axis=1)
    scaled = (boxes @ scaled_slopes.T + scaled_offsets).max(axis=1)
    assert_allclose(
        (scaled - scaled.min()) / (scaled.max() - scaled.min()),
        (values - values.min()) / (values.max() - values.min()),
        atol=1e-9,
    )


def _boxes(scenario: BoxSubdivisionScenario) -> list[list[int]]:
    """Return the intervals of the boxes solved, in the order of their solution."""
    return [box.intervals.tolist() for box in _memory(scenario).boxes.values()]


@pytest.mark.parametrize(
    "settings",
    [
        BoxSubdivisionSettings(
            adaptive_correction="fitted",
            max_iter=4,
            convexity_margin=1e-3,
            stall_before_shrink=1,
            trust_region_radius=1,
            tolerance=1.0,
        ),
        SweptBoxSubdivisionSettings(adaptive_correction="fitted", max_iter=4),
    ],
)
def test_settings_without_effect(settings) -> None:  # noqa: ANN001
    """The margin, its sweep and the trust region do not change the boxes."""
    reference = _scenario(max_iter=4)
    scenario = BoxSubdivisionScenario(
        [AnalyticDiscipline({"f": RASTRIGIN})],
        "f",
        _space(),
        n_subdivisions=SIZES,
        settings=settings,
    )
    reference.execute()
    scenario.execute()
    assert _boxes(scenario) == _boxes(reference)
    assert len(_boxes(scenario)) > 10


def test_variable_not_subdivided() -> None:
    """A variable that is not subdivided is optimized in every box."""
    scenario = BoxSubdivisionScenario(
        [AnalyticDiscipline({"f": f"{RASTRIGIN} + (z - 1.5)**2"})],
        "f",
        _space("xyz"),
        n_subdivisions=SIZES,
        settings=BoxSubdivisionSettings(adaptive_correction="fitted", max_iter=12),
    )
    scenario.execute()
    assert _memory(scenario).sizes.tolist() == [9, 10]
    best = scenario.get_best_design()
    assert_allclose([best[name][0] for name in "xyz"], [0.0, 0.0, 1.5], atol=1e-3)


def test_solver_without_gradient() -> None:
    """The splines are fitted to the values where no gradient is computed."""
    scenario = BoxSubdivisionScenario(
        [AnalyticDiscipline({"f": RASTRIGIN})],
        "f",
        _space(),
        n_subdivisions=SIZES,
        settings=BoxSubdivisionSettings(
            adaptive_correction="fitted",
            max_iter=6,
            sub_problem_algo_name="NLOPT_COBYLA",
        ),
    )
    scenario.execute()
    assert not _memory(scenario).gradients
    assert len(_boxes(scenario)) > 10


def test_surrogate_refuses_the_fitted_cuts() -> None:
    """The fitted cuts belong to the outer approximation, not to the surrogate."""
    with pytest.raises(ValueError, match="adaptive_correction"):
        SurrogateBoxSubdivisionSettings(adaptive_correction="fitted")


def test_default_master() -> None:
    """A scenario without settings uses the fitted cuts, where they apply."""
    arguments = [AnalyticDiscipline({"f": RASTRIGIN})], "f", _space()
    corrections = [
        BoxSubdivisionScenario(
            *arguments, n_subdivisions=3, **options
        ).box_settings.adaptive_correction
        for options in ({}, {"levels": 2}, {"weights": {"x": array([1.0, 2.0, 4.0])}})
    ]
    assert corrections == ["fitted", "hamming", "hamming"]


@pytest.mark.parametrize("types", [("ineq", "ineq"), ("eq",)])
def test_default_master_with_constraints(types) -> None:  # noqa: ANN001
    """The fitted cuts take several constraints of the boxes, or an equality."""
    names = [f"g{i}" for i in range(len(types))]
    scenario = BoxSubdivisionScenario(
        [AnalyticDiscipline({"f": "x + y", **dict.fromkeys(names, "1 - x")})],
        "f",
        _space(),
        n_subdivisions=3,
    )
    for name, type_ in zip(names, types, strict=True):
        scenario.formulation.add_constraint(
            name, constraint_type=type_, main_level=True
        )
    scenario.execute()
    assert scenario.box_settings.adaptive_correction == "fitted"
    assert scenario.get_best_design()["x"][0] == pytest.approx(1.0, abs=1e-3)
