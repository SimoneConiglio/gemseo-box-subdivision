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
"""Tests for the three-level master."""

from __future__ import annotations

from itertools import product

import pytest
from gemseo.algos.design_space import DesignSpace
from gemseo.algos.opt.factory import OptimizationLibraryFactory
from gemseo.core.discipline import Discipline
from gemseo_bilevel_outer_approximation.algos.opt.core.outer_approximation_optimizer import (  # noqa: E501
    OuterApproximationOptimizer,
)
from numpy import array
from numpy import full
from numpy import inf
from numpy import zeros
from numpy.random import default_rng
from numpy.testing import assert_allclose

from gemseo_box_subdivision import BoxSubdivisionScenario
from gemseo_box_subdivision import TripleLevelBoxSubdivisionSettings
from gemseo_box_subdivision._euclidean_trust_region import diameter
from gemseo_box_subdivision._euclidean_trust_region import (
    squared_distance_coefficients,
)
from gemseo_box_subdivision.triple_level import BoxMaster
from gemseo_box_subdivision.triple_level import TrustRegion
from gemseo_box_subdivision.triple_level import cap_increases
from gemseo_box_subdivision.triple_level import descent_rates
from gemseo_box_subdivision.triple_level import euclidean_radii
from gemseo_box_subdivision.triple_level import hamming_radii
from gemseo_box_subdivision.triple_level import repair_slopes
from tests.test_scenario import Quadratic
from tests.test_scenario import Rastrigin
from tests.test_scenario import best
from tests.test_scenario import design_space


def _one_hot(choices: tuple[int, ...], size: int) -> list[float]:
    """Return the one-hot encoding of one interval per component."""
    alpha = zeros(len(choices) * size)
    for component, choice in enumerate(choices):
        alpha[component * size + choice] = 1.0
    return alpha


def _boxes(n_components: int, size: int) -> list:
    """Return the one-hot encoding of every box."""
    return [
        _one_hot(choices, size)
        for choices in product(range(size), repeat=n_components)
    ]


class Constant(Discipline):
    """An objective taking the same value in every box."""

    def __init__(self) -> None:
        super().__init__()
        self.io.input_grammar.update_from_data({"x": zeros(2)})
        self.io.output_grammar.update_from_data({"f": zeros(1)})
        self.default_input_data = {"x": zeros(2)}

    def _run(self, input_data):  # noqa: ANN001, ANN202, ARG002
        return {"f": array([1.0])}

    def _compute_jacobian(self, input_names=(), output_names=()) -> None:  # noqa: ANN001
        self._init_jacobian(input_names, output_names)
        self.jac["f"]["x"] = zeros((1, 2))


def test_the_hamming_sweep_ends_at_the_whole_space() -> None:
    """The radii grow geometrically, as integers, up to the number of components."""
    assert hamming_radii(20, 1, 2.0) == (1, 2, 4, 8, 16, 20)
    assert hamming_radii(5, 2, 1.5) == (2, 3, 5)
    assert hamming_radii(3, 7, 2.0) == (3,)


def test_the_euclidean_sweep_ends_at_the_diameter() -> None:
    """The last radius covers every box, whatever the incumbent."""
    radii = euclidean_radii([10, 10], 1.0, 2.0)
    assert radii[:-1] == (1.0, 2.0, 4.0, 8.0)
    assert radii[-1] == pytest.approx(diameter([10, 10]))


def test_the_repair_is_the_one_of_the_bilevel_master() -> None:
    """The cheaper formulation of the repair must give the master's slopes."""
    rng = default_rng(3)
    alphas = array(_boxes(3, 4))[rng.choice(64, size=6, replace=False)]
    values = rng.normal(size=6)
    slopes = rng.normal(size=(6, 12))
    master = OuterApproximationOptimizer.__new__(OuterApproximationOptimizer)
    master.use_bilateral_adaptation = False
    expected = master._update_sensitivities_wt_secant_method(
        list(alphas), list(slopes), list(values), min_dfk=0.5
    )
    assert_allclose(repair_slopes(alphas, values, slopes, 0.5), array(expected))


def test_the_cuts_lie_the_margin_below_every_box_solved() -> None:
    """A cut with its descent must not exceed any solved box minus the margin."""
    rng = default_rng(5)
    alphas = array(_boxes(2, 5))[rng.choice(25, size=8, replace=False)]
    values = rng.normal(size=8) * 10
    slopes = rng.normal(size=(8, 10)) * 10
    curvature = array([squared_distance_coefficients([5, 5], a) for a in alphas])
    rates = descent_rates(alphas, values, slopes, 0.3, curvature @ alphas.T)
    assert (rates >= 0.3).all()
    for i, j in product(range(8), repeat=2):
        if i != j:
            cut = values[i] + (slopes[i] - rates[i] * curvature[i]) @ (
                alphas[j] - alphas[i]
            )
            assert cut <= values[j] - 0.3 + 1e-9


@pytest.mark.parametrize("metric", ["hamming", "euclidean"])
def test_the_lower_bound_is_the_minimum_of_the_cut_model(metric) -> None:
    """The master must bound the cut model over the unsolved boxes of the region.

    The bound is checked against an enumeration of the boxes.
    """
    rng = default_rng(7)
    groups = [(0, 4), (4, 4), (8, 4)]
    boxes = _boxes(3, 4)
    solved = array([boxes[k] for k in rng.choice(64, size=10, replace=False)])
    values = rng.normal(size=10)
    slopes = rng.normal(size=(10, 12))
    region = TrustRegion(groups, metric)
    incumbent = solved[int(values.argmin())]
    radius = 2.0
    solution = BoxMaster(region).solve((solved, values, slopes), solved, incumbent, radius)
    keys = {tuple(a) for a in solved}
    candidates = [
        alpha
        for alpha in boxes
        if tuple(alpha) not in keys
        and region.distance(incumbent, alpha) <= radius + 1e-9
    ]
    model = [
        max(values[i] + slopes[i] @ (alpha - solved[i]) for i in range(10))
        for alpha in candidates
    ]
    assert solution.lower_bound == pytest.approx(min(model))
    assert solution.value == pytest.approx(min(model))
    assert tuple(solution.alpha) not in keys


def test_a_region_without_unsolved_box_is_exhausted() -> None:
    """When every box of the region is solved, nothing is proposed."""
    groups = [(0, 2), (2, 2)]
    boxes = array(_boxes(2, 2))
    solution = BoxMaster(TrustRegion(groups)).solve(
        (boxes, zeros(4), zeros((4, 4))), boxes, boxes[0], 2
    )
    assert solution.alpha is None
    assert solution.lower_bound == inf


def test_the_scheme_is_an_algorithm_of_the_package() -> None:
    """The three-level master must be a GEMSEO algorithm handling integers."""
    factory = OptimizationLibraryFactory()
    assert factory.is_available("TRIPLE_LEVEL_OUTER_APPROXIMATION")


def test_the_scheme_solves_rastrigin() -> None:
    """The settings must reach the global minimum of a two-dimensional Rastrigin."""
    space = design_space()
    space.set_current_value({"x": full(2, 3.0)})
    scenario = BoxSubdivisionScenario(
        [Rastrigin()],
        "f",
        space,
        n_subdivisions=10,
        settings=TripleLevelBoxSubdivisionSettings(max_iter=100),
    )
    scenario.execute()
    assert best(scenario) == pytest.approx(0.0, abs=1e-4)


@pytest.mark.parametrize("metric", ["hamming", "euclidean"])
def test_a_run_ends_when_the_whole_space_is_certified(metric) -> None:
    """With enough boxes, a convex problem is certified rather than cut off.

    Without a margin the cuts are those of a convex problem, so that the space is
    certified before every box is solved.
    """
    space = DesignSpace()
    space.add_variable("x", lower_bound=-1.0, upper_bound=1.0, size=2, value=zeros(2))
    scenario = BoxSubdivisionScenario(
        [Quadratic(array([0.9, -0.9]))],
        "f",
        space,
        n_subdivisions=4,
        settings=TripleLevelBoxSubdivisionSettings(
            max_iter=100, trust_region_metric=metric, relative_margin=0.0
        ),
    )
    scenario.execute()
    assert "certified" in scenario.optimization_result.message
    assert scenario.optimization_result.f_opt < 1e-8
    assert len(scenario.formulation.optimization_problem.database) < 16


def test_equal_values_do_not_end_the_run() -> None:
    """Boxes returning the same value must not stop the run, unlike ``ftol``.

    The objective takes one value everywhere, so that any three consecutive boxes
    are equal: GEMSEO's objective tolerance criterion would stop after three, and
    the relative margin, having no spread to measure, certifies nothing, so every
    box is solved before the run ends.
    """
    space = DesignSpace()
    space.add_variable("x", lower_bound=0.0, upper_bound=1.0, size=2, value=zeros(2))
    scenario = BoxSubdivisionScenario(
        [Constant()],
        "f",
        space,
        n_subdivisions=3,
        settings=TripleLevelBoxSubdivisionSettings(max_iter=100),
    )
    scenario.execute()
    assert len(scenario.formulation.optimization_problem.database) == 9
    assert "certified" in scenario.optimization_result.message


def test_the_settings_reach_the_master() -> None:
    """Every setting of the construction must reach the master under its name."""
    settings = TripleLevelBoxSubdivisionSettings(
        mechanism="convexification",
        trust_region_metric="euclidean",
        trust_region_radius=1.5,
        n_parallel_points=3,
        convexity_margin=2.0,
        radius_growth=3.0,
        master_time_limit=500,
        master_node_limit=100,
    )
    assert settings.master_algo_name == "TRIPLE_LEVEL_OUTER_APPROXIMATION"
    assert settings.convexity_value == pytest.approx(2.0)
    master = settings.to_master_settings()
    assert master["adaptive_repair"] is False
    assert master["trust_region_metric"] == "euclidean"
    assert master["initial_radius"] == pytest.approx(1.5)
    assert master["boxes_per_iteration"] == 3
    assert master["convexity_margin"] == pytest.approx(2.0)
    assert master["radius_growth"] == pytest.approx(3.0)
    assert master["milp_time_limit"] == pytest.approx(0.5)
    assert master["milp_node_limit"] == 100
    assert TripleLevelBoxSubdivisionSettings().convexity_value is None


@pytest.mark.parametrize(
    ("settings", "match"),
    [
        (
            {"trust_region_metric": "euclidean", "trust_region_anchor": "nearest"},
            "neither",
        ),
        (
            {"trust_region_metric": "euclidean", "trust_region_schedule": "diameter"},
            "neither",
        ),
        ({"radius_growth": 1.0}, "radius_growth"),
        ({"relative_margin": -1.0}, "relative_margin"),
        ({"master_node_limit": -1}, "master_node_limit"),
    ],
)
def test_inconsistent_settings_are_refused(settings, match) -> None:
    """What the three-level master cannot do is refused where it is written.

    Args:
        settings: The settings.
        match: What the error must say.
    """
    with pytest.raises(ValueError, match=match):
        TripleLevelBoxSubdivisionSettings(**settings)


def test_the_tolerance_criteria_are_not_stopping_rules() -> None:
    """Explicit ``ftol`` settings must not end the run either."""
    space = DesignSpace()
    space.add_variable("x", lower_bound=0.0, upper_bound=1.0, size=2, value=zeros(2))
    scenario = BoxSubdivisionScenario([Constant()], "f", space, n_subdivisions=3)
    scenario.execute(
        algo_name="TRIPLE_LEVEL_OUTER_APPROXIMATION",
        ftol_rel=0.0,
        ftol_abs=0.0,
        xtol_rel=0.0,
        xtol_abs=0.0,
        relative_margin=1.0,
    )
    assert len(scenario.formulation.optimization_problem.database) == 9


def test_a_capped_cut_never_exceeds_its_box_and_lies_below_the_raw_one() -> None:
    """A capped cut must bound by its box value and lie below the uncapped cut."""
    rng = default_rng(11)
    groups = [(0, 3), (3, 3), (6, 3)]
    boxes = array(_boxes(3, 3))
    alphas = boxes[rng.choice(27, size=4, replace=False)]
    slopes = rng.normal(size=(4, 9))
    capped = cap_increases(alphas, slopes, groups)
    for i in range(4):
        for alpha in boxes:
            delta = alpha - alphas[i]
            assert capped[i] @ delta <= 1e-12
            assert capped[i] @ delta <= slopes[i] @ delta + 1e-12
        assert_allclose(capped[i] @ alphas[i], slopes[i] @ alphas[i])
