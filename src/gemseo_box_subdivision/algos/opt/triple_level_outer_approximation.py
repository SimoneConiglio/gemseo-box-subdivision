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
"""The three-level master as a GEMSEO optimization algorithm.

The algorithm is ``TRIPLE_LEVEL_OUTER_APPROXIMATION``; see
:mod:`gemseo_box_subdivision.triple_level` for the scheme. It solves the master
problem of the ``Benders`` formulation, over the one-hot encodings of the boxes.

GEMSEO's objective and design tolerance criteria are **not** stopping rules of
this algorithm: a run ends when the whole design space is certified, or at its
iteration, time or evaluation budget. The tolerance criteria would otherwise end
it as soon as a few consecutive boxes return the same value, which neighbouring
boxes sharing the face holding their local solution do.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING
from typing import Any
from typing import ClassVar
from typing import Literal

from gemseo.algos.base_driver_library import BaseDriverLibrary
from gemseo.algos.opt.base_optimization_library import BaseOptimizationLibrary
from gemseo.algos.opt.base_optimization_library import OptimizationAlgorithmDescription
from gemseo.algos.opt.base_optimizer_settings import BaseOptimizerSettings
from pydantic import Field
from pydantic import NonNegativeFloat
from pydantic import NonNegativeInt
from pydantic import PositiveFloat
from pydantic import PositiveInt

from gemseo_box_subdivision.triple_level import TripleLevelOuterApproximation

if TYPE_CHECKING:
    from gemseo.algos.optimization_problem import OptimizationProblem


class TripleLevelOuterApproximation_Settings(BaseOptimizerSettings):  # noqa: N801
    """The settings of the three-level master."""

    _TARGET_CLASS_NAME = "TRIPLE_LEVEL_OUTER_APPROXIMATION"

    normalize_design_space: bool = Field(
        default=False,
        frozen=True,
        description="The one-hot encodings are not normalized.",
    )

    max_iter: PositiveInt = Field(
        default=10_000,
        description="The maximum number of boxes solved, the initial one included.",
    )

    trust_region_metric: Literal["hamming", "euclidean"] = Field(
        default="hamming",
        description=(
            "The distance the trust region bounds: the number of components "
            "changed, or the distance between box centres in widths of the "
            "coarsest interval."
        ),
    )

    initial_radius: PositiveFloat = Field(
        default=1.0, description="The smallest radius of the sweep."
    )

    radius_growth: float = Field(
        default=2.0,
        gt=1.0,
        description="The ratio between two consecutive radii of the sweep.",
    )

    boxes_per_iteration: PositiveInt = Field(
        default=1,
        description=(
            "The boxes proposed per update of the cuts, the best of the cut "
            "model first; they are solved in that order until one improves."
        ),
    )

    tolerance: NonNegativeFloat = Field(
        default=1e-4,
        description=(
            "The improvement accepted, and the slack of a certificate, in the "
            "units of the objective."
        ),
    )

    convexity_margin: NonNegativeFloat = Field(
        default=0.0,
        description=(
            "The margin of the adaptive repair, in the units of the objective, "
            "or zero to use relative_margin."
        ),
    )

    relative_margin: NonNegativeFloat = Field(
        default=0.0,
        description=(
            "The margin of the adaptive repair as a fraction of the spread of "
            "the objective over the boxes solved, used when convexity_margin "
            "is zero."
        ),
    )

    adaptive_repair: bool = Field(
        default=True,
        description=(
            "Whether to repair the slopes of the cuts by the least squares of the "
            "bilevel master, before setting how fast each cut descends."
        ),
    )

    proposal_margin: float = Field(
        default=1.0,
        ge=0.0,
        le=1.0,
        description=(
            "The fraction of the margin of the model proposing the boxes; the "
            "certificate always uses the whole margin."
        ),
    )

    cap_increases: bool = Field(
        default=False,
        description="Whether no cut may predict an increase from its own box.",
    )

    milp_time_limit: NonNegativeFloat = Field(
        default=0.0,
        description="The time limit of a mixed-integer solve in seconds, or zero.",
    )

    milp_node_limit: NonNegativeInt = Field(
        default=0,
        description="The node limit of a mixed-integer solve, or zero for none.",
    )

    seed: NonNegativeInt = Field(
        default=0,
        description="The seed of the box drawn when a solve stops without one.",
    )


@dataclass
class TripleLevelAlgorithmDescription(OptimizationAlgorithmDescription):
    """The description of the three-level master."""

    library_name: str = "TripleLevelOuterApproximation"


class TripleLevelOuterApproximationLibrary(
    BaseOptimizationLibrary[TripleLevelOuterApproximation_Settings]
):
    """The library of the three-level master."""

    ALGORITHM_INFOS: ClassVar[dict[str, TripleLevelAlgorithmDescription]] = {
        "TRIPLE_LEVEL_OUTER_APPROXIMATION": TripleLevelAlgorithmDescription(
            algorithm_name="TRIPLE_LEVEL_OUTER_APPROXIMATION",
            description=(
                "Trust-region sweep over a bilevel outer approximation certifying "
                "each region, over the boxes of a subdivision."
            ),
            handle_equality_constraints=True,
            handle_inequality_constraints=True,
            handle_integer_variables=True,
            internal_algorithm_name="TRIPLE_LEVEL_OUTER_APPROXIMATION",
            require_gradient=False,
            positive_constraints=False,
            Settings=TripleLevelOuterApproximation_Settings,
        )
    }

    statistics: Any = None
    """What the last run did, see :class:`.TripleLevelStatistics`."""

    def _check_stopping_criteria(self) -> None:
        # The iteration and the time limits only: the tolerance criteria are not
        # stopping rules of this algorithm, see the module docstring.
        BaseDriverLibrary._check_stopping_criteria(self)  # noqa: SLF001

    def _run(self, problem: OptimizationProblem) -> tuple[str, None]:
        settings = self._settings
        master = TripleLevelOuterApproximation(
            problem,
            metric=settings.trust_region_metric,
            initial_radius=settings.initial_radius,
            radius_growth=settings.radius_growth,
            boxes_per_iteration=settings.boxes_per_iteration,
            tolerance=settings.tolerance,
            convexity_margin=settings.convexity_margin,
            relative_margin=settings.relative_margin,
            time_limit=settings.milp_time_limit,
            node_limit=settings.milp_node_limit,
            seed=settings.seed,
            adaptive_repair=settings.adaptive_repair,
            proposal_margin=settings.proposal_margin,
            cap=settings.cap_increases,
        )
        self.statistics = master.statistics
        message = master.run(problem.design_space.get_current_value())
        return message, None
