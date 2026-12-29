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
"""Multimodal problems used by the benchmarks.

Each problem is a scalar objective with an analytic gradient, over a box whose
bounds are deliberately **asymmetric**: with symmetric bounds the global
minimizer of these classical functions falls on the border or at the center of a
box of a uniform subdivision, which flatters or penalises the box-subdivision
method for a reason that has nothing to do with the method.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import cache
from functools import partial
from typing import TYPE_CHECKING
from typing import Any
from typing import Final

from gemseo.core.discipline import Discipline
from numpy import abs as np_abs
from numpy import arange
from numpy import array
from numpy import atleast_2d
from numpy import cos
from numpy import e
from numpy import exp
from numpy import linspace
from numpy import ndarray
from numpy import pi
from numpy import prod
from numpy import sin
from numpy import sqrt
from numpy import sum as np_sum
from numpy import zeros
from scipy.optimize import minimize_scalar
from scipy.stats import ortho_group

if TYPE_CHECKING:
    from collections.abc import Callable

RASTRIGIN_LOWER_BOUND = -4.1
"""The lower bound of the Rastrigin benchmark."""

RASTRIGIN_UPPER_BOUND = 5.9
"""The upper bound of the Rastrigin benchmark."""


def rastrigin(x: ndarray) -> float:
    """Rastrigin, whose local minima are about one unit apart.

    Args:
        x: The design value.

    Returns:
        The objective value.
    """
    return 10.0 * x.size + float(np_sum(x**2 - 10.0 * cos(2.0 * pi * x)))


def rastrigin_gradient(x: ndarray) -> ndarray:
    """The gradient of :func:`.rastrigin`.

    Args:
        x: The design value.

    Returns:
        The gradient.
    """
    return 2.0 * x + 20.0 * pi * sin(2.0 * pi * x)


def ackley(x: ndarray) -> float:
    """Ackley, a nearly flat landscape with a deep narrow global basin.

    Args:
        x: The design value.

    Returns:
        The objective value.
    """
    n = x.size
    return float(
        -20.0 * exp(-0.2 * sqrt(np_sum(x**2) / n))
        - exp(np_sum(cos(2.0 * pi * x)) / n)
        + 20.0
        + e
    )


def ackley_gradient(x: ndarray) -> ndarray:
    """The gradient of :func:`.ackley`.

    Args:
        x: The design value.

    Returns:
        The gradient.
    """
    n = x.size
    norm = sqrt(np_sum(x**2) / n)
    # The first term is not differentiable at the origin, which is the optimum.
    first = 4.0 * exp(-0.2 * norm) * x / (n * norm) if norm > 1e-12 else zeros(n)
    second = 2.0 * pi * exp(np_sum(cos(2.0 * pi * x)) / n) * sin(2.0 * pi * x) / n
    return first + second


def styblinski_tang(x: ndarray) -> float:
    """Styblinski-Tang, whose optimum is at no remarkable coordinate.

    Args:
        x: The design value.

    Returns:
        The objective value.
    """
    return float(np_sum(x**4 - 16.0 * x**2 + 5.0 * x) / 2.0)


def styblinski_tang_gradient(x: ndarray) -> ndarray:
    """The gradient of :func:`.styblinski_tang`.

    Args:
        x: The design value.

    Returns:
        The gradient.
    """
    return (4.0 * x**3 - 32.0 * x + 5.0) / 2.0


def griewank(x: ndarray) -> float:
    """Griewank, whose many local minima sit on a wide quadratic bowl.

    Args:
        x: The design value.

    Returns:
        The objective value.
    """
    indexes = arange(1, x.size + 1)
    return float(1.0 + np_sum(x**2) / 4000.0 - prod(cos(x / sqrt(indexes))))


def griewank_gradient(x: ndarray) -> ndarray:
    """The gradient of :func:`.griewank`.

    Args:
        x: The design value.

    Returns:
        The gradient.
    """
    indexes = arange(1, x.size + 1)
    cosines = cos(x / sqrt(indexes))
    gradient = zeros(x.size)
    for i in range(x.size):
        others = prod(cosines[arange(x.size) != i])
        gradient[i] = x[i] / 2000.0 + others * sin(x[i] / sqrt(indexes[i])) / sqrt(
            indexes[i]
        )
    return gradient


@dataclass(frozen=True)
class Problem:
    """A multimodal benchmark problem."""

    name: str
    """The name of the problem."""

    objective: Callable[[ndarray], float]
    """The objective."""

    gradient: Callable[[ndarray], ndarray]
    """The gradient of the objective."""

    lower_bound: float
    """The lower bound of every component."""

    upper_bound: float
    """The upper bound of every component."""

    optimum: Callable[[int], float]
    """The global minimum, as a function of the dimension."""


SCHWEFEL_CONSTANT: Final[float] = 418.9828872724338
"""The constant of the Schwefel function per variable, the maximum of
$x \\sin\\sqrt{|x|}$ over $[-500, 500]$ to the precision of the literature."""


def schwefel(x: ndarray) -> float:
    """Schwefel 2.26, whose optimum is near the bound, far from the second best.

    The second best local minimum is at the other end of the domain, so that a
    search drawn toward the best minima found so far is led away from the
    optimum.

    Args:
        x: The design value.

    Returns:
        The objective value.
    """
    return float(SCHWEFEL_CONSTANT * x.size - np_sum(x * sin(sqrt(np_abs(x)))))


def schwefel_gradient(x: ndarray) -> ndarray:
    """The gradient of :func:`.schwefel`.

    Args:
        x: The design value.

    Returns:
        The gradient.
    """
    root = sqrt(np_abs(x))
    return -(sin(root) + 0.5 * root * cos(root))


@cache
def _schwefel_term_minimum() -> float:
    """Return the minimum of one term of :func:`.schwefel` over its bounds."""
    solution = minimize_scalar(
        lambda t: -t * float(sin(sqrt(abs(t)))),
        bounds=(400.0, 450.0),
        method="bounded",
        options={"xatol": 1e-12},
    )
    return SCHWEFEL_CONSTANT + float(solution.fun)


def _levy_w(x: ndarray) -> ndarray:
    """Return the change of variable of :func:`.levy`."""
    return 1.0 + (x - 1.0) / 4.0


def levy(x: ndarray) -> float:
    """Levy, in its form coupling each variable with the next one.

    The widespread form multiplies the term of each variable by a function of
    the same variable, which makes it separable; this one, that of Levy and
    Montalvo, multiplies it by a function of the next variable.

    Args:
        x: The design value.

    Returns:
        The objective value.
    """
    w = _levy_w(x)
    return float(
        sin(pi * w[0]) ** 2
        + np_sum((w[:-1] - 1.0) ** 2 * (1.0 + 10.0 * sin(pi * w[1:]) ** 2))
        + (w[-1] - 1.0) ** 2 * (1.0 + sin(2.0 * pi * w[-1]) ** 2)
    )


def levy_gradient(x: ndarray) -> ndarray:
    """The gradient of :func:`.levy`.

    Args:
        x: The design value.

    Returns:
        The gradient.
    """
    w = _levy_w(x)
    gradient = zeros(x.size)
    gradient[0] = 2.0 * pi * sin(pi * w[0]) * cos(pi * w[0])
    gradient[:-1] += 2.0 * (w[:-1] - 1.0) * (1.0 + 10.0 * sin(pi * w[1:]) ** 2)
    gradient[1:] += (w[:-1] - 1.0) ** 2 * 20.0 * pi * sin(pi * w[1:]) * cos(pi * w[1:])
    last = w[-1] - 1.0
    gradient[-1] += 2.0 * last * (1.0 + sin(2.0 * pi * w[-1]) ** 2) + last**2 * (
        4.0 * pi * sin(2.0 * pi * w[-1]) * cos(2.0 * pi * w[-1])
    )
    return gradient / 4.0


LUNACEK_CENTER: Final[float] = 2.5
"""The center of the funnel of the global minimum of :func:`.lunacek`."""


def _lunacek_parameters(n: int) -> tuple[float, float]:
    """Return the scale and the center of the second funnel of :func:`.lunacek`."""
    scale = 1.0 - 1.0 / (2.0 * float(sqrt(n + 20.0)) - 8.2)
    return scale, -float(sqrt((LUNACEK_CENTER**2 - 1.0) / scale))


def lunacek(x: ndarray) -> float:
    """Lunacek bi-Rastrigin, a Rastrigin function on two funnels.

    The funnel of the global minimum is the narrower one, so that a search
    following the overall trend of the function is led to the other one. The
    minimum of the two funnels couples the variables.

    Args:
        x: The design value.

    Returns:
        The objective value.
    """
    n = x.size
    scale, center = _lunacek_parameters(n)
    return float(
        min(
            np_sum((x - LUNACEK_CENTER) ** 2),
            n + scale * np_sum((x - center) ** 2),
        )
        + 10.0 * np_sum(1.0 - cos(2.0 * pi * (x - LUNACEK_CENTER)))
    )


def lunacek_gradient(x: ndarray) -> ndarray:
    """The gradient of :func:`.lunacek`, where the active funnel is unique.

    Args:
        x: The design value.

    Returns:
        The gradient.
    """
    n = x.size
    scale, center = _lunacek_parameters(n)
    first = np_sum((x - LUNACEK_CENTER) ** 2)
    second = n + scale * np_sum((x - center) ** 2)
    funnel = (
        2.0 * (x - LUNACEK_CENTER) if first <= second else 2.0 * scale * (x - center)
    )
    return funnel + 20.0 * pi * sin(2.0 * pi * (x - LUNACEK_CENTER))


MICHALEWICZ_STEEPNESS: Final[int] = 10
"""The steepness of the valleys of :func:`.michalewicz`."""


def michalewicz(x: ndarray) -> float:
    """Michalewicz, whose minima lie in narrow valleys of different widths.

    Args:
        x: The design value.

    Returns:
        The objective value.
    """
    indexes = arange(1, x.size + 1)
    return float(
        -np_sum(sin(x) * sin(indexes * x**2 / pi) ** (2 * MICHALEWICZ_STEEPNESS))
    )


def michalewicz_gradient(x: ndarray) -> ndarray:
    """The gradient of :func:`.michalewicz`.

    Args:
        x: The design value.

    Returns:
        The gradient.
    """
    m = 2 * MICHALEWICZ_STEEPNESS
    indexes = arange(1, x.size + 1)
    inner = indexes * x**2 / pi
    return -(
        cos(x) * sin(inner) ** m
        + sin(x) * m * sin(inner) ** (m - 1) * cos(inner) * 2.0 * indexes * x / pi
    )


@cache
def michalewicz_minimum(n: int) -> float:
    r"""Return the global minimum of :func:`.michalewicz`.

    The function is a sum of terms of one variable each, so that its minimum is
    the sum of the minima of the terms, each found on a fine grid of $[0, \\pi]$
    and refined by a bounded scalar minimization.

    Args:
        n: The number of variables.

    Returns:
        The global minimum.
    """
    m = 2 * MICHALEWICZ_STEEPNESS
    grid = linspace(0.0, pi, 200001)
    total = 0.0
    for i in range(1, n + 1):

        def term(t: float, i: int = i) -> float:
            return -float(sin(t) * sin(i * t**2 / pi) ** m)

        values = -sin(grid) * sin(i * grid**2 / pi) ** m
        k = int(values.argmin())
        step = grid[1] - grid[0]
        solution = minimize_scalar(
            term,
            bounds=(max(0.0, grid[k] - step), min(pi, grid[k] + step)),
            method="bounded",
            options={"xatol": 1e-12},
        )
        total += min(float(solution.fun), float(values[k]))
    return total


ROTATION_SEED: Final[int] = 20260
"""The seed of the rotations of the rotated problems."""


@cache
def rotation(n: int) -> ndarray:
    """Return the rotation of the rotated problems in a dimension.

    Args:
        n: The number of variables.

    Returns:
        A random orthogonal matrix, the same at every call.
    """
    return ortho_group.rvs(n, random_state=ROTATION_SEED)


def _rotated_value(
    function: Callable[[ndarray], float], center: float, x: ndarray
) -> float:
    """Return a function of the rotation of a point about its minimizer.

    Args:
        function: The function.
        center: The value of every component of the minimizer.
        x: The design value.

    Returns:
        The value.
    """
    return function(center + rotation(x.size) @ (x - center))


def _rotated_gradient(
    gradient: Callable[[ndarray], ndarray], center: float, x: ndarray
) -> ndarray:
    """Return the gradient of :func:`._rotated_value`.

    Args:
        gradient: The gradient of the function.
        center: The value of every component of the minimizer.
        x: The design value.

    Returns:
        The gradient.
    """
    matrix = rotation(x.size)
    return matrix.T @ gradient(center + matrix @ (x - center))


STYBLINSKI_TANG_MINIMIZER: Final[float] = -2.903534027771177
"""Every component of the minimizer of :func:`.styblinski_tang`."""

STYBLINSKI_TANG_MINIMUM: Final[float] = -39.16616570377142
"""The minimum of :func:`.styblinski_tang` per variable."""


N_MULTIMODAL: Final[int] = 2
"""The number of multimodal variables of :func:`.partly_multimodal`."""


def partly_multimodal(x: ndarray) -> float:
    """Rastrigin on the first variables, a paraboloid on the others.

    The other problems are multimodal in every variable, which is the worst case
    for a subdivision refining only some of them: whatever is left unsubdivided
    keeps several basins inside each box, and the local solve returns the one it
    starts in. This one concentrates the multimodality in
    :data:`.N_MULTIMODAL` variables, which is the case a partial refinement is
    for, and the shape of an industrial problem whose difficulty lies in a few
    parameters.

    Args:
        x: The design value.

    Returns:
        The objective value.
    """
    head, tail = x[:N_MULTIMODAL], x[N_MULTIMODAL:]
    return float(np_sum(10.0 + head**2 - 10.0 * cos(2.0 * pi * head)) + np_sum(tail**2))


def partly_multimodal_gradient(x: ndarray) -> ndarray:
    """The gradient of :func:`.partly_multimodal`.

    Args:
        x: The design value.

    Returns:
        The gradient.
    """
    gradient = 2.0 * x
    head = x[:N_MULTIMODAL]
    gradient[:N_MULTIMODAL] += 20.0 * pi * sin(2.0 * pi * head)
    return gradient


RASTRIGIN_SCALES: Final[dict[str, float]] = {"milli": 1e-3, "kilo": 1e3}
"""The factors of the scaled Rastrigin functions, by the suffix of their name.

They test whether a setting of the method expressed relative to the spread of
the objective, as the headroom factor of the swept convexity, holds when the
range of the objective changes by three decades either way.
"""


def _scaled(function: Callable[[ndarray], Any], scale: float, x: ndarray) -> Any:
    """Return a function or a gradient multiplied by a factor.

    Args:
        function: The function or the gradient.
        scale: The factor.
        x: The design value.

    Returns:
        The scaled value.
    """
    return scale * function(x)


MICHALEWICZ_LOWER_BOUND = -0.55
"""The lower bound of the Michalewicz benchmark.

The function is defined on $[0, \\pi]$, where its second component has its
minimizer at $\\pi/2$, the face between two boxes for an even number of
subdivisions. Outside this interval every term is non-negative, so that the
bounds can be widened without changing the minimum; with $[-0.55, 3.35]$, every
component of the minimizer in up to twenty dimensions lies at least $2.8\\%$ of
an interval from a face of its box, with two or ten subdivisions."""

MICHALEWICZ_UPPER_BOUND = 3.35
"""The upper bound of the Michalewicz benchmark."""

SHIFTED_LOWER_BOUND = -4.6
"""The lower bound of the shifted Styblinski-Tang benchmarks.

With the bounds $[-4.9, 5.1]$ of the other studies and ten subdivisions, the
minimizer $-2.9035$ lies $0.0035$ from a face of its box; with $[-4.6, 5.4]$, it
lies at $0.30$ of its interval with ten subdivisions and $0.34$ with two.

The bounds of the problems suffixed ``_shifted`` and of the problems added for
:mod:`benchmarks.run_problems` place every component of the minimizer between
$15\\%$ and $35\\%$ or between $65\\%$ and $85\\%$ of its interval, with two
and with ten subdivisions, so that it lies neither near a face nor near the
centre of its box, from which the sub-problems start; the Michalewicz function,
whose components cluster near $\\pi/2$, is the exception."""

SHIFTED_UPPER_BOUND = 5.4
"""The upper bound of the shifted Styblinski-Tang benchmarks."""


PROBLEMS: dict[str, Problem] = {
    problem.name: problem
    for problem in (
        Problem(
            "rastrigin",
            rastrigin,
            rastrigin_gradient,
            RASTRIGIN_LOWER_BOUND,
            RASTRIGIN_UPPER_BOUND,
            lambda n: 0.0,  # noqa: ARG005
        ),
        Problem(
            "ackley",
            ackley,
            ackley_gradient,
            -28.7,
            34.9,
            lambda n: 0.0,  # noqa: ARG005
        ),
        Problem(
            "styblinski_tang",
            styblinski_tang,
            styblinski_tang_gradient,
            -4.9,
            5.1,
            lambda n: STYBLINSKI_TANG_MINIMUM * n,
        ),
        Problem(
            "griewank",
            griewank,
            griewank_gradient,
            -58.1,
            61.9,
            lambda n: 0.0,  # noqa: ARG005
        ),
        *(
            Problem(
                f"rastrigin_{label}",
                partial(_scaled, rastrigin, scale),
                partial(_scaled, rastrigin_gradient, scale),
                RASTRIGIN_LOWER_BOUND,
                RASTRIGIN_UPPER_BOUND,
                lambda n: 0.0,  # noqa: ARG005
            )
            for label, scale in RASTRIGIN_SCALES.items()
        ),
        Problem(
            "schwefel",
            schwefel,
            schwefel_gradient,
            -497.3,
            502.7,
            lambda n: n * _schwefel_term_minimum(),
        ),
        Problem(
            "levy",
            levy,
            levy_gradient,
            -11.6,
            8.4,
            lambda n: 0.0,  # noqa: ARG005
        ),
        Problem(
            "lunacek",
            lunacek,
            lunacek_gradient,
            -3.8,
            6.2,
            lambda n: 0.0,  # noqa: ARG005
        ),
        Problem(
            "michalewicz",
            michalewicz,
            michalewicz_gradient,
            MICHALEWICZ_LOWER_BOUND,
            MICHALEWICZ_UPPER_BOUND,
            michalewicz_minimum,
        ),
        Problem(
            "rastrigin_rotated",
            partial(_rotated_value, rastrigin, 0.0),
            partial(_rotated_gradient, rastrigin_gradient, 0.0),
            -3.3,
            6.7,
            lambda n: 0.0,  # noqa: ARG005
        ),
        Problem(
            "styblinski_tang_rotated",
            partial(_rotated_value, styblinski_tang, STYBLINSKI_TANG_MINIMIZER),
            partial(
                _rotated_gradient, styblinski_tang_gradient, STYBLINSKI_TANG_MINIMIZER
            ),
            SHIFTED_LOWER_BOUND,
            SHIFTED_UPPER_BOUND,
            lambda n: STYBLINSKI_TANG_MINIMUM * n,
        ),
        Problem(
            "rastrigin_shifted",
            rastrigin,
            rastrigin_gradient,
            -3.3,
            6.7,
            lambda n: 0.0,  # noqa: ARG005
        ),
        Problem(
            "ackley_shifted",
            ackley,
            ackley_gradient,
            -23.8,
            39.8,
            lambda n: 0.0,  # noqa: ARG005
        ),
        Problem(
            "griewank_shifted",
            griewank,
            griewank_gradient,
            -15.0,
            105.0,
            lambda n: 0.0,  # noqa: ARG005
        ),
        Problem(
            "styblinski_tang_shifted",
            styblinski_tang,
            styblinski_tang_gradient,
            SHIFTED_LOWER_BOUND,
            SHIFTED_UPPER_BOUND,
            lambda n: STYBLINSKI_TANG_MINIMUM * n,
        ),
        Problem(
            "partly_multimodal",
            partly_multimodal,
            partly_multimodal_gradient,
            RASTRIGIN_LOWER_BOUND,
            RASTRIGIN_UPPER_BOUND,
            lambda n: 0.0,  # noqa: ARG005
        ),
    )
}
"""The benchmark problems, by name."""


@cache
def _harmonic_beam(case: str, frequency: float, n: int) -> Any:
    """Return the beam of :mod:`benchmarks.structure.harmonic_beam`."""
    from benchmarks.structure.harmonic_beam import HarmonicBeam  # noqa: PLC0415

    return HarmonicBeam(case, n, frequency)


def _beam_value(case: str, frequency: float, x: ndarray) -> float:
    """Return the logarithm of the amplitude of the beam."""
    return _harmonic_beam(case, frequency, x.size)(x)[0]


def _beam_gradient(case: str, frequency: float, x: ndarray) -> ndarray:
    """Return the gradient of :func:`._beam_value`."""
    return _harmonic_beam(case, frequency, x.size)(x)[1]


PROBLEMS.update({
    f"beam_{case}_{frequency}": Problem(
        f"beam_{case}_{frequency}",
        partial(_beam_value, case, float(frequency)),
        partial(_beam_gradient, case, float(frequency)),
        0.0,
        1.0,
        lambda n: float("nan"),  # noqa: ARG005
    )
    for case in ("clamped", "simple")
    for frequency in ("1.5", "3", "6")
})


class Counter:
    """A counter of the calls to an objective and to its gradient.

    The two are counted apart, because a method using the gradient and one that
    does not cannot be compared on the number of objective evaluations alone.
    """

    def __init__(self, problem: Problem) -> None:
        """
        Args:
            problem: The problem to count the calls to.
        """  # noqa: D205, D212
        self.problem = problem
        self.n_objective = 0
        self.n_gradient = 0
        self.best = float("inf")
        self.calls: list[tuple[bool, float]] = []
        """Whether each call was to the gradient, and the best value after it."""

    def objective(self, x: ndarray) -> float:
        """Return the objective value and count the call.

        Args:
            x: The design value.

        Returns:
            The objective value.
        """
        self.n_objective += 1
        value = self.problem.objective(x)
        self.best = min(self.best, value)
        self.calls.append((False, self.best))
        return value

    def gradient(self, x: ndarray) -> ndarray:
        """Return the gradient and count the call.

        Args:
            x: The design value.

        Returns:
            The gradient.
        """
        self.n_gradient += 1
        self.calls.append((True, self.best))
        return self.problem.gradient(x)

    def truncate(self, budget: int) -> None:
        """Discard the objective evaluations beyond a budget.

        For the methods using no gradient which cannot be stopped from their
        objective, such as DIRECT, which ends its current iteration after
        ``maxfun`` evaluations.

        Args:
            budget: The budget in objective evaluations.
        """
        if self.n_objective > budget:
            self.calls = self.calls[:budget]
            self.n_objective = budget
            self.best = self.calls[-1][1]

    def cost(self, dimension: int, adjoint: bool) -> int:
        """Return the equivalent number of objective evaluations.

        Args:
            dimension: The number of design variables.
            adjoint: Whether the gradient costs one objective evaluation, as an
                adjoint does, rather than ``dimension`` of them, as finite
                differences do.

        Returns:
            The equivalent number of objective evaluations.
        """
        weight = 1 if adjoint else dimension
        return self.n_objective + weight * self.n_gradient

    def history(self, dimension: int, adjoint: bool) -> tuple[float, ...]:
        """Return the best value after each equivalent objective evaluation.

        This is the history a data profile reads, whose value at index ``i`` is
        taken as obtained with ``i + 1`` evaluations, so a gradient spans as
        many entries as it costs.

        Args:
            dimension: The number of design variables.
            adjoint: Whether the gradient costs one objective evaluation.

        Returns:
            The best value after each equivalent evaluation, infinite before the
            first objective evaluation.
        """
        weight = 1 if adjoint else dimension
        history = []
        for is_gradient, best in self.calls:
            history.extend([best] * (weight if is_gradient else 1))

        return tuple(history)


class Objective(Discipline):
    """A GEMSEO discipline wrapping a counted objective."""

    def __init__(self, counter: Counter, dimension: int) -> None:
        """
        Args:
            counter: The counter of the calls.
            dimension: The number of design variables.
        """  # noqa: D205, D212
        super().__init__()
        self._counter = counter
        self.io.input_grammar.update_from_data({"x": zeros(dimension)})
        self.io.output_grammar.update_from_data({"f": zeros(1)})
        self.default_input_data = {"x": zeros(dimension)}

    def _run(self, input_data):  # noqa: ANN001, ANN202
        return {"f": array([self._counter.objective(input_data["x"])])}

    def _compute_jacobian(self, input_names=(), output_names=()) -> None:  # noqa: ANN001
        self._init_jacobian(input_names, output_names)
        self.jac["f"]["x"] = atleast_2d(self._counter.gradient(self.io.data["x"]))


class Rastrigin(Objective):
    """The Rastrigin function, kept for the enumeration benchmark."""

    def __init__(self, size: int = 2) -> None:
        """
        Args:
            size: The number of design variables.
        """  # noqa: D205, D212
        super().__init__(Counter(PROBLEMS["rastrigin"]), size)
        self.size = size

    @property
    def n_executions(self) -> int:
        """The number of evaluations of the objective."""
        return self._counter.n_objective
