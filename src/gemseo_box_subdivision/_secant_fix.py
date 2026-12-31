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
r"""Make the adaptive convexification of the master satisfy its inequalities.

The adaptive convexification corrects the slope $s_k$ of the cut at each design
$\alpha_k$ of the history so that the cut passes below every other design
$\alpha_j$ by the convexity margin $m$:

$$f_k + (s_k - c_k) \cdot (\alpha_j - \alpha_k) \le f_j - m
\quad\Longleftrightarrow\quad
c_k \cdot (\alpha_j - \alpha_k) \ge r_{kj}
= s_k \cdot (\alpha_j - \alpha_k) - (f_j - f_k) + m.$$

The master writes the correction as $c_k = \Delta_k \delta$, with $\Delta_k$ the
matrix of the differences $\alpha_j - \alpha_k$, sets the negative $r_{kj}$ to
zero and solves $\Delta_k^\top \Delta_k \delta = r_k$ in the least-squares sense.
With more designs than binaries, the system is overdetermined and its
least-squares solution leaves inequalities violated: the cut then passes above
designs it has evaluated.

The correction of the master is kept for every cut it makes pass below every
other design by the margin. For the other cuts, the equalities of the master are
asked on a selection of the designs only: the most violated design first, then,
while an inequality is violated, the most violated one, with at most as many
designs as binaries. The correction is the least one meeting the equalities of
the selection; the designs left out are dominated by the selection, their
inequalities holding. Where the equalities of a selection cannot all be met,
the correction is the smallest one satisfying the inequalities,
$\min \|c_k\|$ subject to $\Delta_k^\top c_k \ge r_k$, a least-distance problem
solved exactly by non-negative least squares (Lawson and Hanson, *Solving Least
Squares Problems*, 1974, chapter 23). The designs equal to $\alpha_k$ give no
inequality and are left out. The least-distance problem always has a solution:
for distinct one-hot designs with as many ones each, $c_k = -M \alpha_k$
satisfies every inequality for $M$ large enough. Where the cut already satisfies
them all, the slope is kept.

Within :func:`correction` with the mode ``"hamming"``, the cuts missing a
design are corrected by $c_k = -t \alpha_k$ instead, $t$ being the least that
satisfies every inequality: the cut is lowered by $t$ for each binary of
$\alpha_k$ a design changes, at the designs not evaluated too.

Within :func:`correction` with the mode ``"fitted"``, the slopes are not corrected
but replaced by coefficients fitted to every box solved, see
:mod:`gemseo_box_subdivision._fitted_coefficients`; the inequalities above are then
not enforced and the margin is not used. The master fits the objective at the
feasible and infeasible designs together, and each constraint violation apart.

The bilateral adaptation of the master, which asks for the equalities, is left
to the master. The correction applies within :func:`installed` only.
"""

from __future__ import annotations

from contextlib import contextmanager
from typing import TYPE_CHECKING
from typing import Any

from gemseo_bilevel_outer_approximation.algos.opt.core.outer_approximation_optimizer import (  # noqa: E501
    OuterApproximationOptimizer,
)
from numpy import abs as np_abs
from numpy import any as np_any
from numpy import argmax
from numpy import array
from numpy import asarray
from numpy import atleast_2d
from numpy import inf
from numpy import maximum
from numpy import ndarray
from numpy import vstack
from numpy import zeros
from numpy.linalg import lstsq as numpy_lstsq
from scipy.optimize import nnls

from gemseo_box_subdivision._fitted_coefficients import fit

if TYPE_CHECKING:
    from collections.abc import Iterable
    from collections.abc import Iterator

_NAME = "_update_sensitivities_wt_secant_method"
"""The method of the master computing the corrected slopes."""

_original = getattr(OuterApproximationOptimizer, _NAME)
"""The method of the master."""

_original_solve = OuterApproximationOptimizer._solve_milp
"""The method solving the mixed-integer linear problem when :func:`installed` opens.

Another patch may be in place then, which is wrapped and restored."""

_WEIGHTS = "_OuterApproximationOptimizer__apply_weights"
"""The method of the master weighting the binaries in the trust region."""

_TOLERANCE = 1e-9
"""The violation tolerated, relative to the largest right-hand side."""


def least_distance(matrix: ndarray, bounds: ndarray) -> ndarray:
    r"""Return the vector of least norm satisfying linear inequalities.

    The solution scales with the right-hand side, which is therefore divided by
    its largest magnitude before the solve and the solution multiplied by it
    after: the test of infeasibility, on the last residual, is then relative.

    Args:
        matrix: The matrix $G$ of the inequalities, one row per inequality.
        bounds: Their right-hand side $h$, with at least one positive entry.

    Returns:
        The solution of $\min \|x\|$ subject to $G x \ge h$.

    Raises:
        ValueError: When the inequalities have no solution.
    """
    n_rows, n_columns = matrix.shape
    scale = np_abs(bounds).max()
    system = vstack([matrix.T, bounds[None, :] / scale])
    target = zeros(n_columns + 1)
    target[-1] = 1.0
    weights, _ = nnls(system, target, maxiter=50 * (n_columns + 1 + n_rows))
    residual = system @ weights - target
    if abs(residual[-1]) < 1e-12:  # noqa: PLR2004
        msg = "The inequalities of the convexification have no solution."
        raise ValueError(msg)

    return -scale * residual[:n_columns] / residual[-1]


def _violations(differences: ndarray, bounds: ndarray, correction: ndarray) -> ndarray:
    """Return by how much a correction misses each inequality, zero if it holds."""
    return bounds - differences @ correction


def _selected_correction(differences: ndarray, bounds: ndarray) -> ndarray:
    """Return a correction meeting every inequality from equalities on a few.

    The designs are selected one at a time, the most violated first, and the
    correction is the least one meeting the equalities of the master on the
    selection; the others are dominated once they hold. The selection never
    holds more designs than binaries. Where its equalities cannot all be met,
    the correction is the least one meeting the inequalities,
    :func:`least_distance`, which always exists.

    Args:
        differences: The differences of the designs with the one of the cut.
        bounds: The right-hand sides of the inequalities.

    Returns:
        The correction.
    """
    tolerance = _TOLERANCE * max(1.0, float(np_abs(bounds).max()))
    selection = [int(argmax(bounds))]
    while len(selection) <= differences.shape[1]:
        matrix = differences[selection]
        target = maximum(bounds[selection], 0.0)
        correction = numpy_lstsq(matrix, target, rcond=None)[0]
        if np_abs(matrix @ correction - target).max() > tolerance:
            break

        violations = _violations(differences, bounds, correction)
        worst = int(argmax(violations))
        if violations[worst] <= tolerance:
            return correction

        if worst in selection:
            break

        selection.append(worst)

    return least_distance(differences, bounds)


def _hamming_correction(
    differences: ndarray, bounds: ndarray, design: ndarray
) -> ndarray:
    r"""Return the least multiple of the design meeting every inequality.

    The correction is $c = -t \alpha_k$: it lowers the cut at any design
    $\alpha$ by $t \alpha_k \\cdot (\alpha_k - \alpha)$, the number of ones of
    $\alpha_k$ that $\alpha$ does not have, at the designs not evaluated too, so
    that a margin growing without bound lowers the cut everywhere but at
    $\alpha_k$. Where a design has every one of $\alpha_k$, no multiple lowers
    the cut there, and the correction is :func:`least_distance`, as it is where
    the multiple leaves an inequality violated, which designs that are not
    one-hot allow.

    Args:
        differences: The differences of the designs with the one of the cut.
        bounds: The right-hand sides of the inequalities.
        design: The design of the cut.

    Returns:
        The correction.
    """
    distances = -(differences @ design)
    violated = bounds > 0.0
    if (distances[violated] <= 0.0).any():
        return least_distance(differences, bounds)

    correction = -float((bounds[violated] / distances[violated]).max()) * design
    tolerance = _TOLERANCE * max(1.0, float(np_abs(bounds).max()))
    if _violations(differences, bounds, correction).max() > tolerance:
        return least_distance(differences, bounds)

    return correction


def corrected_slopes(
    alpha_hist: Iterable[ndarray],
    slopes_hist: Iterable[ndarray],
    fopt_hist: Iterable[float],
    min_dfk: float,
    master_slopes: Iterable[ndarray] | None = None,
    mode: str = "selection",
) -> list[ndarray]:
    """Return the slopes corrected so that each cut passes below the others.

    Args:
        alpha_hist: The designs.
        slopes_hist: The slopes of the cuts at the designs.
        fopt_hist: The values of the objective at the designs.
        min_dfk: The convexity margin.
        master_slopes: The slopes corrected by the master, kept for the cuts
            they make pass below every other design by the margin.
            If ``None``, every cut is corrected by :func:`_selected_correction`.
            Used by the ``"selection"`` mode only.
        mode: The correction of the cuts missing a design by the margin,
            ``"selection"``, see :func:`_selected_correction`, or ``"hamming"``,
            see :func:`_hamming_correction`.

    Returns:
        The corrected slopes, each with the shape of its slope.
    """
    designs = array([asarray(alpha).real.ravel() for alpha in alpha_hist])
    values = asarray([float(asarray(value).real) for value in fopt_hist])
    master_slopes = None if master_slopes is None else list(master_slopes)
    corrected = []
    for k, slope in enumerate(slopes_hist):
        slope = asarray(slope).real
        flat = slope.ravel()
        differences = designs - designs[k]
        # Binary designs: their differences are exact.
        kept = np_any(differences != 0.0, axis=1)  # noqa: RUF069
        differences = differences[kept]
        bounds = differences @ flat - (values[kept] - values[k]) + min_dfk
        if not bounds.size or (bounds <= 0.0).all():
            corrected.append(slope.copy())
            continue

        if mode == "hamming":
            correction = _hamming_correction(differences, bounds, designs[k])
            corrected.append((flat - correction).reshape(slope.shape))
            continue

        if master_slopes is not None:
            master = asarray(master_slopes[k]).real.reshape(slope.shape)
            tolerance = _TOLERANCE * max(1.0, float(np_abs(bounds).max()))
            missed = _violations(differences, bounds, flat - master.ravel())
            if missed.max() <= tolerance:
                corrected.append(master)
                continue

        correction = _selected_correction(differences, bounds)
        corrected.append((flat - correction).reshape(slope.shape))

    return corrected


def _highest_cut(
    self: OuterApproximationOptimizer,
    alpha_hist: list[ndarray],
    values_hist: list[Any],
    shape: tuple[int, ...],
    kappa: float,
) -> tuple[list[ndarray], list[ndarray], list[Any]]:
    """Return the only useful cut among those with the fitted coefficients.

    The cuts have the same coefficients, one through each box solved, so that the
    highest one makes the others redundant. It is written at the last design.

    Args:
        self: The master, which holds the sizes of the catalogues.
        alpha_hist: The designs.
        values_hist: The values at the designs, of one or several outputs.
        shape: The shape of a slope.
        kappa: The number of standard deviations subtracted from the coefficients.

    Returns:
        The slope, the design and the value of the cut, as histories of one item.
    """
    designs = array([asarray(alpha).real.ravel() for alpha in alpha_hist])
    values = array([asarray(value).real.ravel() for value in values_hist])
    sizes = [
        self.n_catalogues[name]
        for name in self.design_space.variable_names
        for _ in range(self.n_members[name])
    ]
    slope = array([fit(designs, v, sizes, kappa) for v in values.T])
    value = (values + (designs[-1] - designs) @ slope.T).max(axis=0)
    last = asarray(values_hist[-1])
    return (
        [slope.reshape(shape)],
        [designs[-1]],
        [value.reshape(last.shape) if last.shape else float(value[0])],
    )


def _solve_fitted(  # noqa: PLR0917
    self: OuterApproximationOptimizer,
    slopes_hist: list[ndarray],
    alpha_hist: list[ndarray],
    fopt_hist: list[float],
    ineq_constr_alpha: list[ndarray],
    ineq_constraint_violation_hist: list[ndarray],
    ineq_constraint_violation_jac_hist: list[ndarray],
    eq_constr_alpha: list[ndarray],
    eq_constraint_violation_hist: list[ndarray],
    eq_constraint_violation_jac_hist: list[ndarray],
    eliminated_alpha: list[ndarray],
    infeasible_slopes_hist: list[ndarray],
    infeasible_alpha_hist: list[ndarray],
    infeasible_fopt_hist: list[float],
    retained_alpha: ndarray,
    current_step: float,
) -> Any:
    """Solve the master with the coefficients fitted to every box solved.

    The arguments are those of the method of the master. The objective is fitted at
    the feasible and infeasible designs together, the constraint violations apart.
    Where every box within the radius is solved, the radius is doubled for this
    probe until a box is left, instead of ending the run.

    Returns:
        What the master returns.

    Raises:
        NotImplementedError: When the master has equality constraints or several
            inequality constraints, whose histories it does not tell apart.
    """
    n_feasible, n_infeasible = len(alpha_hist), len(infeasible_alpha_hist)
    # The master excludes a box solved only once it proposes it again.
    excluded = {
        asarray(alpha).real.tobytes(): alpha
        for alpha in [*eliminated_alpha, *alpha_hist, *infeasible_alpha_hist]
    }.values()
    if n_feasible + n_infeasible < 2:  # noqa: PLR2004
        kappa = None
    else:
        probe = getattr(self, "_probe", -1) + 1
        self._probe = probe
        kappa = KAPPAS[probe % len(KAPPAS)]
        slopes_hist, alpha_hist, fopt_hist = _highest_cut(
            self,
            alpha_hist + infeasible_alpha_hist,
            fopt_hist + infeasible_fopt_hist,
            asarray([*slopes_hist, *infeasible_slopes_hist][0]).shape,
            kappa,
        )
        infeasible_slopes_hist = []
        infeasible_alpha_hist = []
        infeasible_fopt_hist = []

    if len(ineq_constr_alpha) > 1:
        # The violations are not lowered: a box is not tried for being unknown.
        if len({asarray(a).real.tobytes() for a in ineq_constr_alpha}) < len(
            ineq_constr_alpha
        ):
            msg = "The fitted cuts take one inequality constraint in the master."
            raise NotImplementedError(msg)

        (
            ineq_constraint_violation_jac_hist,
            ineq_constr_alpha,
            ineq_constraint_violation_hist,
        ) = _highest_cut(
            self,
            ineq_constr_alpha,
            ineq_constraint_violation_hist,
            asarray(ineq_constraint_violation_jac_hist[0]).shape,
            0.0,
        )

    if len(eq_constr_alpha):
        msg = "The fitted cuts take no equality constraint in the master."
        raise NotImplementedError(msg)

    weights = getattr(self, _WEIGHTS)(retained_alpha)
    n_variables = sum(self.n_members.values())
    radius = current_step
    while True:
        # A box beyond the radius is excluded by the trust region already.
        near = [
            alpha
            for alpha in excluded
            if weights @ alpha >= weights.sum() - radius - 1e-9
        ]
        solution = _original_solve(
            self,
            slopes_hist,
            alpha_hist,
            fopt_hist,
            ineq_constr_alpha,
            ineq_constraint_violation_hist,
            ineq_constraint_violation_jac_hist,
            eq_constr_alpha,
            eq_constraint_violation_hist,
            eq_constraint_violation_jac_hist,
            near,
            infeasible_slopes_hist,
            infeasible_alpha_hist,
            infeasible_fopt_hist,
            retained_alpha,
            current_step=radius,
        )
        if radius >= n_variables or _is_new(self, solution):
            break
        radius = min(2.0 * max(radius, 1.0), n_variables)

    # The master reads the size of the histories to keep off those it is given.
    self.feasible_history_size = min(
        n_feasible + self.n_parallel_points, self._max_feasible_history_size
    )
    self.infeasible_history_size = min(
        n_infeasible + self.n_parallel_points, self._max_infeasible_history_size
    )
    return solution


def _solve_milp(self: OuterApproximationOptimizer, *args: Any, **kwargs: Any) -> Any:
    """Solve the master, with the fitted coefficients if they are asked for.

    Args:
        self: The master.
        *args: The arguments of the master.
        **kwargs: The keyword arguments of the master.

    Returns:
        What the master returns.
    """
    if _mode != FITTED:
        return _original_solve(self, *args, **kwargs)

    # The fitted cuts estimate the objective and do not underestimate it, so
    # that the solution of the master is not a bound on which to stop.
    self.epsilon = inf
    return _solve_fitted(self, *args, **kwargs)


def _is_new(self: OuterApproximationOptimizer, solution: Any) -> bool:
    """Return whether the master proposes a box not solved yet.

    Args:
        self: The master.
        solution: What the master returns: the box, its estimate and whether the
            problem has a solution, or nothing.

    Returns:
        Whether the box is new.
    """
    return (
        solution is not None
        and bool(solution[2])
        and not self._is_previously_computed(atleast_2d(solution[0]))
    )


def _update_sensitivities_wt_secant_method(
    self: OuterApproximationOptimizer,
    alpha_hist: Iterable[ndarray],
    slopes_hist: Iterable[ndarray],
    fopt_hist: Iterable[float],
    min_dfk: float,
) -> Any:
    """Correct the slopes as the master does, unless a cut misses a design.

    Args:
        self: The master.
        alpha_hist: The designs.
        slopes_hist: The slopes of the cuts at the designs.
        fopt_hist: The values of the objective at the designs.
        min_dfk: The convexity margin.

    Returns:
        The corrected slopes.
    """
    if _mode == "hamming" and not self.use_bilateral_adaptation:
        return corrected_slopes(
            alpha_hist, slopes_hist, fopt_hist, min_dfk, mode="hamming"
        )

    master = _original(self, alpha_hist, slopes_hist, fopt_hist, min_dfk)
    if self.use_bilateral_adaptation:
        return master

    return corrected_slopes(alpha_hist, slopes_hist, fopt_hist, min_dfk, master)


_depth = 0
"""How many :func:`installed` contexts are open."""

MODES = ("selection", "hamming")
"""The corrections of the cuts missing a design by the margin."""

FITTED = "fitted"
"""The replacement of the slopes by coefficients fitted to every box solved."""

KAPPAS: tuple[float, ...] = (0.0, 1.0, 2.0)
"""The numbers of standard deviations subtracted by the probes, in turn."""

_mode = "hamming"
"""The correction applied, one of :data:`MODES` or :data:`FITTED`."""


@contextmanager
def correction(mode: str) -> Iterator[None]:
    """Correct the cuts missing a design by the margin as ``mode`` says.

    Args:
        mode: One of :data:`MODES` or :data:`FITTED`.

    Yields:
        Nothing.

    Raises:
        ValueError: When the mode is unknown.
    """
    global _mode  # noqa: PLW0603
    if mode not in {*MODES, FITTED}:
        msg = f"The correction must be one of {[*MODES, FITTED]}; got {mode!r}."
        raise ValueError(msg)

    previous, _mode = _mode, mode
    try:
        yield
    finally:
        _mode = previous


@contextmanager
def installed() -> Iterator[None]:
    """Make the master correct its slopes with :func:`corrected_slopes`.

    The contexts nest: the method of the master is restored when the outermost
    one closes.

    Yields:
        Nothing.
    """
    global _depth, _original_solve  # noqa: PLW0603
    if not _depth:
        _original_solve = OuterApproximationOptimizer._solve_milp
        setattr(
            OuterApproximationOptimizer, _NAME, _update_sensitivities_wt_secant_method
        )
        OuterApproximationOptimizer._solve_milp = _solve_milp
    _depth += 1
    try:
        yield
    finally:
        _depth -= 1
        if not _depth:
            setattr(OuterApproximationOptimizer, _NAME, _original)
            OuterApproximationOptimizer._solve_milp = _original_solve
