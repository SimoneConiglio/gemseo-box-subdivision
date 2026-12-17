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
"""Tests for the adaptive convexification solving its inequalities."""

from __future__ import annotations

import pytest
from gemseo_bilevel_outer_approximation.algos.opt.core.outer_approximation_optimizer import (  # noqa: E501
    OuterApproximationOptimizer,
)
from numpy import array
from numpy import cos
from numpy import eye
from numpy.random import default_rng
from numpy.testing import assert_allclose

from gemseo_box_subdivision import _master_fixes
from gemseo_box_subdivision import _secant_fix

MARGIN = 0.1


def _history(n_variables: int, n_designs: int, seed: int = 1):  # noqa: ANN202
    """Return distinct one-hot designs, values and random slopes."""
    rng = default_rng(seed)
    designs = {}
    while len(designs) < n_designs:
        levels = rng.integers(0, 2, n_variables)
        designs[tuple(levels)] = eye(2)[levels].ravel()
    alphas = list(designs.values())
    values = [float(cos(3.0 * a[1::2]).sum() + a[1::2].sum()) for a in alphas]
    slopes = [rng.normal(size=2 * n_variables) for _ in alphas]
    return alphas, slopes, values


def _worst_gap(alphas, slopes, values) -> float:  # noqa: ANN001
    """Return the least gap ``f_j - m - (f_k + s_k . (a_j - a_k))``."""
    worst = 0.0
    for k, slope in enumerate(slopes):
        for j, alpha in enumerate(alphas):
            if j != k:
                gap = values[j] - MARGIN - values[k] - slope @ (alpha - alphas[k])
                worst = min(worst, gap)
    return worst


@pytest.mark.parametrize(("n_variables", "n_designs"), [(5, 8), (5, 30), (20, 80)])
def test_inequalities_satisfied(n_variables: int, n_designs: int) -> None:
    """Every cut passes below every other design, more designs than binaries or not."""
    alphas, slopes, values = _history(n_variables, n_designs)
    corrected = _secant_fix.corrected_slopes(alphas, slopes, values, MARGIN)
    assert _worst_gap(alphas, corrected, values) > -1e-8


def test_master_violates_them() -> None:
    """The least squares of the master leave inequalities violated.

    With more designs than binaries; this is what the correction is for.
    """
    alphas, slopes, values = _history(5, 30)
    master = OuterApproximationOptimizer.__new__(OuterApproximationOptimizer)
    master.use_bilateral_adaptation = False
    corrected = _secant_fix._original(master, alphas, slopes, values, MARGIN)
    assert _worst_gap(alphas, corrected, values) < -1e-3


def test_slope_kept_where_satisfied() -> None:
    """A cut already below every other design by the margin is not changed."""
    alphas = [array([1.0, 0.0]), array([0.0, 1.0])]
    slopes = [array([0.0, 0.0]), array([0.0, 0.0])]
    corrected = _secant_fix.corrected_slopes(alphas, slopes, [0.0, 0.0], -1.0)
    assert_allclose(corrected[0], slopes[0])
    assert_allclose(corrected[1], slopes[1])


def test_least_correction() -> None:
    """One violated inequality is corrected by the least change of slope."""
    alphas = [array([1.0, 0.0]), array([0.0, 1.0])]
    slopes = [array([0.0, 2.0]), array([0.0, 0.0])]
    # The cut at the first design predicts 2 at the second, valued 0: the
    # correction c satisfies c . (-1, 1) >= 2 + 0.1 with the least norm.
    corrected = _secant_fix.corrected_slopes(alphas, slopes, [0.0, 0.0], MARGIN)
    assert_allclose(corrected[0], [1.05, 0.95])


def test_same_design_ignored() -> None:
    """A design repeated in the history gives no inequality."""
    alphas = [array([1.0, 0.0]), array([1.0, 0.0]), array([0.0, 1.0])]
    slopes = [array([0.0, 0.0])] * 3
    corrected = _secant_fix.corrected_slopes(alphas, slopes, [0.0, 0.5, 1.0], MARGIN)
    assert (
        _worst_gap([alphas[0], alphas[2]], [corrected[0], corrected[2]], [0.0, 1.0])
        > -1e-8
    )


def _master():  # noqa: ANN202
    master = OuterApproximationOptimizer.__new__(OuterApproximationOptimizer)
    master.use_bilateral_adaptation = False
    return master


@pytest.mark.parametrize("mode", _secant_fix.MODES)
@pytest.mark.parametrize(("n_variables", "n_designs"), [(5, 8), (5, 30), (20, 80)])
def test_method_satisfies_inequalities(
    n_variables: int, n_designs: int, mode: str
) -> None:
    """The method of the master, fixed, makes every cut pass below the designs."""
    alphas, slopes, values = _history(n_variables, n_designs)
    with _secant_fix.correction(mode):
        corrected = _secant_fix._update_sensitivities_wt_secant_method(
            _master(), alphas, slopes, values, MARGIN
        )
    assert _worst_gap(alphas, corrected, values) > -1e-8


def test_master_kept_where_valid() -> None:
    """With the selection, the cuts valid for the master keep its correction."""
    alphas, slopes, values = _history(5, 4)
    master = _secant_fix._original(_master(), alphas, slopes, values, MARGIN)
    assert _worst_gap(alphas, master, values) > -1e-8
    with _secant_fix.correction("selection"):
        corrected = _secant_fix._update_sensitivities_wt_secant_method(
            _master(), alphas, slopes, values, MARGIN
        )
    for slope, expected in zip(corrected, master, strict=True):
        assert_allclose(slope, expected)


def test_selection_dominates() -> None:
    """One design dominating another is enough to meet both inequalities."""
    alphas = [array([1.0, 0.0, 1.0, 0.0]), array([0.0, 1.0, 1.0, 0.0])]
    alphas.append(array([0.0, 1.0, 0.0, 1.0]))
    slopes = [array([0.0, 0.0, 0.0, 3.0]), array([0.0] * 4), array([0.0] * 4)]
    values = [0.0, 0.0, 0.0]
    differences = array([alphas[1] - alphas[0], alphas[2] - alphas[0]])
    bounds = differences @ slopes[0] + MARGIN
    correction = _secant_fix._selected_correction(differences, bounds)
    # The most violated design alone, the third, is selected.
    assert_allclose(correction, differences[1] * bounds[1] / 4.0)
    corrected = _secant_fix.corrected_slopes(alphas, slopes, values, MARGIN)
    assert _worst_gap(alphas, corrected, values) > -1e-8


def test_bilateral_left_to_the_master(monkeypatch) -> None:  # noqa: ANN001
    """The bilateral adaptation keeps the equalities of the master."""
    calls = []
    monkeypatch.setattr(_secant_fix, "_original", lambda *args: calls.append(args))
    master = OuterApproximationOptimizer.__new__(OuterApproximationOptimizer)
    master.use_bilateral_adaptation = True
    _secant_fix._update_sensitivities_wt_secant_method(master, [], [], [], MARGIN)
    assert len(calls) == 1


def test_installed() -> None:
    """The master corrects its slopes with the fix in the context only."""
    original = OuterApproximationOptimizer._update_sensitivities_wt_secant_method
    with _master_fixes.master_fixes():
        assert (
            OuterApproximationOptimizer._update_sensitivities_wt_secant_method
            is _secant_fix._update_sensitivities_wt_secant_method
        )
    assert (
        OuterApproximationOptimizer._update_sensitivities_wt_secant_method is original
    )


def test_large_bounds() -> None:
    """A violation of the order of a penalty is corrected all the same."""
    alphas = [array([1.0, 0.0]), array([0.0, 1.0])]
    slopes = [array([0.0, 2.0e8]), array([0.0, 0.0])]
    corrected = _secant_fix.corrected_slopes(alphas, slopes, [0.0, 0.0], MARGIN)
    assert _worst_gap(alphas, corrected, [0.0, 0.0]) > -1e-8 * 2.0e8


@pytest.mark.parametrize(("n_variables", "n_designs"), [(5, 8), (5, 30), (20, 80)])
def test_hamming_satisfies_inequalities(n_variables: int, n_designs: int) -> None:
    """The Hamming correction makes every cut pass below every other design."""
    alphas, slopes, values = _history(n_variables, n_designs)
    corrected = _secant_fix.corrected_slopes(
        alphas, slopes, values, MARGIN, mode="hamming"
    )
    assert _worst_gap(alphas, corrected, values) > -1e-8


def test_hamming_lowers_unevaluated_designs() -> None:
    """A growing margin lowers the cuts at a design not evaluated."""
    alphas, slopes, values = _history(3, 7, seed=3)
    unevaluated = next(
        eye(2)[[a, b, c]].ravel()
        for a in (0, 1)
        for b in (0, 1)
        for c in (0, 1)
        if not any((eye(2)[[a, b, c]].ravel() == x).all() for x in alphas)
    )

    def lower_bound(margin: float) -> float:
        corrected = _secant_fix.corrected_slopes(
            alphas, slopes, values, margin, mode="hamming"
        )
        return max(
            v + s @ (unevaluated - a)
            for a, s, v in zip(alphas, corrected, values, strict=True)
        )

    assert lower_bound(1000.0) < lower_bound(10.0) - 300.0


def test_hamming_correction_is_a_multiple() -> None:
    """The Hamming correction is the least multiple of the design."""
    alphas = [array([1.0, 0.0]), array([0.0, 1.0])]
    slopes = [array([0.0, 2.0]), array([0.0, 0.0])]
    corrected = _secant_fix.corrected_slopes(
        alphas, slopes, [0.0, 0.0], MARGIN, mode="hamming"
    )
    assert_allclose(corrected[0], [2.1, 2.0])


def test_correction_switch() -> None:
    """The mode applies within its context only."""
    with _secant_fix.correction("selection"):
        assert _secant_fix._mode == "selection"
    assert _secant_fix._mode == "hamming"
    with pytest.raises(ValueError, match="correction"):
        _secant_fix.correction("other").__enter__()
