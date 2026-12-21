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
# along with this program; if not, write to the Free Software Foundation.
# Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301, USA.
"""Unit tests for DIRMIN, TuRBO-1 and SMT GEKPLS-EGO baselines."""

from __future__ import annotations

import importlib.util
import sys
import types
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parent.parent


def _load_standalone():
    for mod_name in ("gemseo", "gemseo.core", "gemseo.core.discipline"):
        if mod_name not in sys.modules:
            sys.modules[mod_name] = types.ModuleType(mod_name)
    if not hasattr(sys.modules["gemseo.core.discipline"], "Discipline"):
        sys.modules["gemseo.core.discipline"].Discipline = object

    p_spec = importlib.util.spec_from_file_location(
        "_test_problems", REPO / "benchmarks" / "problems.py"
    )
    p_mod = importlib.util.module_from_spec(p_spec)
    sys.modules["_test_problems"] = p_mod
    p_spec.loader.exec_module(p_mod)

    a_spec = importlib.util.spec_from_file_location(
        "_test_additional", REPO / "benchmarks" / "additional_baselines.py"
    )
    a_mod = importlib.util.module_from_spec(a_spec)
    sys.modules["_test_additional"] = a_mod
    a_spec.loader.exec_module(a_mod)
    return p_mod, a_mod


@pytest.mark.parametrize("paired_no_center", [False, True])
def test_dirmin_budget_and_convergence(paired_no_center: bool) -> None:
    """DIRMIN respects the budget and solves 2D Styblinski-Tang."""
    p_mod, a_mod = _load_standalone()
    prob = p_mod.PROBLEMS["styblinski_tang"]
    counter = a_mod.execute_dirmin(
        p_mod.Counter, prob, 2, 11, 200, True, paired_no_center=paired_no_center
    )
    assert counter.n_objective > 0
    assert counter.n_gradient > 0
    assert counter.cost(2, True) <= 200
    assert counter.best - prob.optimum(2) <= 1e-4 * abs(prob.optimum(2))


def test_turbo_budget_and_finite() -> None:
    """TuRBO-1 respects the budget and returns finite values."""
    pytest.importorskip("botorch")
    p_mod, a_mod = _load_standalone()
    prob = p_mod.PROBLEMS["styblinski_tang"]
    counter = a_mod.execute_turbo(
        p_mod.Counter, prob, 2, 11, 60, True, batch_size=10
    )
    assert counter.n_objective > 0
    assert counter.n_gradient == 0
    assert counter.cost(2, True) <= 60
    assert np.isfinite(counter.best)


def test_gekpls_ego_budget_and_finite() -> None:
    """SMT GEKPLS-EGO respects the adjoint budget and evaluates gradients."""
    pytest.importorskip("smt")
    p_mod, a_mod = _load_standalone()
    prob = p_mod.PROBLEMS["styblinski_tang"]
    counter = a_mod.execute_gekpls_ego(p_mod.Counter, prob, 2, 11, 30, True)
    assert counter.n_objective > 0
    assert counter.n_gradient > 0
    assert counter.cost(2, True) <= 30
    assert np.isfinite(counter.best)
