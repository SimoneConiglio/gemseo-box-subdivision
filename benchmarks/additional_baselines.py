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
"""Additional baselines added following the literature review.

Three families that were absent from the initial comparison:

- **DIRMIN** (Liuzzi, Lucidi and Piccialli, 2010), which couples the
  hyper-rectangle partitioning of DIRECT with gradient-based local searches
  (SLSQP) started from the centers of potentially optimal hyper-rectangles,
  together with a paired-start diagnostic variant (``dirmin_paired``) that
  replaces the local search at the domain center with one from the paired
  random starting point;
- **TuRBO-1** (Eriksson et al., 2019), a derivative-free trust-region
  Bayesian optimization method with restarts, whose local Gaussian process
  keeps a budget of $2500$ evaluations tractable in five, ten and twenty
  dimensions;
- **GEKPLS-EGO** (Bouhlel et al., 2019; Saves et al., 2024), gradient-enhanced
  Bayesian optimization using the partial-least-squares Kriging surrogate of
  SMT with scalar objective values and exact analytic derivatives.
"""

from __future__ import annotations

import math
import operator
import warnings
from contextlib import suppress
from dataclasses import dataclass
from typing import TYPE_CHECKING
from typing import Any

import numpy as np
from numpy.random import default_rng
from scipy.optimize import minimize
from scipy.stats import norm

if TYPE_CHECKING:
    from benchmarks.problems import Counter
    from benchmarks.problems import Problem


class _BudgetExceededError(Exception):
    """Raised internally when a run spends its equivalent evaluation budget."""


def _starting_point(problem: Problem, dimension: int, seed: int) -> np.ndarray:
    """Return the paired random starting point inside the problem bounds."""
    return default_rng(seed).uniform(
        problem.lower_bound, problem.upper_bound, dimension
    )


def _make_budgeted_counter(
    counter_cls: type[Counter],
    problem: Problem,
    dimension: int,
    budget: int,
    adjoint: bool,
) -> Any:
    """Return a counter that raises ``_BudgetExceededError`` once budget is spent."""

    class _BudgetedCounter(counter_cls):  # type: ignore[valid-type, misc]
        def __init__(self) -> None:
            super().__init__(problem)
            self.budget = budget

        def _check(self) -> None:
            if self.cost(dimension, adjoint) >= budget:
                raise _BudgetExceededError

        def objective(self, x: np.ndarray) -> float:
            self._check()
            return super().objective(x)

        def gradient(self, x: np.ndarray) -> np.ndarray:
            self._check()
            return super().gradient(x)

    return _BudgetedCounter()


# ---------------------------------------------------------------------------
# 1. DIRMIN (Liuzzi, Lucidi & Piccialli, 2010)
# ---------------------------------------------------------------------------
def _select_poh(
    d: np.ndarray, f: np.ndarray, f_min: float, eps: float = 1e-4
) -> list[int]:
    """Select potentially optimal hyper-rectangles (Jones et al., 1993)."""
    rounded = np.round(d, 12)
    groups: dict[float, int] = {}
    for idx in range(len(d)):
        key = float(rounded[idx])
        if key not in groups or f[idx] < f[groups[key]]:
            groups[key] = idx
    sizes = sorted(groups.keys())
    cand = [groups[s] for s in sizes]
    if len(cand) == 1:
        return cand

    hull: list[int] = []
    for idx in cand:
        while len(hull) >= 2:
            i1, i2 = hull[-2], hull[-1]
            if (f[i2] - f[i1]) * (d[idx] - d[i2]) >= (f[idx] - f[i2]) * (
                d[i2] - d[i1]
            ) - 1e-15:
                hull.pop()
            else:
                break
        hull.append(idx)

    poh: list[int] = []
    for pos, idx in enumerate(hull):
        k_high = float("inf")
        if pos + 1 < len(hull):
            nxt = hull[pos + 1]
            if d[nxt] > d[idx]:
                k_high = (f[nxt] - f[idx]) / (d[nxt] - d[idx])
        if k_high < 0.0:
            continue
        thresh = f_min - eps * (abs(f_min) if abs(f_min) > 1e-12 else 1.0)
        if pos + 1 == len(hull) or (f[idx] - k_high * d[idx] <= thresh + 1e-15):
            poh.append(idx)
    return poh or [hull[-1]]


def execute_dirmin(
    counter_cls: type[Counter],
    problem: Problem,
    dimension: int,
    seed: int,
    budget: int,
    adjoint: bool = True,
    *,
    paired_no_center: bool = False,
) -> Any:
    """Run DIRMIN (canonical or paired-start without center local solve).

    Args:
        counter_cls: The ``Counter`` class from ``benchmarks.problems``.
        problem: The benchmark problem.
        dimension: Number of design variables.
        seed: Random seed (used only when ``paired_no_center`` is true).
        budget: Budget in equivalent objective evaluations.
        adjoint: Whether a gradient costs one objective evaluation.
        paired_no_center: If true, start the first SLSQP minimization from the
            paired starting point of ``seed`` and skip local minimization at
            the domain center ``(L + U) / 2``.

    Returns:
        The populated counter.
    """
    counter = _make_budgeted_counter(counter_cls, problem, dimension, budget, adjoint)
    lb = float(problem.lower_bound)
    ub = float(problem.upper_bound)
    span = ub - lb
    bounds = [(lb, ub)] * dimension

    def to_x(u: np.ndarray) -> np.ndarray:
        return lb + span * u

    def local_solve(x0: np.ndarray) -> None:
        def fun_and_grad(x: np.ndarray) -> tuple[float, np.ndarray]:
            val = counter.objective(x)
            grad = counter.gradient(x)
            return val, grad

        with suppress(ValueError, RuntimeError):
            minimize(
                fun_and_grad,
                x0,
                method="SLSQP",
                jac=True,
                bounds=bounds,
                options={"maxiter": 100, "ftol": 1e-8},
            )

    centers: list[np.ndarray] = []
    lengths: list[np.ndarray] = []
    values: list[float] = []
    searched: set[tuple[float, ...]] = set()

    with suppress(_BudgetExceededError):
        if paired_no_center:
            local_solve(_starting_point(problem, dimension, seed))

        u0 = np.full(dimension, 0.5)
        f0 = counter.objective(to_x(u0))
        centers.append(u0)
        lengths.append(np.ones(dimension))
        values.append(f0)
        if paired_no_center:
            searched.add(tuple(np.round(u0, 10)))

        while counter.cost(dimension, adjoint) < budget:
            d_arr = np.array([0.5 * float(np.linalg.norm(ell)) for ell in lengths])
            f_arr = np.array(values)
            f_min = min(float(f_arr.min()), counter.best)
            poh = _select_poh(d_arr, f_arr, f_min)

            for idx in poh:
                key = tuple(np.round(centers[idx], 10))
                if key not in searched:
                    searched.add(key)
                    local_solve(to_x(centers[idx]))

            for idx in poh:
                c = centers[idx]
                ell = lengths[idx].copy()
                max_len = float(ell.max())
                delta = max_len / 3.0
                longest = [
                    m for m in range(dimension) if abs(ell[m] - max_len) <= 1e-12
                ]

                w_list: list[
                    tuple[float, int, np.ndarray, float, np.ndarray, float]
                ] = []
                for m in longest:
                    u_plus = c.copy()
                    u_plus[m] += delta
                    u_minus = c.copy()
                    u_minus[m] -= delta
                    f_plus = counter.objective(to_x(u_plus))
                    f_minus = counter.objective(to_x(u_minus))
                    w_list.append((
                        min(f_plus, f_minus),
                        m,
                        u_plus,
                        f_plus,
                        u_minus,
                        f_minus,
                    ))

                w_list.sort(key=operator.itemgetter(0))
                for _, m, u_plus, f_plus, u_minus, f_minus in w_list:
                    ell[m] = delta
                    centers.extend((u_plus, u_minus))
                    lengths.extend((ell.copy(), ell.copy()))
                    values.extend((f_plus, f_minus))
                lengths[idx] = ell

    return counter


# ---------------------------------------------------------------------------
# 2. TuRBO-1 (Eriksson et al., 2019 — BoTorch / GPyTorch)
# ---------------------------------------------------------------------------
@dataclass
class _TurboState:
    dim: int
    batch_size: int
    length: float = 0.8
    length_min: float = 0.5**7
    length_max: float = 1.6
    failure_counter: int = 0
    failure_tolerance: int = 0
    success_counter: int = 0
    success_tolerance: int = 3
    best_value: float = float("inf")
    restart_triggered: bool = False

    def __post_init__(self) -> None:
        self.failure_tolerance = math.ceil(
            max(4.0 / self.batch_size, float(self.dim) / self.batch_size)
        )


def execute_turbo(
    counter_cls: type[Counter],
    problem: Problem,
    dimension: int,
    seed: int,
    budget: int,
    adjoint: bool = True,
    *,
    batch_size: int = 20,
    max_gp_points: int = 100,
    n_candidates: int = 500,
    mll_maxiter: int = 20,
) -> Any:
    """Run TuRBO-1 with restarts using BoTorch SingleTaskGP + Thompson Sampling."""
    import gpytorch
    import torch
    from botorch.fit import fit_gpytorch_mll
    from botorch.generation import MaxPosteriorSampling
    from botorch.models import SingleTaskGP
    from botorch.models.transforms.outcome import Standardize
    from gpytorch.constraints import Interval
    from gpytorch.kernels import MaternKernel
    from gpytorch.kernels import ScaleKernel
    from gpytorch.likelihoods import GaussianLikelihood
    from gpytorch.mlls import ExactMarginalLogLikelihood
    from torch.quasirandom import SobolEngine

    torch.set_num_threads(1)
    torch.manual_seed(seed)
    dtype = torch.double

    counter = _make_budgeted_counter(counter_cls, problem, dimension, budget, adjoint)
    lb = float(problem.lower_bound)
    ub = float(problem.upper_bound)
    span = ub - lb
    n_init = 2 * dimension
    restart_idx = 0

    def eval_batch(u_batch: torch.Tensor) -> torch.Tensor:
        ys = []
        for row in u_batch.detach().cpu().numpy():
            x = lb + span * np.clip(row, 0.0, 1.0)
            ys.append(counter.objective(x))
        return torch.tensor(ys, dtype=dtype).unsqueeze(-1)

    with warnings.catch_warnings(), suppress(_BudgetExceededError):
        warnings.simplefilter("ignore")
        while counter.cost(dimension, adjoint) < budget:
            state = _TurboState(dim=dimension, batch_size=batch_size)
            sobol = SobolEngine(
                dimension=dimension, scramble=True, seed=seed + 1009 * restart_idx
            )
            x_tr = sobol.draw(n=n_init).to(dtype=dtype)
            if restart_idx == 0:
                x0 = _starting_point(problem, dimension, seed)
                x_tr[0] = torch.tensor((x0 - lb) / span, dtype=dtype)
            y_tr = eval_batch(x_tr)
            state.best_value = float(y_tr.min().item())
            restart_idx += 1

            while (
                not state.restart_triggered
                and counter.cost(dimension, adjoint) < budget
            ):
                x_fit = x_tr[-max_gp_points:] if x_tr.shape[0] > max_gp_points else x_tr
                y_fit = y_tr[-max_gp_points:] if y_tr.shape[0] > max_gp_points else y_tr

                train_y = -y_fit
                likelihood = GaussianLikelihood(noise_constraint=Interval(1e-8, 1e-3))
                covar_module = ScaleKernel(
                    MaternKernel(
                        nu=2.5,
                        ard_num_dims=dimension,
                        lengthscale_constraint=Interval(0.005, 4.0),
                    )
                )
                model = SingleTaskGP(
                    x_fit,
                    train_y,
                    covar_module=covar_module,
                    likelihood=likelihood,
                    outcome_transform=Standardize(m=1),
                )
                mll = ExactMarginalLogLikelihood(model.likelihood, model)
                with (
                    suppress(Exception),
                    gpytorch.settings.max_cholesky_size(float("inf")),
                ):
                    fit_gpytorch_mll(
                        mll, optimizer_kwargs={"options": {"maxiter": mll_maxiter}}
                    )

                best_idx = int(y_tr.argmin().item())
                x_center = x_tr[best_idx].clone()
                try:
                    weights = (
                        model.covar_module.base_kernel.lengthscale.squeeze().detach()
                    )
                    weights = weights / weights.mean()
                    weights = weights / torch.prod(weights.pow(1.0 / len(weights)))
                except (AttributeError, RuntimeError, ValueError):
                    weights = torch.ones(dimension, dtype=dtype)

                tr_lb = torch.clamp(x_center - weights * state.length / 2.0, 0.0, 1.0)
                tr_ub = torch.clamp(x_center + weights * state.length / 2.0, 0.0, 1.0)

                pert = sobol.draw(n_candidates).to(dtype=dtype)
                pert = tr_lb + (tr_ub - tr_lb) * pert
                prob_perturb = min(20.0 / dimension, 1.0)
                mask = torch.rand(n_candidates, dimension, dtype=dtype) <= prob_perturb
                ind = torch.where(mask.sum(dim=1) == 0)[0]
                if len(ind) > 0:
                    mask[ind, torch.randint(0, dimension, size=(len(ind),))] = True
                x_cand = x_center.expand(n_candidates, dimension).clone()
                x_cand[mask] = pert[mask]

                q_now = min(batch_size, budget - counter.cost(dimension, adjoint))
                if q_now <= 0:
                    break
                try:
                    ts = MaxPosteriorSampling(model=model, replacement=False)
                    with (
                        torch.no_grad(),
                        gpytorch.settings.fast_pred_var(),
                        gpytorch.settings.max_cholesky_size(float("inf")),
                    ):
                        x_next = ts(x_cand, num_samples=q_now)
                except (RuntimeError, ValueError):
                    x_next = x_cand[:q_now]

                y_next = eval_batch(x_next)
                x_tr = torch.cat((x_tr, x_next), dim=0)
                y_tr = torch.cat((y_tr, y_next), dim=0)

                min_next = float(y_next.min().item())
                if min_next < state.best_value - 1e-3 * abs(state.best_value):
                    state.success_counter += 1
                    state.failure_counter = 0
                    state.best_value = min_next
                else:
                    state.success_counter = 0
                    state.failure_counter += 1

                if state.success_counter == state.success_tolerance:
                    state.length = min(2.0 * state.length, state.length_max)
                    state.success_counter = 0
                elif state.failure_counter == state.failure_tolerance:
                    state.length /= 2.0
                    state.failure_counter = 0

                if state.length < state.length_min:
                    state.restart_triggered = True

    return counter


# ---------------------------------------------------------------------------
# 3. SMT GEKPLS-EGO (Bouhlel et al., 2019; Saves et al., 2024)
# ---------------------------------------------------------------------------
def _eval_ei(surrogate: Any, x_cand: np.ndarray, f_min: float) -> np.ndarray:
    """Evaluate expected improvement on a batch of candidate designs."""
    mu = surrogate.predict_values(x_cand).ravel()
    var = np.maximum(surrogate.predict_variances(x_cand).ravel(), 1e-18)
    sig = np.sqrt(var)
    z = (f_min - mu) / sig
    return (f_min - mu) * norm.cdf(z) + sig * norm.pdf(z)


def execute_gekpls_ego(
    counter_cls: type[Counter],
    problem: Problem,
    dimension: int,
    seed: int,
    budget: int = 200,
    adjoint: bool = True,
    *,
    extra_points: int = 1,
    n_comp: int = 2,
) -> Any:
    """Run gradient-enhanced EGO using SMT's GEKPLS surrogate with scalar output.

    Each sample evaluates the objective and its exact gradient (costing two
    equivalent evaluations under the adjoint convention). Expected improvement
    is maximized via two-stage vectorized screening and local zoom.
    """
    from smt.sampling_methods import LHS
    from smt.surrogate_models import GEKPLS

    weight = 1 if adjoint else dimension
    max_pts = max(2, budget // (1 + weight))
    n_doe = max(2, min(4 * dimension, max_pts // 2))
    n_iter = max(1, max_pts - n_doe)

    counter = _make_budgeted_counter(counter_cls, problem, dimension, budget, adjoint)
    lb = float(problem.lower_bound)
    ub = float(problem.upper_bound)
    span = ub - lb
    xlimits = np.array([[lb, ub]] * dimension, dtype=float)
    rng = default_rng(seed)

    x_train = LHS(xlimits=xlimits, criterion="m", seed=seed)(n_doe)
    x_train[0] = _starting_point(problem, dimension, seed)
    y_train = np.empty((n_doe, 1), dtype=float)
    g_train = np.empty((n_doe, dimension), dtype=float)
    nc = min(n_comp, dimension)

    with warnings.catch_warnings(), suppress(_BudgetExceededError):
        warnings.simplefilter("ignore")
        for i in range(n_doe):
            y_train[i, 0] = counter.objective(x_train[i])
            g_train[i, :] = counter.gradient(x_train[i])

        for _ in range(n_iter):
            if counter.cost(dimension, adjoint) >= budget:
                break

            try:
                sm = GEKPLS(
                    xlimits=xlimits,
                    n_comp=nc,
                    extra_points=extra_points,
                    delta_x=1e-4,
                    theta0=[1e-2] * nc,
                    n_start=1,
                    print_global=False,
                )
                sm.set_training_values(x_train, y_train)
                for k in range(dimension):
                    sm.set_training_derivatives(x_train, g_train[:, k : k + 1], k)
                sm.train()

                f_min = float(y_train.min())
                x_best = x_train[int(np.argmin(y_train))]

                x_glob = rng.uniform(lb, ub, size=(1500, dimension))
                x_loc = np.clip(
                    x_best + rng.normal(0.0, 0.1 * span, size=(500, dimension)),
                    lb,
                    ub,
                )
                x_c1 = np.vstack([x_glob, x_loc])
                ei1 = _eval_ei(sm, x_c1, f_min)
                top = x_c1[np.argsort(ei1)[-5:]]

                zooms = [top]
                for scale in (0.05 * span, 0.01 * span):
                    zpts = top[rng.integers(0, len(top), size=350)] + rng.normal(
                        0.0, scale, size=(350, dimension)
                    )
                    zooms.append(np.clip(zpts, lb, ub))
                zooms.append(
                    np.clip(
                        x_best + rng.normal(0.0, 0.002 * span, size=(200, dimension)),
                        lb,
                        ub,
                    )
                )
                x_c2 = np.vstack(zooms)
                ei2 = _eval_ei(sm, x_c2, f_min)
                x_next = x_c2[int(np.argmax(ei2))]
            except (np.linalg.LinAlgError, RuntimeError, ValueError):
                x_next = rng.uniform(lb, ub, size=(dimension,))

            if np.min(np.linalg.norm(x_train - x_next, axis=1)) < 1e-10 * span:
                x_next = np.clip(
                    x_next + rng.normal(0.0, 1e-4 * span, size=(dimension,)), lb, ub
                )

            y_new = counter.objective(x_next)
            g_new = counter.gradient(x_next)
            x_train = np.vstack([x_train, x_next[None, :]])
            y_train = np.vstack([y_train, [[y_new]]])
            g_train = np.vstack([g_train, g_new[None, :]])

    return counter
