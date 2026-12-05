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
"""EGO on a gradient-enhanced kriging model with the whole gradient.

The model is the ordinary kriging model of the objective and of its gradient,
with a squared exponential correlation, see for instance Han, Görtz and Zimmermann
(2013): every point contributes its value and its ``d`` partial derivatives, so
the correlation matrix has the size ``n (d + 1)``. Its hyperparameters maximize
the concentrated likelihood. The next point maximizes the expected improvement,
by L-BFGS-B with its exact gradient from the best candidates of a uniform
sample. The design variables are scaled to the unit cube.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from scipy.linalg import LinAlgError
from scipy.linalg import cho_factor
from scipy.linalg import cho_solve
from scipy.optimize import minimize
from scipy.stats import norm

if TYPE_CHECKING:
    from collections.abc import Callable

    from numpy import ndarray

NUGGET = 1e-10
"""The relative nugget added to the diagonal of the correlation matrix."""

THETA_BOUNDS = (1e-3, 1e3)
"""The bounds of the correlation parameters, in the unit cube."""

LIKELIHOOD_ITERATIONS = 30
"""The largest number of L-BFGS-B iterations maximizing the likelihood."""

N_CANDIDATES = 2000
"""The number of uniform candidates of the expected improvement."""

N_LOCAL = 5
"""The number of best candidates from which the expected improvement is maximized."""


def correlation(x_1: ndarray, x_2: ndarray, theta: ndarray) -> ndarray:
    """Return the correlation of the values and gradients at two sets of points.

    Args:
        x_1: The first points, shaped ``(n_1, d)``.
        x_2: The second points, shaped ``(n_2, d)``.
        theta: The correlation parameters.

    Returns:
        The correlation, shaped ``(n_1 (d + 1), n_2 (d + 1))``, the value of each
        point coming before its partial derivatives.
    """
    n_1, d = x_1.shape
    n_2 = x_2.shape[0]
    diff = x_1[:, None, :] - x_2[None, :, :]
    k = np.exp(-np.einsum("abj,j->ab", diff**2, theta))
    t2d = 2 * theta * diff
    out = np.empty((n_1, d + 1, n_2, d + 1))
    out[:, 0, :, 0] = k
    out[:, 0, :, 1:] = k[..., None] * t2d
    out[:, 1:, :, 0] = (-k[..., None] * t2d).transpose(0, 2, 1)
    hessian = -t2d[..., :, None] * t2d[..., None, :]
    hessian[..., np.arange(d), np.arange(d)] += 2 * theta
    out[:, 1:, :, 1:] = (k[..., None, None] * hessian).transpose(0, 2, 1, 3)
    return out.reshape(n_1 * (d + 1), n_2 * (d + 1))


class GradientEnhancedKriging:
    """The ordinary kriging model of a function and of its gradient."""

    def __init__(self) -> None:  # noqa: D107
        self.__log_theta = None

    def __fit(self, log_theta: ndarray, y: ndarray, f: ndarray) -> tuple:
        """Return the opposite of the concentrated log-likelihood and the model.

        Args:
            log_theta: The logarithm of the correlation parameters.
            y: The scaled values and gradients.
            f: The regression vector of the constant mean.

        Returns:
            The opposite of the log-likelihood, up to constants, and the model
            terms, or ``None`` when the correlation matrix is singular.
        """
        theta = np.exp(log_theta)
        k = correlation(self.x, self.x, theta)
        k[np.diag_indices_from(k)] += NUGGET * (1 + np.diag(k))
        try:
            factor = cho_factor(k, lower=True)
        except LinAlgError:
            return 1e20, None
        kf = cho_solve(factor, f)
        mu = (f @ cho_solve(factor, y)) / (f @ kf)
        residual = y - mu * f
        alpha = cho_solve(factor, residual)
        sigma2 = max(residual @ alpha / y.size, 1e-300)
        log_det = 2 * np.log(np.diag(factor[0])).sum()
        return y.size * np.log(sigma2) + log_det, (theta, factor, mu, alpha, sigma2, kf)

    def fit(self, x: ndarray, values: ndarray, gradients: ndarray) -> None:
        """Fit the model, from the previous correlation parameters if any.

        Args:
            x: The points, shaped ``(n, d)``.
            values: The values at the points.
            gradients: The gradients at the points, shaped ``(n, d)``.
        """
        n, d = x.shape
        self.x = x
        self.shift = values.mean()
        self.scale = values.std() or 1.0
        y = np.column_stack([
            (values - self.shift) / self.scale,
            gradients / self.scale,
        ]).ravel()
        f = np.zeros((n, d + 1))
        f[:, 0] = 1
        f = f.ravel()
        start = (
            np.full(d, np.log(10.0 * d)) if self.__log_theta is None else self.__log_theta
        )
        result = minimize(
            lambda log_theta: self.__fit(log_theta, y, f)[0],
            start,
            method="L-BFGS-B",
            bounds=[tuple(np.log(THETA_BOUNDS))] * d,
            options={"maxiter": LIKELIHOOD_ITERATIONS},
        )
        self.__log_theta = result.x
        (self.theta, self.factor, self.mu, self.alpha, self.sigma2, self.kf) = (
            self.__fit(result.x, y, f)[1]
        )
        self.f = f
        self.fkf = f @ self.kf

    def predict(self, z: ndarray) -> tuple[ndarray, ndarray]:
        """Return the mean and the standard deviation of the model.

        Args:
            z: The points, shaped ``(m, d)``.

        Returns:
            The mean and the standard deviation at the points.
        """
        r = correlation(z, self.x, self.theta)[:: self.x.shape[1] + 1]
        v = cho_solve(self.factor, r.T)
        u = 1 - self.f @ v
        variance = self.sigma2 * np.maximum(
            1 - np.einsum("ij,ji->i", r, v) + u**2 / self.fkf, 0
        )
        mean = self.mu + r @ self.alpha
        return mean * self.scale + self.shift, np.sqrt(variance) * self.scale

    def expected_improvement(self, z: ndarray, best: float) -> tuple[float, ndarray]:
        """Return the expected improvement at a point and its gradient.

        Args:
            z: The point.
            best: The best value found.

        Returns:
            The expected improvement and its gradient.
        """
        block = correlation(z[None], self.x, self.theta)
        r, dr = block[0], block[1:]
        v = cho_solve(self.factor, r)
        u = 1 - self.f @ v
        variance = self.sigma2 * (1 - r @ v + u**2 / self.fkf)
        if variance <= 1e-24:
            return 0.0, np.zeros(z.size)
        d_variance = self.sigma2 * (-2 * dr @ v - 2 * u * (dr @ self.kf) / self.fkf)
        mean = (self.mu + r @ self.alpha) * self.scale + self.shift
        d_mean = (dr @ self.alpha) * self.scale
        deviation = np.sqrt(variance) * self.scale
        d_deviation = d_variance / (2 * np.sqrt(variance)) * self.scale
        w = (best - mean) / deviation
        value = deviation * (w * norm.cdf(w) + norm.pdf(w))
        return value, -norm.cdf(w) * d_mean + norm.pdf(w) * d_deviation


def latin_hypercube(n: int, d: int, rng: np.random.Generator) -> ndarray:
    """Return a random Latin hypercube design in the unit cube.

    Args:
        n: The number of points.
        d: The dimension.
        rng: The random number generator.

    Returns:
        The points, shaped ``(n, d)``.
    """
    strata = rng.permuted(np.tile(np.arange(n), (d, 1)), axis=1).T
    return (strata + rng.random((n, d))) / n


def ge_ego(
    function: Callable[[ndarray], float],
    gradient: Callable[[ndarray], ndarray],
    lower_bound: ndarray,
    upper_bound: ndarray,
    n_doe: int,
    n_iterations: int,
    seed: int,
) -> tuple[ndarray, float]:
    """Minimize a function by EGO on its gradient-enhanced kriging model.

    Args:
        function: The function.
        gradient: Its gradient.
        lower_bound: The lower bound of the design variables.
        upper_bound: The upper bound of the design variables.
        n_doe: The number of points of the initial Latin hypercube design.
        n_iterations: The number of points added by EGO.
        seed: The seed of the initial design and of the candidates.

    Returns:
        The best point and its value.
    """
    rng = np.random.default_rng(seed)
    d = lower_bound.size
    span = upper_bound - lower_bound
    points = list(latin_hypercube(n_doe, d, rng))
    values = [function(lower_bound + span * u) for u in points]
    gradients = [gradient(lower_bound + span * u) * span for u in points]
    model = GradientEnhancedKriging()
    for _ in range(n_iterations):
        model.fit(np.array(points), np.array(values), np.array(gradients))
        best = min(values)
        candidates = rng.random((N_CANDIDATES, d))
        mean, deviation = model.predict(candidates)
        deviation = np.maximum(deviation, 1e-12)
        w = (best - mean) / deviation
        improvement = deviation * (w * norm.cdf(w) + norm.pdf(w))
        new, new_improvement = candidates[np.argmax(improvement)], -1.0
        for start in candidates[np.argsort(improvement)[-N_LOCAL:]]:
            result = minimize(
                lambda u: tuple(-a for a in model.expected_improvement(u, best)),
                start,
                method="L-BFGS-B",
                jac=True,
                bounds=[(0.0, 1.0)] * d,
                options={"maxiter": 50},
            )
            if -result.fun > new_improvement:
                new, new_improvement = result.x, -result.fun
        points.append(new)
        values.append(function(lower_bound + span * new))
        gradients.append(gradient(lower_bound + span * new) * span)
    i = int(np.argmin(values))
    return lower_bound + span * points[i], values[i]
