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
r"""Fit the coefficients of the cuts of the master to every box solved.

A cut of the master is linear in the one-hot vector $\alpha$ of the boxes,
$f_k + s_k \cdot (\alpha - \alpha_k)$. The master takes $s_k$ from the post-optimal
sensitivity at $\alpha_k$, which only tells how the optimal value of a box varies
near its solution, and extrapolates it to every interval.

The coefficients fitted here are those of the linear model of the values of the
boxes solved, $v(\alpha) = v_0 + w \cdot \alpha$. There are more binaries than boxes,
so that $w$ is regularized: it is the minimizer of

$$\sum_k (v_0 + w \cdot \alpha_k - f_k)^2 + \lambda \sum_j w_j^\top K^+ w_j,$$

with $w_j$ the coefficients of the intervals of the variable $j$ and $K^+$ the
Moore--Penrose pseudoinverse of a kernel $K$ over the intervals, which says how alike
the coefficients of two intervals are:
a line and a parabola, plus a smooth variation of a given length. The kernel and
$\lambda$ are those of least leave-one-out error, given in closed form by the
eigenvalues of the Gram matrix; no value is to be set in the units of the
objective, unlike the convexity margin of the adaptive convexification.

The coefficients are uncertain where few boxes were solved. A cut may be lowered
there by a multiple $\kappa$ of their standard deviation, $w - \kappa \sigma$, which
keeps it linear in $\alpha$ and leads the master to intervals little explored.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from numpy import abs as np_abs
from numpy import array
from numpy import diag
from numpy import einsum
from numpy import exp
from numpy import inf
from numpy import linspace
from numpy import logspace
from numpy import median
from numpy import minimum
from numpy import ndarray
from numpy import outer
from numpy import sqrt
from numpy import zeros
from numpy.linalg import eigh

if TYPE_CHECKING:
    from collections.abc import Sequence

KERNELS: tuple[tuple[float, float, float], ...] = (
    (1.0, 0.0, 1.0),
    (1.0, 0.1, 1.0),
    (1.0, 1.0, 0.6),
    (0.1, 1.0, 0.25),
)
"""The kernels compared: the weight of the line and the parabola, the weight of the
smooth variation, and its length, the intervals of a variable spanning [-1, 1]."""

PENALTIES: ndarray = logspace(-2.0, 3.0, 11)
r"""The values of $\lambda$ compared."""

CAP: float = 2.0
"""The values above the median are capped at this many times the distance from the
minimum to the median, for the worst boxes not to drive the fit."""


def _kernel(size: int, trend: float, smooth: float, length: float) -> ndarray:
    """Return the kernel over the intervals of a variable.

    Args:
        size: The number of intervals.
        trend: The weight of the line and of the parabola.
        smooth: The weight of the smooth variation.
        length: The length of the smooth variation.

    Returns:
        The kernel.
    """
    positions = linspace(-1.0, 1.0, size) if size > 1 else zeros(1)
    squares = positions**2
    kernel = trend * (outer(positions, positions) + outer(squares, squares))
    if smooth:
        distances = sqrt(5.0) * np_abs(positions[:, None] - positions) / length
        kernel += smooth * (1.0 + distances + distances**2 / 3.0) * exp(-distances)
    return kernel


def fit(
    designs: ndarray, values: ndarray, sizes: Sequence[int], kappa: float
) -> ndarray:
    r"""Return the coefficients fitted to the boxes solved.

    Args:
        designs: The one-hot vectors of the boxes, one per row.
        values: The values of the boxes.
        sizes: The number of intervals of each variable, in the order of the
            blocks of the one-hot vector.
        kappa: The number of standard deviations subtracted.

    Returns:
        The coefficients, one per binary.
    """
    n_boxes, n_binaries = designs.shape
    middle = median(values)
    target = minimum(values, middle + CAP * (middle - values.min()))
    residual = target - target.mean()
    if n_boxes < 2 or not residual.any():  # noqa: PLR2004
        return zeros(n_binaries)

    centred = designs - designs.mean(axis=0)
    starts = [0, *array(sizes).cumsum()]
    best = inf
    for trend, smooth, length in KERNELS:
        product = zeros(designs.shape)
        variances = zeros(n_binaries)
        for start, size in zip(starts, sizes, strict=False):
            block = slice(start, start + size)
            kernel = _kernel(size, trend, smooth, length)
            product[:, block] = centred[:, block] @ kernel
            variances[block] = diag(kernel)
        eigenvalues, vectors = eigh(product @ centred.T)
        eigenvalues = eigenvalues.clip(0.0)
        projected = vectors.T @ residual
        for penalty in PENALTIES:
            shifted = eigenvalues + penalty
            weights = vectors @ (projected / shifted)
            error = ((weights / ((vectors**2) @ (1.0 / shifted))) ** 2).mean()
            if error < best:
                best = error
                kept = product, variances, vectors, shifted, weights

    product, variances, vectors, shifted, weights = kept
    coefficients = product.T @ weights
    if kappa:
        explained = einsum(
            "ij,ij->j", vectors.T @ product, (vectors.T @ product) / shifted[:, None]
        )
        noise = residual @ weights / n_boxes
        coefficients -= kappa * sqrt((noise * (variances - explained)).clip(0.0))
    return coefficients
