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
"""Scale the objective given to SLSQP by its first gradient, for every method.

SLSQP starts from an identity Hessian: with a gradient of 1e8 its first quadratic problem is
ill-conditioned and it stops after two calls. The scaled gradient has a largest component of 1.
``ftol`` keeps its meaning, in the units of the objective, and no call is added.
"""
from __future__ import annotations

import numpy as np
import scipy.optimize._minimize as M

_raw = M._minimize_slsqp


def install(mode):
    def scaled(func, x0, args=(), jac=None, bounds=None, constraints=(), ftol=1e-6, **options):
        if not callable(jac):
            return _raw(func, x0, args, jac, bounds, constraints, ftol=ftol, **options)
        x0 = np.asarray(x0, dtype=float); first = x0.copy()
        f0 = func(x0, *args); g0 = np.array(jac(x0, *args), dtype=float)
        top = np.abs(g0).max(initial=0.0)
        s = 1 / top if np.isfinite(top) and top > (1 if mode == "down" else 0) else 1.0
        kept = {"f": True, "g": True}

        def F(x, *a):
            if kept.pop("f", False) and np.array_equal(x, first): return f0 * s
            return func(x, *a) * s

        def G(x, *a):
            if kept.pop("g", False) and np.array_equal(x, first): return g0 * s
            return np.asarray(jac(x, *a)) * s
        r = _raw(F, x0, args, G, bounds, constraints, ftol=ftol * s, **options)
        r.fun = r.fun / s; r.jac = r.jac / s
        return r
    M._minimize_slsqp = scaled
