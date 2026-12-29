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
"""Speed up the sub-problem of MMA without changing its results.

Most of the time of the cantilever is spent in the Newton iterations of
``gemseo_mma``, in the construction of sparse diagonal matrices and in a Python
loop over the residuals. They are replaced by the same operations on arrays, bit
for bit. The solutions can also be stored in a file, so that an interrupted run is
replayed quickly.
"""

from __future__ import annotations

import inspect
from hashlib import blake2b
from typing import TYPE_CHECKING

import numpy as np
from gemseo_mma.opt.core import mma

if TYPE_CHECKING:
    from pathlib import Path

REPLACEMENTS = (
    ("max(abs(residu))", "np.max(np.abs(residu))"),
    (
        (
            "(diags(uxinv2.flatten(), 0).dot(pp.T)).T - (\n"
            "                diags(xlinv2.flatten(), 0).dot(qq.T)\n"
            "            ).T"
        ),
        "(uxinv2 * pp.T).T - (xlinv2 * qq.T).T",
    ),
    (
        (
            "diags(diaglamyi.flatten(), 0)\n"
            "                    + (diags(diagxinv.flatten(), 0).dot(gg.T).T).dot(gg.T)"
        ),
        "np.diag(diaglamyi.flatten()) + (diagxinv * gg.T).T.dot(gg.T)",
    ),
)
"""The slow expressions of the function, and the same operations on arrays."""

NAME = "__subsolv"


def build_solver():  # noqa: ANN201
    """Return the function of the package with the replacements."""
    source = inspect.getsource(getattr(mma, NAME))
    for old, new in REPLACEMENTS:
        if source.count(old) != 1:
            msg = f"The source of gemseo-mma has changed: {old}"
            raise RuntimeError(msg)
        source = source.replace(old, new)
    namespace = dict(vars(mma))
    exec(compile(source, "fast_mma", "exec"), namespace)  # noqa: S102
    return namespace[NAME]


class StoredSolver:
    """The solver, whose solutions are stored in a file."""

    def __init__(self, solver, path: Path) -> None:  # noqa: ANN001, D107
        self.solver = solver
        self.path = path
        self.stored: dict[bytes, np.ndarray] | None = None

    def open(self, width: int) -> None:
        """Read the solutions stored, without the last one if it is truncated."""
        kind = np.dtype([("key", "V16"), ("value", np.float64, (width,))])
        data = self.path.read_bytes() if self.path.exists() else b""
        n = len(data) // kind.itemsize
        records = np.frombuffer(data[: n * kind.itemsize], kind)
        self.stored = {r["key"].tobytes(): r["value"] for r in records}
        self.stream = self.path.open("ab")
        self.stream.truncate(n * kind.itemsize)

    def __call__(self, m: int, n: int, *args):  # noqa: ANN002, ANN204
        """Return the stored solution, or solve and store."""
        sizes = (n, m, 1, m, n, n, m, 1, m)
        if self.stored is None:
            self.open(sum(sizes))
        digest = blake2b(repr((m, n)).encode(), digest_size=16)
        for value in args:
            digest.update(np.asarray(value, dtype=np.float64).tobytes())
        key = digest.digest()
        value = self.stored.get(key)
        if value is None:
            solution = self.solver(m, n, *args)
            value = np.concatenate([np.ravel(v) for v in solution])
            self.stored[key] = value
            self.stream.write(key + value.tobytes())
            self.stream.flush()
        parts = np.split(value, np.cumsum(sizes)[:-1])
        return tuple(part.reshape(-1, 1).copy() for part in parts)


def install(path: Path | None = None) -> None:
    """Replace the solver of the package, with a file of solutions if any."""
    solver = build_solver()
    setattr(mma, NAME, solver if path is None else StoredSolver(solver, path))
