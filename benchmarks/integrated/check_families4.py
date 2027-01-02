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
"""The checks of section 4 of ``PROTOCOL4.md``, before any method: gradients and optima."""

import sys

from benchmarks.integrated import check_families
from benchmarks.integrated import families4

check_families.F = families4
if __name__ == "__main__":
    with check_families.ProcessPoolExecutor(4) as pool:
        rows = list(pool.map(check_families.check, families4.RUNS, chunksize=8))
    bad = 0
    for name in families4.NAMES:
        q = check_families.np.array([r[1:] for r in rows if r[0][0] == name])
        line = [q[:, 0].max(), abs(q[:, 1]).max(), q[:, 2].min(), q[:, 3].min()]
        fail = line[0] > 1e-4 or line[1] > 1e-6 or line[2] < -1e-6 or line[3] < -1e-9
        bad += fail
        print(f"{name:18s} gradient {line[0]:.1e}  at the optimum {line[1]:.1e}  lowest found {line[2]:+.1e}  one variable {line[3]:+.1e}{'  FAILED' if fail else ''}")
    sys.exit(int(bad))
