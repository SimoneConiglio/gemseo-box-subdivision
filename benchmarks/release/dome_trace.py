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
# ruff: noqa
"""Which boxes are released, initial or chosen by the master, and which give the best design."""
import re,sys,json,inspect,numpy as np
from benchmarks.release import dome
src=inspect.getsource(dome.subdivide)
src=src.replace('        released.add(z.tobytes())\n        v, x, _ = X[z.tobytes()]','        released.add(z.tobytes())\n        o0=min(F)\n        v, x, _ = X[z.tobytes()]',1)
src=src.replace('        won[0] += w <=','        LOG.append(("init" if z.tobytes() in INIT else "master", model.cost, 100*w, 100*o0))\n        won[0] += w <=',1)
src=src.replace('        while True:\n            A, y','        INIT.update(z.tobytes() for z in Z); LOG.append(("end_init",model.cost,100*min(F),0))\n        while True:\n            A, y',1)
src=src.replace('            for z in batch:\n                box(z)','            for z in batch:\n                box(z); LOG.append(("box",model.cost,100*F[-1],100*best))',1)
assert src.count('LOG.append')==3 and 'o0=' in src
v,c,s=sys.argv[1:]; LOG,INIT=[],set()
g=dome.__dict__; g.update(LOG=LOG,INIT=INIT); exec(src,g)
m=dome.Model(c,dome.BUDGET[c]); g['subdivide'](m,v,int(s))
rel=[l for l in LOG if l[0] in('init','master')]; box=[l for l in LOG if l[0]=='box']
b=min(rel,key=lambda l:l[2])
print(f"{c} {v:12s} {s} best {100*m.best:.2f} | descents from initial boxes {sum(l[0]=='init' for l in rel)}, from master boxes {sum(l[0]=='master' for l in rel)} | best descent from {b[0]} at {b[1]} of {m.cost} | master boxes {len(box)}, better than the best {sum(l[2]<l[3]-1e-6 for l in box)}, spent {m.cost}",flush=True)
