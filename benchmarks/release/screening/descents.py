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
import sys,json,time
from pathlib import Path
import numpy as np
W=Path(sys.argv[1]); sys.path[:0]=[str(W/'benchmarks/cantilever'),str(W),str(W/'src')]
import fast_mma, ggp_study as study
from surrogate_study import sc2d
from gemseo import create_design_space, create_scenario
E=Path(sys.argv[2]); part=int(sys.argv[3]); D=np.load(E/'starts.npz')
study.select_preset(sc2d,study.PRESET); trace=study.Trace(10**9,None); trace.install(); fast_mma.install(None)
spec=sc2d.load_spec(); g,p,x_init,_=sc2d.build_disciplines(spec); sc2d._History(g,p)
opt={**dict(spec.solver.options),'algo_name':spec.solver.algorithm,'max_iter':1800}
out=E/f'descents{part}.jsonl'; done={(r['i'],r['s']) for r in map(json.loads,out.open())} if out.exists() else set()
for i in range(part,40,4):
    for s in ('c','b150'):
        if (i,s) in done: continue
        t=time.time(); n=len(trace.seen); sp=create_design_space()
        sp.add_variable('x_vars',size=108,lower_bound=0.,upper_bound=1.,value=np.clip(D[s][i],0,1))
        sc=create_scenario([g,p],objective_name='compliance',design_space=sp,formulation_name='MDF')
        sc.add_constraint('volume',constraint_type='ineq',positive=False,value=0.)
        sc.execute(**opt); v=[]
        for x,o in sc.formulation.optimization_problem.database.items():
            if 'compliance' in o and 'volume' in o:
                c,q=(float(np.ravel(o[k])[0]) for k in('compliance','volume')); v.append(c+1000*max(0,q-study.TOLERANCE))
        with out.open('a') as f: f.write(json.dumps(dict(i=i,s=s,f=min(v),n=len(trace.seen)-n,t=round(time.time()-t,1)))+'\n')
