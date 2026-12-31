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
"""Cost and result of each long SLSQP run, for a method"""
import sys,json,io,contextlib,numpy as np
import scipy.optimize._minimize as M
inner=M._minimize_slsqp; log=[]
def spy(func,x0,args=(),jac=None,bounds=None,constraints=(),**o):
    c=[0];h=[];end=['']
    def F(x,*a):
        v=float(np.ravel(func(x,*a))[0]); c[0]+=1; h.append((c[0],min(v,h[-1][1] if h else 9e99))); return v
    def G(x,*a): r=jac(x,*a); c[0]+=1; return r
    try: r=inner(F,x0,args,G,bounds,constraints,**o); end[0]=r.message[:22]; return r
    except BaseException as e: end[0]=type(e).__name__; raise
    finally:
        if c[0]>16 or sys.argv[1]!='oa':
            b=h[-1][1]; log.append((c[0],next((k for k,v in h if v<=b+.001),0),round(h[0][1],2),round(b,3),end[0]))
M._minimize_slsqp=spy
from benchmarks.integrated.run_test import run_one
with contextlib.redirect_stdout(io.StringIO()): run_one(sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]))
print(sys.argv[1:],len(log),'mean cost %.0f, to 0.1%% of its end %.0f'%(np.mean([l[0] for l in log]),np.mean([l[1] for l in log])),log[:9],flush=True)
