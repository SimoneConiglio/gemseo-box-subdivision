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
"""What the calls of a run of the outer approximation bring: diag.py problem n seed"""
import sys,logging,json,dataclasses,numpy as np
logging.disable(logging.CRITICAL)
from scipy.stats import spearmanr
from benchmarks.problems import PROBLEMS
from benchmarks.integrated import bbob, run_test as T
import gemseo_box_subdivision._fitted_master as F
import gemseo_box_subdivision._box_memory as BM
bbob.register(range(1,6))
name,n,seed=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); p=PROBLEMS[name]; c=[0]
def f(x):
    if c[0]>=2500: raise T.Over
    c[0]+=1; return float(p.objective(x))
def g(x):
    if c[0]>=2500: raise T.Over
    c[0]+=1; return p.gradient(x)
M={}; D=[]; 
oi=F.FittedMaster.__init__
def init(s,a,k):
    oi(s,a,k); M['m']=a.memory; od=a.descend
    def desc(box):
        b=c[0]; r=od(box); D.append((b,c[0]-b,box.value,r.value,bool((box.intervals!=r.intervals).any()))); return r
    s._FittedMaster__adapter=type('A',(),dict(descend=staticmethod(desc),forget=staticmethod(a.forget)))()
    M['s']=s
F.FittedMaster.__init__=init
preds=[]
os_=F.FittedMaster.solve_milp
def sm(s,*a,**k):
    r=os_(s,*a,**k); P=s._FittedMaster__pending
    if P: preds.append(P[-1])
    return r
F.FittedMaster.solve_milp=sm
T.run_oa(dataclasses.replace(p,objective=f,gradient=g),n,seed)
m=M['m']; start=dict()
out=dict(p=name,n=n,s=seed,calls=c[0],boxes=len(m.boxes),descents=len(D),descent_calls=sum(d[1] for d in D),best=min(b.value for b in m.boxes.values()))
out['moved']=sum(d[4] for d in D)
V=[];P={k:[] for k in F.MODELS}
for k,q in preds:
    if k in m.boxes:
        V.append(m.boxes[k].value)
        for mod in F.MODELS: P[mod].append(q[mod])
out['spearman']=[round(float(spearmanr(P[k],V)[0]),2) for k in F.MODELS]
out['ends']=[round(d[3],3) for d in D]
print('R '+json.dumps(out))
