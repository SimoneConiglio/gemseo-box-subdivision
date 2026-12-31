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
"""Analyse ``DOMES.md``: ``analyse_domes.py <runs of the outer approximation>``."""
# ruff: noqa
import json,collections,numpy as np,sys
from scipy.stats import wilcoxon
R=collections.defaultdict(dict)
for f in ('benchmarks/release/dome-confirmation.jsonl',sys.argv[1]):
  for l in open(f):
    r=json.loads(l);R[r['variant'],r['case']][r['seed']]=r
C=('dome_4','dome_2m');V=['oa_elastic','multistart','dirmin_paired','gp,frac=125','tr,frac=125','oa,frac=125','ipop_cmaes']
known={}
for c in C:
  x=[r['best'] for v in V for r in R[v,c].values() if r['violation']<=1e-6]
  for l in open(f'benchmarks/structure/screening/{c}.jsonl'):
    r=json.loads(l)
    if r.get('violation',r.get('g',1))<=1e-6:x.append(r['mass'])
  known[c]=min(x)
def p(e):
  e=e[abs(e)>=1e-3]
  if not len(e):return 1.
  return wilcoxon(e,method='exact' if len(set(abs(e)))==len(e) else 'approx').pvalue
for c in C:
  print(c,'lightest known %.2f'%known[c])
  for v in V:
    q=R[v,c];x=np.array([q[s]['best'] for s in sorted(q)])
    print(f"  {v:14s}{len(x):3d} median {np.median(x):7.2f} mean {x.mean():7.2f} best {x.min():7.2f} worst {x.max():7.2f} within1% {(x<1.01*known[c]).sum():2d} infeasible>1e-6 {sum(r['violation']>1e-6 for r in q.values())} maxviol {max(r['violation'] for r in q.values()):.0e} t {np.mean([r['t'] for r in q.values()]):.0f} cost {min(r['cost'] for r in q.values())}")
for v in V[1:]:
  E=[]
  for c in C:
    s=sorted(set(R['oa_elastic',c])&set(R[v,c]));E.append(np.array([R['oa_elastic',c][k]['best']-R[v,c][k]['best'] for k in s]))
  P=np.array([p(e) for e in E]);o=np.argsort(P);h=np.empty(2);h[o[0]]=min(1,2*P[o[0]]);h[o[1]]=max(h[o[0]],P[o[1]])
  print(f'{v:14s}',*[f'{c}: lighter {(e<-1e-3).sum()} heavier {(e>1e-3).sum()} tie {(abs(e)<=1e-3).sum()} median diff {np.median(e):+.2f} p {q:.3f} |' for c,e,q in zip(C,E,h)])
