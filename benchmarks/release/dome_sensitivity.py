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
import json,numpy as np,collections
from scipy.stats import wilcoxon
from benchmarks.release.dome import Model
R=collections.defaultdict(dict)
for l in open('benchmarks/release/dome-confirmation.jsonl'):
    r=json.loads(l); R[r['variant'],r['case']][r['seed']]=r['best'] if r['violation']<=1e-6 else 1e4
for v in ('multistart','tr,frac=125','dirmin_paired'):
    for c in ('dome_4','dome_2m','dome_2','dome_1'):
        a,b=[np.array([R[x,c][s] for s in range(9201,9221)]) for x in('gp,frac=125',v)]
        e=a-b;e=e[abs(e)>1e-3]; print('infeasible=failure',v,c,(e<0).sum(),(e>0).sum(),'raw p %.3f'%(wilcoxon(e).pvalue if len(e) else 1))
for c in ('dome_4','dome_2m','dome_2','dome_1'):
    m=Model(c,10**6); v,x,_=m.descend(np.full(m.n,.5)); print('centre',c,round(100*v,2),m.cost)
    h=[json.loads(l) for l in open('benchmarks/release/dome-confirmation.jsonl')]
    h=[r for r in h if r['case']==c and r['variant']=='dirmin_paired']
    print('  dirmin cost at which its best is within 0.01 kg',[next(k for k,w in r['history'] if w<r['best']+.05) for r in h if any(w<r['best']+.05 for k,w in r['history'])][:6])
