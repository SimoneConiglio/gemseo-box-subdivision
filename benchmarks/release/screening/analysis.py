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
import json,glob,numpy as np
from scipy.stats import spearmanr,wilcoxon
D=np.load('starts.npz'); R={}
for f in glob.glob('descents*.jsonl'):
    for l in open(f): r=json.loads(l); R[r['i'],r['s']]=r
c,b=[np.array([R[i,s]['f'] for i in range(40)]) for s in('c','b150')]
nc,nb=[np.array([R[i,s]['n'] for i in range(40)]) for s in('c','b150')]
f1,f4=D['f150'],D['f450']
print('n',len(R),'cost',nc.mean(),nb.mean())
for k,v in dict(center=c,box150=b,box450_value=f4).items(): print(k,np.quantile(v,[0,.1,.25,.5,.75,1]).round(4),'C',round(np.median(v),4))
print('box better',(b<c-1e-6).sum(),'worse',(b>c+1e-6).sum(),wilcoxon(b,c))
print('halves',[(int((b<c)[s].sum()),round(np.median(b[s]-c[s]),4)) for s in(slice(0,20),slice(20,40))])
for k,v in dict(f150=f1,f450=f4).items(): 
    r=spearmanr(v,b); print(k,'-> release rho',round(r[0],2),'p',round(r[1],4),' center',round(spearmanr(v,c)[0],2))
    q=np.argsort(v)[:10]; print('  release median: best quarter %.4f, others %.4f; min %.4f'%(np.median(b[q]),np.median(np.delete(b,q)),b[q].min()))
g=np.random.default_rng(0); B=56000
def sim(kind,frac=None,m=4000):
    o=[]
    for _ in range(m):
        if kind=='c': i=g.integers(0,40,int(B/nc.mean())); o.append(c[i].min())
        else:
            K=int(B/(150+frac*nb.mean())); i=g.integers(0,40,K); q=i[np.argsort(f1[i])[:max(1,int(frac*K))]]; o.append(b[q].min())
    return np.median(o),np.mean(o)
print('multistart',sim('c')); [print('screen',q,sim('b',q)) for q in(1,.5,.25,.1)]
q=np.argsort(f1)[:10]
for t in(4.43,4.44,4.45,4.48): print(t,'multistart',(c<t).sum(),'/40 expected per run %.1f'%((c<t).mean()*B/nc.mean()),'| top quarter',(b[q]<t).sum(),'/10 all boxes',(b<t).sum(),'expected %.1f'%((b[q]<t).mean()*.25*B/(150+.25*nb.mean())))
