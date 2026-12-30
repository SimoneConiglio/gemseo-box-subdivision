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
import sys,numpy as np
from scipy.stats import spearmanr
TOL=1e-6
p=sys.argv[1]; nx=int(sys.argv[2]); ne=int(sys.argv[3]); w=nx+2+ne
a=np.memmap(p,np.float64,'r'); n=a.size//w; a=a[:n*w].reshape(n,w)
X=np.array(a[:,:nx]); C=np.array(a[:,nx]); V=np.array(a[:,nx+1])
J=np.sort(np.concatenate([np.arange(k,nx,6) for k in(0,1,4)]))
t=X[:,J]*10-.5; st=np.where(np.abs(t-t.round()).max(1)<1e-9)[0]
F=C+1000*np.maximum(0,V-TOL)
ends=np.append(st[1:],n)
print(p.split('/')[-1],'rows',n,'boxes',len(st),'len med',np.median(ends-st))
B=[F[s:min(e,s+460)] for s,e in zip(st,ends) if e-s>=100 ]
fin=np.array([b.min() for b in B]); print('final quantiles',np.quantile(fin,[0,.1,.25,.5,.75,1]).round(3))
for k in(5,10,20,30,50,75,100,150,200,300):
    v=np.array([b[:k].min() for b in B]); q=np.argsort(v)[:len(v)//4]; top=set(np.argsort(fin)[:len(v)//10])
    print(k,'rho %.2f'%spearmanr(v,fin)[0],'10%% best kept in the top quarter: %d/%d'%(len(top&set(q)),len(top)),'median gap %.3f'%np.median(v-fin))
