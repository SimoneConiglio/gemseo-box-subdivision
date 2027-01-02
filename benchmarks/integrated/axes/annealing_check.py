# the minimum of the profiles in the domain, by the annealing as it is and by variants; exact functions, no method
import sys,inspect,time
import numpy as np
from benchmarks.integrated import families
import oriented
src=inspect.getsource(oriented.Search.anneal)
import textwrap
def variant(a=None,b=None):
    t=textwrap.dedent(src)
    if a: assert a in t; t=t.replace(a,b)
    ns=dict(vars(oriented)); exec(t,ns); return ns['anneal']
A="np.r_[np.geomspace(1, 0.01, sweeps), np.full(5, 1e-9)]"  # the method since section 12 of PROTOCOL3.md
V={"before":variant(A,"np.geomspace(1, 0.01, sweeps)"),
   "end T/100":variant(A,"np.geomspace(1, 1e-4, sweeps)"),
   "+5 cold":variant()}
n=20
for p in sys.argv[1:]:
    res={k:[] for k in V}; Ts=[]
    for seed in (9501,9502,9503):
        f=families.build(p,n,seed)
        pr=oriented.Problem(lambda x:f(x)[0],lambda x:f(x)[1],f.low,f.high,n); pr.turn(f.rotation)
        s=oriented.Search(pr,oriented.even(n,10),seed=seed,gibbs=True); s.cuts.mesh(240)
        # profiles: the true functions on the grid
        t=s.cuts.t; W=np.abs(f.rotation).sum(1)*(f.high-f.low)
        vs=pr.V(f.place)
        P=np.array([f.terms(f.minimizer+(tt-vs)*W)[0] for tt in t]).T
        Ts.append(np.median(P.std(1))*0.01)
        ref=(f.terms(f.minimizer)[0]).sum()
        for k,g in V.items():
            z,v=g(s,P,set()); res[k].append(f(np.clip(pr.X(v),f.low,f.high))[0]-ref)
    print(f"{p:9s} final T {np.mean(Ts):8.3f}",*[f"{k}: {np.mean(r):7.2f}" for k,r in res.items()],flush=True)
