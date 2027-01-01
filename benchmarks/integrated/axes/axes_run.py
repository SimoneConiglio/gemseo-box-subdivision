import sys,json,os,time,numpy as np
from axes_lib import jd,hess,off
from benchmarks.integrated import unseen as u, algorithm, pilots
from benchmarks.integrated.analyse_test2 import measure
pilot,name,n,seed,m=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5])
f=u.build(name,n); lo,hi=u._bounds(name); w=hi-lo; rng=np.random.default_rng(seed+10**6)
K=5; Hs=[hess(f,rng.uniform(lo,hi,n),1e-5*w) for _ in range(K)]; T=Hs[-2:]; Hs=Hs[:-2]
good=lambda L:[H for H in L if np.linalg.norm(H)>1e-12]
W=jd(good(Hs)) if good(Hs) else np.eye(n)
ok=good(T) and off(W,T)<0.5*off(np.eye(n),T) and off(np.eye(n),T)>1e-6
if not ok: W=np.eye(n)
half=np.abs(W).sum(1)*w/2; c=(lo+hi)/2
class P(algorithm.Problem):
    def __init__(s):
        s.n=n; s.limit=s.budget=2500; s.c=K*(n+1); s.best=np.inf; s.x=None; s.h=[]; s.out=0
    def X(s,v): return c+W.T@(half*(2*v-1))
    def f(s,v):
        if s.c>=s.limit: raise algorithm.Stop
        s.c+=1; x=s.X(v); y=float(f(x)[0]); inside=(x>=lo-1e-9*w).all() and (x<=hi+1e-9*w).all(); s.out+=not inside
        if inside and y<s.best: s.best,s.x=y,v.copy(); s.h.append((s.c,y))
        return y
    def g(s,v):
        if s.c>=s.limit: raise algorithm.Stop
        s.c+=1; return 2*half*(W@f(s.X(v))[1])
S0=algorithm.Search
class SS(S0):
    def __init__(s,*a,**k): k["m"]=m; super().__init__(*a,**k)
algorithm.Search=SS
t=time.time(); p=P(); pilots.run(pilot,p,seed)
a,s,_=measure({"p":name,"h":p.h},f.optimum)
print("R",json.dumps(dict(v=pilot,m=m,p=name,n=n,s=seed,area=a,solved=s,turned=bool(ok),out=p.out,gap=p.best-f.optimum,t=time.time()-t)),flush=True); os._exit(0)
