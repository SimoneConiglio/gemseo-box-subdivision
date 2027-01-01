# gradients, optimum, coupling measured before any run, share of random descents which reach the best of 200
import sys,numpy as np
from scipy.optimize import minimize
from concurrent.futures import ProcessPoolExecutor
from benchmarks.integrated import families as u
from benchmarks.problems import PROBLEMS
u.register()
def one(t):
    p,n=t; P=PROBLEMS[p]; f,g=P.objective,P.gradient; lo,hi=P.lower_bound,P.upper_bound; w=hi-lo; rng=np.random.default_rng(1)
    e=0
    for _ in range(4):
        x=rng.uniform(lo,hi,n); d=rng.normal(size=n); d/=np.linalg.norm(d); h=1e-6*w; a=(f(x+h*d)-f(x-h*d))/2/h; b=np.ravel(g(x))@d; e=max(e,abs(a-b)/max(1,abs(a),np.linalg.norm(g(x))/n**.5))
    ok="-"; opt=np.nan
    if not p.startswith("beam"):
        b=u.build(p,n); opt=b.optimum
        if opt==opt: ok="%.0e %.0e"%(abs(f(b.place)-opt),np.linalg.norm(g(b.place)))
    off=[]
    for _ in range(10):
        x=rng.uniform(lo,hi,n); h=1e-5*w; g0=np.ravel(g(x)); H=np.array([(np.ravel(g(x+h*v))-g0)/h for v in np.eye(n)]); H=(H+H.T)/2; s=np.sum(H**2)
        if s>1e-20: off.append(1-np.sum(np.diag(H)**2)/s)
    F=[minimize(f,rng.uniform(lo,hi,n),jac=lambda x:np.ravel(g(x)),method="L-BFGS-B",bounds=[(lo,hi)]*n).fun for _ in range(200)]
    b=min(F) if opt!=opt else opt; tol=np.log(1.01) if p.startswith("beam") else 1e-4*max(1,abs(b))
    return f"{p:20s}{n:3d} grad {e:.0e} opt {ok:12s} coupling {np.median(off):.4f} distinct {len(np.unique(np.round(F,4))):3d} hit {np.mean(np.array(F)<=b+tol):.3f} below {min(F)-b:+.1e}"
if __name__=="__main__":
    T=sorted({r[:2] for r in u.RUNS},key=lambda t:([k for k,v in u.FAMILIES.items() if t[0] in v],t))
    with ProcessPoolExecutor(4) as q:
        for l in q.map(one,T): print(l,flush=True)
