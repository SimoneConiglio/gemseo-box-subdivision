import numpy as np, sys
from scipy.optimize import minimize
from benchmarks.integrated import unseen as u
def jd(Hs):
    n=Hs[0].shape[0]; A=np.array([h/np.linalg.norm(h) for h in Hs]); V=np.linalg.eigh(A[0])[1]
    A=np.array([V.T@a@V for a in A])
    for _ in range(100):
        big=0
        for p in range(n-1):
            for q in range(p+1,n):
                h=np.array([A[:,p,p]-A[:,q,q],2*A[:,p,q]]); G=h@h.T
                t=0.5*np.arctan2(2*G[0,1],G[0,0]-G[1,1]+np.hypot(2*G[0,1],G[0,0]-G[1,1]))
                th=t/1; c,s=np.cos(th/1*0.5*2/1),np.sin(th)
                # angle of 2theta is t => theta=t/2
                c,s=np.cos(t/2),np.sin(t/2); big=max(big,abs(s))
                R=np.eye(n); R[p,p]=R[q,q]=c; R[p,q]=-s; R[q,p]=s
                A=np.einsum('ji,kjl,lm->kim',R,A,R); V=V@R
        if big<1e-9: break
    return V.T
def hess(f,x,h):
    n=len(x); g=f(x)[1]; H=np.array([(f(x+h*e)[1]-g)/h for e in np.eye(n)]); return (H+H.T)/2
def off(W,Hs): 
    r=[]
    for H in Hs:
        M=W@H@W.T; r.append(1-np.sum(np.diag(M)**2)/np.sum(M**2))
    return np.median(r)
n=int(sys.argv[1]); 
for p in [*u.CLASS_A,*u.CLASS_B]:
    if p.startswith("beam"): continue
    nn=(9 if n==10 else 18) if p=="cluster" else n
    f=u.build(p,nn); lo,hi=u._bounds(p); w=hi-lo; rng=np.random.default_rng(1)
    X=[];calls=0;fs=[]
    for k in range(40):
        r=minimize(f,rng.uniform(lo,hi,nn),jac=True,method="L-BFGS-B",bounds=[(lo,hi)]*nn); calls+=2*r.nfev
        if not any(np.linalg.norm(r.x-y)<1e-2*w for y in X): X.append(r.x)
    Hs=[hess(f,rng.uniform(lo,hi,nn),1e-5*w) for _ in range(5)]
    Hs=[H for H in Hs if np.linalg.norm(H)>1e-12] or [np.eye(nn)]
    W=jd(Hs); T=[hess(f,rng.uniform(lo,hi,nn),1e-5*w) for _ in range(20)]
    T=[H for H in T if np.linalg.norm(H)>1e-12]
    rec=np.abs(W@f.rotation.T).max(1).min() if hasattr(f,"rotation") else np.nan
    print(f"{p:16s}{nn:3d} distinct {len(X):2d}/40 calls/descent {calls/40:5.0f} | coupling axes {off(np.eye(nn),T):.3f} found {off(W,T):.3f} worst |cos| {rec:.6f}",flush=True)
