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
