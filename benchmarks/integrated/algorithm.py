import sys, json, time, numpy as np, warnings
from contextlib import suppress
from scipy.optimize import minimize
from benchmarks import surrogate_master as sm
warnings.filterwarnings("ignore")
class Stop(BaseException): pass
class Enough(Exception): pass

class Problem:
    """Objective over the unit cube; a value and a gradient cost one call each."""
    def __init__(s, name, n, budget):
        from benchmarks.problems import PROBLEMS
        s.p=PROBLEMS[name]; s.n=n; s.L=s.p.lower_bound; s.W=s.p.upper_bound-s.L
        s.limit=s.budget=budget; s.c=0; s.best=np.inf; s.x=None; s.h=[]
    def f(s,u):
        if s.c>=s.limit: raise Stop
        s.c+=1; v=float(s.p.objective(s.L+s.W*u))
        if v<s.best: s.best,s.x=v,u.copy(); s.h.append((s.c,v))
        return v
    def g(s,u):
        if s.c>=s.limit: raise Stop
        s.c+=1; return s.W*np.asarray(s.p.gradient(s.L+s.W*u),float).ravel()

class Phi:
    """Increasing transformation (exp(a z)-1)/a of the scaled objective, linear beyond |z|=3."""
    def __init__(s,a=0.,mu=0.,sd=1.): s.a,s.mu,s.sd=a,mu,sd
    def __call__(s,y):
        z=(np.asarray(y,float)-s.mu)/s.sd
        if not s.a: return z
        c=z.clip(-3,3); return np.expm1(s.a*c)/s.a+np.exp(s.a*c)*(z-c)
    def slope(s,y):
        z=(np.asarray(y,float)-s.mu)/s.sd; return np.exp(s.a*z.clip(-3,3))/s.sd
    def inverse(s,p):
        if s.a:
            lo,hi=np.expm1(-3*s.a)/s.a,np.expm1(3*s.a)/s.a; c=np.clip(p,lo,hi)
            z=np.log1p(s.a*c)/s.a; p=z+(p-c)*np.exp(-s.a*z)
        return s.mu+s.sd*p

class Cuts:
    """Cuts linear in the one-hot vector, fitted to every value and gradient computed.

    Each variable has a cubic spline; its coefficients minimize the weighted squared
    errors on the values and on the gradients, plus a penalty on the second differences.
    A finite bandwidth weights the points by their distance to the centre of the cut.
    """
    def __init__(s,n,m,knots=6,cells=20):
        from scipy.interpolate import BSpline
        s.n,s.m,s.q=n,m,m*knots; q=s.q; s.N=q+3; s.G=m*cells
        kn=np.arange(-3,q+4)/q; e=np.eye(s.N); s.B=BSpline(kn,e,3); s.dB=s.B.derivative()
        s.X=[];s.y=[];s.XG=[];s.D=[];s.yg=[];s.phi=Phi(); D=np.diff(np.eye(s.N),2,axis=0); s.P=D.T@D
        tt=(np.arange(s.G)+.5)/s.G; s.BT=s.B(tt); s.t=tt
        s.V=np.zeros((0,n*s.N)); s.DD=np.zeros((0,n,s.N)); s.cache={}
    def add(s,x,d):
        k=next((k for k in range(len(s.X)-1,-1,-1) if (s.X[k]==x).all()),None)
        s.yg.append(s.y[k] if k is not None else np.median(s.y)); s.XG.append(x.copy()); s.D.append(d)
    def value(s,x,v): s.X.append(x.copy()); s.y.append(v)
    def sync(s):
        k=len(s.V)
        if k<len(s.X):
            X=np.array(s.X[k:]); s.V=np.vstack([s.V,s.B(X).reshape(len(X),-1)])
        k=len(s.DD)
        if k<len(s.XG):
            s.DD=np.concatenate([s.DD,s.dB(np.array(s.XG[k:]))/s.m])
    def fit(s,c,h,lam,wd=1.0):
        """Coefficients (n, N) of the cut centred at c."""
        s.sync(); X=np.array(s.X); y=s.phi(s.y); XG=np.array(s.XG); D=np.array(s.D)*s.phi.slope(s.yg)[:,None]/s.m; n,N=s.n,s.N
        sp=np.median(y)-y.min()+1e-12; down=1/(1+((y-np.median(y)).clip(0)/(3*sp))**2); sc=max(np.minimum(y,np.median(y)+3*sp).std(),1e-12)
        if np.isinf(h): wv=np.ones(len(X)); wg=np.ones(len(XG))
        else:
            d=((X-c)**2).mean(1); g=((XG-c)**2).mean(1); d0=min(d.min(),g.min())
            wv=np.exp(-(d-d0)/2/h/h)+1e-6; wg=np.exp(-(g-d0)/2/h/h)+1e-6
        wv=wv*down; mu=wv@y/wv.sum(); r=(y-mu)/sc; V=s.V-(wv@s.V)/wv.sum()
        M=(V*wv[:,None]).T@V; rhs=V.T@(wv*r)
        for j in range(n):
            a=slice(j*N,(j+1)*N); Q=s.DD[:,j]; M[a,a]+=wd*(Q*wg[:,None]).T@Q+lam*s.P+1e-4*np.eye(N)
            rhs[a]+=wd*Q.T@(wg*D[:,j]/sc)
        from scipy.linalg import cho_factor,cho_solve
        return sc*cho_solve(cho_factor(M,check_finite=False),rhs,check_finite=False).reshape(n,N)
    def transform(s,Z,F,grid):
        """The transformation of least leave-one-out error, measured on the objective itself."""
        cap=np.median(F)+2*(np.median(F)-F.min()+1e-12); y=np.minimum(F,cap); mu,sd=np.median(y),y.std()+1e-12; best=(np.inf,Phi(0.,mu,sd)); s.Z=Z
        for a in grid:
            p=Phi(a,mu,sd); s.F=p(y); s.crossval(None); v=np.abs(np.minimum(p.inverse(s.loo),cap)-y).mean()
            if v<.97*best[0]: best=(v,p)
        s.phi=best[1]
    def crossval(s,C,kappa=0):
        """As boxes, with the penalty of least leave-one-out error, in closed form."""
        n,m=s.n,s.m; J=np.arange(n); A=np.eye(m)[s.Z].reshape(len(s.Z),-1); y=s.F
        y=np.minimum(y,np.median(y)+2*(np.median(y)-y.min()+1e-12)); r=y-y.mean(); V=A-A.mean(0); N=len(y); best=(np.inf,None)
        g=np.arange(m)-(m-1)/2
        g=g/abs(g).max(); d=abs(g[:,None]-g[None]); lin=np.outer(g,g); q2=np.outer(g*g,g*g)
        sm=lambda l:(1+5**.5*d/l+5*d*d/3/l/l)*np.exp(-5**.5*d/l)
        for K0 in (lin+q2,lin+q2+.1*sm(1.),lin+q2+sm(.6),.1*(lin+q2)+sm(.25)):
            VK=np.einsum('ijk,kl->ijl',V.reshape(N,n,m),K0).reshape(N,-1); G=VK@V.T; e,Q=np.linalg.eigh(G); e=e.clip(0); q=Q.T@r
            for lam in 10.**np.arange(-2,3.1,.5):
                a=Q@(q/(e+lam)); d=(Q*Q)@(1/(e+lam)); loo=((a/d)**2).mean()
                if loo<best[0]: best=(loo,VK.T@a,r@a/N,VK,Q,e+lam,K0,a/d)
        s.loo=y-best[7]; w=best[1].reshape(n,m)
        if C is None: return
        if kappa:
            # the coefficients are lowered by their own standard deviation
            _,_,v2,VK,Q,ev,K0,_=best; H=(Q.T@VK)/np.sqrt(ev)[:,None]
            w=w-kappa*np.sqrt((v2*(np.tile(np.diag(K0),n)-(H*H).sum(0))).clip(0)).reshape(n,m)
        I=np.minimum((C*m).astype(int),m-1); T=w[None]-w[J,I][:,:,None]
        return T,np.full(T.shape,s.G//m//2)
    def boxes(s,C,lam,wd=0):
        """Least squares on the values of the boxes only, one coefficient per interval."""
        n,m=s.n,s.m; Z,y=s.Z,s.F; J=np.arange(n); A=np.eye(m)[Z].reshape(len(Z),-1)
        y=np.minimum(y,np.median(y)+3*(np.median(y)-y.min()+1e-12)); r=y-y.mean(); V=A-A.mean(0); M=V.T@V
        D=np.diff(np.eye(m),2,axis=0); D1=np.diff(np.eye(m),1,axis=0); D3=np.diff(np.eye(m),3,axis=0); P=(lam*(D.T@D)+.1*lam*(D1.T@D1) if not wd else lam*(D3.T@D3)+wd*(D1.T@D1))+1e-3*np.eye(m)
        for j in J: M[j*m:j*m+m,j*m:j*m+m]+=P
        w=np.linalg.solve(M,V.T@r).reshape(n,m); I=np.minimum((C*m).astype(int),m-1)
        T=w[None]-w[J,I][:,:,None]
        return T,np.full(T.shape,s.G//m//2)
    def tables(s,C,v,cfg):
        h,lam,wd=cfg; n=s.n; K=len(C)
        if h=='box': return s.boxes(C,lam,wd)
        if h=='cv': return s.crossval(C,lam)
        if np.isinf(h): co=[s.fit(None,h,lam,wd)]*K
        else:
            co=[s.fit(c,h,lam,wd) for c in C[:3]]
            co=[co[k] if k<3 else co[int(((C[:3]-C[k])**2).sum(1).argmin())] for k in range(K)]
        T=[];W=[]
        for k in range(K):
            if k and co[k] is co[k-1]: P=P0
            else: P=P0=co[k]@s.BT.T
            at=np.einsum('jb,jb->j',s.B(C[k]),co[k])
            Q=(P-at[:,None]).reshape(n,s.m,-1); T.append(Q.min(2)); W.append(Q.argmin(2))
        return np.array(T),np.array(W)

I=np.inf
TRACE=None
HS3=((I,.1,1.),('box',.3,0),('box',100,.01),(.05,1e-2,1.))
HS4=((I,.1,1.),('box',.3,0),('box',100,.01),(.15,1e-2,1.),(.05,1e-2,1.))
HS7=((I,.1,1.),(I,1e-3,1.),('cv',0,0),(.15,1e-2,1.),(.05,1e-2,1.))
HS8=((I,.1,1.),(I,1e-3,1.),(I,1e4,1e-3),('cv',0,0),(.15,1e-2,1.),(.05,1e-2,1.))
HS5=((I,.1,1.),('cv',0,0),(.15,1e-2,1.),(.05,1e-2,1.))
HS6=((I,.1,1.),('cv',0,0),('box',.3,0),(.15,1e-2,1.),(.05,1e-2,1.))
HS2=((I,.1,1.),('box',.3,0),('box',10,0),(.15,1e-2,1.),(.05,1e-2,1.))
HS=((I,.1,1.),('box',.3,0),(.15,1e-2,1.),(.05,1e-2,1.))
class Window:
    """The problem restricted to a window, seen as a unit cube."""
    def __init__(s,p,lo,w): s.p,s.lo,s.w,s.n=p,lo,w,p.n
    c=property(lambda s:s.p.c); best=property(lambda s:s.p.best)
    def f(s,u): return s.p.f(s.lo+s.w*u)
    def g(s,u): return s.w*s.p.g(s.lo+s.w*u)
class Search:
    """The outer approximation on one window."""
    def __init__(s,p,data,m,covers,pts,hs,share,won0,rep,dist,seq=0,sel='err',kap=None,late=0,tr=0,phi=(),skip=0,far=0):
        s.far=far; s.gb,s.grel=[],[]; s.skip=skip; s.phi=phi; s.tr,s.rad=tr,{}; s.late,s.go=late,True; s.kap=kap; s.seq,s.sel,s.got=seq,sel,{h:[] for h in hs}
        s.p,s.data,s.m,s.pts,s.hs,s.share,s.rep,s.dist,s.n=p,data,m,pts,hs,share,rep,dist,p.n
        s.cuts=Cuts(p.n,m); s.Z,s.F,s.X,s.GR=[],[],[],[]; s.rel=set(); s.won=list(won0); s.spent=0; s.err={h:[] for h in hs}
        X,y,XG,D=data
        for x,v in zip(X,y):
            u=(x-p.lo)/p.w
            if (u>=0).all() and (u<=1).all(): s.cuts.value(u,v)
        for x,d in zip(XG,D):
            u=(x-p.lo)/p.w
            if (u>=0).all() and (u<=1).all(): s.cuts.add(u,d*p.w)
        s.covers=covers; s.doe=None
    def descend(s,u,lo,hi,points,w):
        p=s.p; b=[np.inf,None,None]; cnt=[0]; X,y,XG,D=s.data
        def f(z):
            x=np.clip(z*w,lo,hi)
            if points and cnt[0]>=points: raise Enough
            cnt[0]+=1; v=p.f(x); s.cuts.value(x,v); X.append(p.lo+p.w*x); y.append(v)
            if v<b[0]: b[:]=v,x,None
            return v
        def g(z):
            x=np.clip(z*w,lo,hi); d=p.g(x); s.cuts.add(x,d); XG.append(p.lo+p.w*x); D.append(d/p.w)
            if b[1] is not None and (x==b[1]).all(): b[2]=d
            return w*d
        with suppress(Enough):
            minimize(f,u/w,jac=g,method='SLSQP',bounds=list(zip(lo/w,hi/w)),options=dict(maxiter=points or 1000,ftol=1e-9))
        return b
    def add(s,z,b):
        k=[i for i,q in enumerate(s.Z) if (q==z).all()]
        if not k: s.Z.append(z.copy());s.F.append(b[0]);s.X.append(b[1]);s.GR.append(b[2])
        elif b[0]<s.F[k[0]]: s.F[k[0]],s.X[k[0]],s.GR[k[0]]=b
        return b[0]
    def box(s,z,start=None):
        m=s.m; lo,hi=z/m,(z+1)/m
        return s.add(z,s.descend((lo+hi)/2 if start is None else np.clip(start,lo,hi),lo,hi,s.pts,1/m))
    def design(s,u):
        for z in sm.covering_boxes(np.minimum((u*s.m).astype(int),s.m-1),s.m,s.covers): s.box(z)
    def held(s,i):
        g,x,z,m=s.GR[i],s.X[i],s.Z[i],s.m
        if g is None: return False
        e=1e-6; return bool((((x<=z/m+e)&(g>0)&(z>0))|((x>=(z+1)/m-e)&(g<0)&(z<m-1))).any())
    def release(s,i):
        n,m=s.n,s.m; s.rel.add(s.Z[i].tobytes()); c=s.p.c; v=s.F[i]
        try: b=s.descend(s.X[i],np.zeros(n),np.ones(n),0,1.)
        finally: s.spent+=s.p.c-c
        q=np.minimum((b[1]*m).astype(int),m-1); s.won[0]+=b[0]<=min(s.F) and b[0]<v-1e-9*abs(v); s.add(q,b); s.rel.add(q.tobytes())
    def away(s,U,y):
        """A descent without the bounds of the box, from the best predicted box far from the points known."""
        n,m=s.n,s.m; s.cuts.Z,s.cuts.F=np.array(s.Z),y; s.cuts.phi=Phi(); J=np.arange(n); b=int(y.argmin()); rng=np.random.default_rng(len(s.Z))
        T=s.cuts.tables(U[[b]],y[[b]],('cv',0,0))[0][0]; Q=rng.integers(m,size=(2000,n)); d=np.linalg.norm((Q[:,None]+.5)/m-U[None],axis=2).min(1) if len(U)*n<1e4 else np.array([np.linalg.norm((q+.5)/m-U,axis=1).min() for q in Q])
        ok=np.flatnonzero(d>=min(s.dist*np.sqrt(n),np.quantile(d,.5))); z=Q[ok[T[J,Q[ok]].sum(1).argmin()]]; c=s.p.c; b0=s.p.best
        try: v=s.descend((z+.5)/m,np.zeros(n),np.ones(n),0,1.)
        finally: s.spent+=s.p.c-c
        s.won[0]+=v[0]<b0-1e-9*abs(b0); q=np.minimum((v[1]*m).astype(int),m-1); s.add(q,v); s.rel.add(q.tobytes())
    def step(s):
        """Release bounds, or solve a batch of boxes chosen by the master."""
        n,m,rep,hs,seq=s.n,s.m,s.rep,s.hs,s.seq; J=np.arange(n); y=np.array(s.F); b=int(y.argmin()); U=np.array(s.X); Z=s.Z
        # late=2: also when the last descent gained more per call than the last boxes
        first=s.late==2 and len(s.gb)>=1 and (not s.grel or (s.grel[-1]>0 and s.grel[-1]>=np.mean(s.gb[-2:])))
        if s.share and (first or not (s.late and s.go)):
            C=[i for i in np.argsort(y,kind='stable') if Z[i].tobytes() not in s.rel and (i==b or s.held(i)) and (i==b or not((y<y[i])&(np.linalg.norm(U-U[i],axis=1)<s.dist*np.sqrt(n))).any())]
            if C and (C[0]==b or first or s.spent<s.won[0]/sum(s.won)*s.p.c):
                c0,b0=s.p.c,s.p.best
                try: s.release(C[0])
                finally: s.grel.append((b0-s.p.best)/max(1,s.p.c-c0))
                return
            if s.far and not C and s.p.c>=0 and s.spent<s.won[0]/sum(s.won)*s.p.c and len(s.gb)>1 and s.gb[-1]<=0: s.away(U,y); return
        A=np.array(Z)
        if s.phi: s.cuts.transform(A,y,s.phi)
        else: s.cuts.phi=Phi()
        phi=s.cuts.phi; y=phi(y); exc={z.tobytes() for z in A}; batch=[]; order=np.argsort(y,kind='stable')[:40]; best=s.p.best; c1=s.p.c
        if s.sel=='err': hh=sorted(hs,key=lambda h:np.median(s.err[h][-20:]) if s.err[h] else 0)
        else: hh=sorted(hs,key=lambda h:np.mean([(y<v).mean() for v in s.got[h][-6:]]) if s.got[h] else 0)
        Ts={}; s.cuts.Z,s.cuts.F=A,y
        probes=len(rep)
        for q in range(probes):
            if s.kap:
                cand=[g for g in hh if g[0]!='cv' or not g[1]]
                rest=cand[-1] if len(cand)<3 else cand[1+getattr(s,'turn',0)%(len(cand)-1)] if s.kap[1] else cand[2+getattr(s,'turn',0)%(len(cand)-2)]
                h=[cand[0],('cv',s.kap[0],0),('cv',s.kap[1],0) if s.kap[1] else cand[1],rest][q]
                if q==3:
                    s.turn=getattr(s,'turn',0)+1
                    # a cut much less reliable than the best one is followed one time in four
                    if s.skip and s.turn%4 and s.err[rest] and np.median(s.err[rest][-20:])>s.skip*np.median(s.err[cand[0]][-20:]): continue
            elif seq: s.turn=getattr(s,'turn',-1)+1; h=hh[0] if s.turn%2==0 else hh[1+(s.turn//2)%(len(hh)-1)]
            else: h=hh[0] if q<max(1,probes-len(hs)+1) else hh[q-(probes-len(hs))]
            if h not in Ts:
                T,W=s.cuts.tables(U[order],y[order],h); far=(A[:,None]!=A[order][None]).sum(2)
                pred=y[order][None]+np.array([T[:,J,a].sum(1) for a in A])
                Ts[h]=(T,W,np.where(far>0,(pred-y[:,None])/np.maximum(far,1),0).max(0).clip(0))
            T,W,c=Ts[h]; Zc=A[order]; vc=y[order]; c=c*rep[q]; R=T-c[:,None,None]
            for k in range(len(Zc)): R[k,J,Zc[k]]+=c[k]
            pick,pv=None,np.inf; loc=s.tr and not (h[0]=='cv' and h[1])
            if loc:
                # exact for one cut: the best changes of at most rad variables of the best box
                rad=max(1,int(round(s.rad.setdefault(h,float(n)))))
                while pick is None:
                    z=A[b].copy(); used=set()
                    for _ in range(rad):
                        base=vc+R[:,J,z].sum(1); V=(base[:,None,None]+R-R[:,J,z][:,:,None]).max(0); V[J,z]=np.inf
                        if used: V[list(used)]=np.inf
                        o=np.argsort(V,None)
                        if pick is not None and V.flat[o[0]]>=base.max()-1e-12: break
                        for i in o[:300]:
                            j,k=divmod(int(i),m); w=z.copy(); w[j]=k
                            if w.tobytes() not in exc:
                                if V[j,k]<pv: pick,pv=w,V[j,k]
                                break
                        j,k=divmod(int(o[0]),m); z[j]=k; used.add(j)
                    # every box within the radius is known: the radius grows
                    if pick is None:
                        if rad>=n: break
                        rad=min(n,2*rad); s.rad[h]=float(rad)
            for z in [] if loc else [A[b],T[0].argmin(1),*A[order[1:3]]]:
                z=z.copy()
                for _ in range(3*n):
                    base=vc+R[:,J,z].sum(1); V=(base[:,None,None]+R-R[:,J,z][:,:,None]).max(0); o=np.argsort(V,None)
                    if base.max()<pv and z.tobytes() not in exc: pick,pv=z.copy(),base.max()
                    for i in o[:200]:
                        j,k=divmod(int(i),m); w=z.copy(); w[j]=k
                        if w.tobytes() not in exc:
                            if V[j,k]<pv: pick,pv=w,V[j,k]
                            break
                    j,k=divmod(int(o[0]),m)
                    if V[j,k]>=base.max()-1e-12: break
                    z[j]=k
            if pick is None: continue
            pick=np.asarray(pick,int); k=int(np.argmax(vc+R[:,J,pick].sum(1))); st=(pick*s.cuts.G//m+W[k,J,pick]+.5)/s.cuts.G
            batch.append((pick,st,{g:(y[order]+Ts[g][0][:,J,pick].sum(1))[0] for g in Ts},h)); exc.add(pick.tobytes())
        if seq or s.kap:
            for h in hs:
                if h not in Ts: Ts[h]=(s.cuts.tables(U[order[:1]],y[order[:1]],h)[0],)
            batch=[(z,st,{g:y[order[0]]+Ts[g][0][0,J,z].sum() for g in Ts},h) for z,st,_,h in batch]
        if not batch: raise Stop
        for z,st,preds,h in batch:
            preds={g:float(phi.inverse(v)) for g,v in preds.items()}; inc=min(s.F); H=int((z!=s.Z[int(np.argmin(s.F))]).sum()); v=s.box(z,st)
            if s.tr and h in s.rad: s.rad[h]=min(n,max(H,s.rad[h])*2) if v<inc-1e-6*abs(inc) else max(1.,min(H,s.rad[h])/2) if s.rad[h]>1 else (n if s.tr==2 else 1.)
            TRACE and TRACE.append((h,round(float(preds[h]),2))); s.got.setdefault(h,[]).append(v)
            for g in s.hs:
                if g in preds: s.err[g].append(abs(preds[g]-v))
        s.gb.append((best-s.p.best)/max(1,s.p.c-c1)); s.go=s.p.best<best-1e-6*abs(best); s.won[1]+=s.p.best<best-1e-9*abs(best)
def run(p,seed,m=10,covers=2,pts=10,hs=HS,reserve=10,share=.5,won0=(1,4),rep=(0,0,.3,1),dist=.25,zoom=.2,pat=4,zcov=1,zshare=.4,zpat=3,seq=0,sel='err',kap=None,late=0,tr=0,phi=(),skip=0,far=0,zfrom=0,verbose=0):
    n=p.n; p.limit=p.budget-reserve*n; data=([],[],[],[]); kw=dict(m=m,pts=pts,hs=hs,share=share,won0=won0,rep=rep,dist=dist,seq=seq,sel=sel,kap=kap,late=late,tr=tr,phi=phi,skip=skip,far=far); nw=0; deep=False
    root=Search(Window(p,np.zeros(n),1.),data,covers=covers,**kw)
    def until_stall(s,k):
        q=0; start=p.best
        while q<k:
            b=p.best; s.step(); q=0 if p.best<b-1e-6*abs(b) else q+1
        return p.best<start-1e-6*abs(start)
    boxes=0
    try:
        root.design(np.random.default_rng(seed).uniform(size=n))
        inside=0; w=zoom; seen=None
        while True:
            until_stall(root,pat)
            # the windows get at most a share of the budget, and only around a new best point
            while zoom and p.c>=zfrom*p.limit and inside<zshare*p.c and (seen is None or p.best<seen-1e-6*abs(seen) or w>zoom**2*1.01):
                if seen is not None and p.best<seen-1e-6*abs(seen) and not deep: w=zoom
                c0=p.c; nw+=1; lo=np.clip(p.x-w/2,0,1-w); b0=p.best; seen=b0
                s=Search(Window(p,lo,w),data,covers=zcov,**kw)
                try: s.design((p.x-lo)/w); until_stall(s,zpat)
                finally: inside+=p.c-c0
                deep=p.best<b0-1e-6*abs(b0)
                if verbose: print('window',round(w,3),c0,p.c,round(b0,3),round(p.best,3))
                if not deep: w=w*zoom if w>zoom**2*1.01 else zoom; 
                if not deep and w==zoom: break
    except Stop: pass
    p.limit=p.budget; before=p.best
    with suppress(Stop): root.descend(p.x,np.zeros(n),np.ones(n),0,1.)
    if verbose: print('a',root.cuts.phi.a,'boxes',len(root.Z),'released',len(root.rel),'spent',root.spent,{h:len(v) for h,v in root.got.items()},{h:float(np.median(e)) for h,e in root.err.items() if e})
    return dict(best=p.best,boxes=len(root.Z),rel=nw,cost=p.c,before=before,h=p.h)
if __name__=='__main__':
    name,n,seed=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); t=time.time(); p=Problem(name,n,2500)
    kw=eval('dict(%s)'%sys.argv[4]) if len(sys.argv)>4 else {}
    r=run(p,seed,**kw); o=None
    with suppress(Exception): o=float(p.p.optimum(n))
    s=next((c for c,v in r['h'] if o is not None and v-o<=1e-4*max(1,abs(o))),None)
    print(f"{name:24s} {n} {seed} best {r['best']:.5g} opt {o} solved_at {s} boxes {r['boxes']} rel {r['rel']} t {time.time()-t:.0f}",flush=True)
