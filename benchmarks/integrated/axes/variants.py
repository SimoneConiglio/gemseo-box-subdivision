"""Variants of the method: v.py <out> <variant,...> <problem,...> <n> <seeds 1-10>, with a trace of the descents.

It patches the method as it was at commit 8b8edee, before the variant ``onlyif`` was adopted: check that commit out to run it."""
import sys,json,inspect,textwrap,os
from concurrent.futures import ProcessPoolExecutor
import numpy as np
def patch(o,name):
    S=o.Search
    def sub(f,*prs):
        t=inspect.getsource(getattr(S,f))
        for a,b in prs: assert t.count(a)==1,(f,a); t=t.replace(a,b)
        ns=vars(o); exec("class _:\n"+t,ns); setattr(S,f,vars(ns["_"])[f])
    step=[]
    slots='zip((hh[0], ("cv", 1, 0), ("cv", 2, 0), rest), REPAIR)'
    flags=set(name.split("+"))
    if "always" in flags: step.append((slots,'zip((SMOOTHERS[0], ("cv", 1, 0), ("cv", 2, 0), rest), REPAIR)'))
    if "only" in flags: step.append((slots,'zip((SMOOTHERS[0],), (0,))'))
    if "onlyif" in flags: step.append((slots,'zip(*(((SMOOTHERS[0],), (0,)) if s.planned and (c.skill >= 0.5).any() else ((hh[0], ("cv", 1, 0), ("cv", 2, 0), rest), REPAIR)))'))
    if "full" in flags:
        step.append(("value = s.box(z, start)",'''if h[0] == INF and (z, h) and s.src == "shaped":
                q = s.descend(start)
                for w in (c.region(q[1])[0], z):
                    s.add(w, list(q)); s.rel.add(w.tobytes())
                value = q[0]
            else:
                value = s.box(z, start)'''))
    if "nopromise" in flags: sub("due",("if s.finish and s.planned","if False and s.planned"))
    step.append(("for z, start, h in batch:","for i_, (z, start, h) in enumerate(batch):\n            s.src = ('shaped' if z.tobytes() in s.shp else 'cv' if h[0]=='cv' else 'smooth')"))
    step.append(("batch.append((pick, start, h))\n                    exc.add(pick.tobytes())","s.shp.add(pick.tobytes()); batch.append((pick, start, h))\n                    exc.add(pick.tobytes())"))
    sub("step",*step)
def one(a):
    name,p,n,seed=a
    from benchmarks.integrated import families, run_test3 as r3
    import oriented as o
    patch(o,name)
    f=families.build(p,n,seed); tr=[]
    S=o.Search; S.shp=set(); S.src="first"; origin={}
    d0=S.descend; r0=S.release
    def descend(s,v,z=None):
        c=s.p.c; start=f(np.clip(s.p.X(np.asarray(v)),f.low,f.high))[0]-f.optimum if v is not None else None; b0=s.p.best; r=None
        kind=("box:"+s.src) if z is not None else "full:"+getattr(s,"rsrc",s.src)
        try: r=d0(s,v,z); return r
        finally:
            tr.append([kind,c,s.p.c-c,round(float(start),3),None if r is None else round(float(r[0]-f.optimum),3),round(float(b0-f.optimum),3)])
            if z is not None: origin[np.array(z,int).tobytes()]=s.src
    def release(s,i):
        s.rsrc="released-"+origin.get(s.Z[i].tobytes(),"?")
        try: return r0(s,i)
        finally: del s.rsrc
    S.descend,S.release=descend,release
    t=r3.register(p,n,seed)
    row=r3.along_directions("profile-full" if name=="profile" else "oriented-full",p,n,seed,t)
    return row|{"v":name,"p":p,"n":n,"s":seed,"trace":tr}
if __name__=="__main__":
    out,vs,ps,n,ks=sys.argv[1:]; a,b=map(int,ks.split("-"))
    done=set()
    if os.path.exists(out): done={(r["v"],r["p"],r["n"],r["s"]) for r in map(json.loads,open(out))}
    from benchmarks.integrated import families as F
    if ps in "AB": todo=[(v,*r) for r in F.RUNS if r[0] in F.CLASSES[ps] and (n=="all" or r[1]==int(n)) and a<=r[2]%100<=b for v in vs.split(",")]
    else: todo=[(v,p,int(n),9500+k) for p in ps.split(",") for k in range(a,b+1) for v in vs.split(",")]
    todo=[t for t in todo if t not in done]
    from concurrent.futures import as_completed
    with ProcessPoolExecutor(4,max_tasks_per_child=1) as e:
        for fu in as_completed([e.submit(one,t) for t in todo]):
            open(out,"a").write(json.dumps(fu.result())+"\n")
    print("DONE",len(todo))
