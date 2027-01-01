import json,sys,collections,numpy as np
D=collections.defaultdict(list)
for l in open(sys.argv[1]):
    if l.startswith("R "): r=json.loads(l[2:]); D[r["v"],r["m"],r["p"],r["n"]].append(r)
for k,R in sorted(D.items()): print(k,len(R),"area %.1f solved %.0f turned %d out %.0f gap %.2g t %.0f"%(np.mean([r["area"] for r in R]),np.mean([r["solved"] for r in R]),sum(r["turned"] for r in R),np.mean([r["out"] for r in R]),np.median([r["gap"] for r in R]),np.mean([r["t"] for r in R])))
