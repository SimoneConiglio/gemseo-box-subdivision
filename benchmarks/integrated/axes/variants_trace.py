import json,collections,sys
import numpy as np
D=collections.defaultdict(list)
for r in map(json.loads,open(sys.argv[1])):
    for k,c,u,a,b,b0 in r["trace"]: D[r["v"],r["p"],k].append((u,a,np.nan if b is None else b,b is not None and b<b0-1e-3))
for k,v in sorted(D.items()):
    v=np.array(v,float); print(*k,len(v),"calls",int(v[:,0].sum()),"each",np.median(v[:,0]),"start",np.median(v[:,1]).round(1),"end",np.nanmedian(v[:,2]).round(1),"improved",v[:,3].mean().round(2))
