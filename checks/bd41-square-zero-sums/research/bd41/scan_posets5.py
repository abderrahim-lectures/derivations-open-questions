import time, json, os, numpy as np
from finite_algebra import *
from bd41_core import *

t0=time.time()
posets=unlabelled_posets(5)
print("unlabelled 5-posets:", len(posets), "gen time", round(time.time()-t0,2), flush=True)
out=[]
for p in (2,3):
    for k,rel in enumerate(posets):
        A,pairs=incidence_algebra(p,5,rel,label=f"I(P5_{k},F{p})")
        idx=radical_basis_indices(A)
        B=np.eye(A.d,dtype=np.int64)[idx]
        V=Space(A,B)
        # quick: compute S mask and bfs; no full commutators
        Smask=V.square_zero_elements_ambient_check()
        nS=int(Smask.sum())
        dist,counts=V.bfs_distances(Smask)
        mx=int(dist.max())
        # check all J reached
        reached=int((dist>=0).sum())
        # detect 3-chain
        has3 = any((a,b) in rel and (b,c) in rel for (a,b) in rel for (b,c) in rel)
        rec=dict(p=p, k=k, rel=sorted(list(rel)), d=A.d, dimJ=V.r, nS=nS,
                 layers=counts, maxdist_J=mx, reached=reached, Jsize=V.n, has3=has3,
                 time=round(time.time()-t0,2))
        out.append(rec)
        print(json.dumps(rec), flush=True)
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "results", "bd41-posets5-scan.json"),"w") as f: json.dump(out,f,indent=1)
print("TOTAL time", round(time.time()-t0,2), "maxdist distribution", {m:sum(1 for x in out if x['maxdist_J']==m) for m in set(x['maxdist_J'] for x in out)})
