import json, time, os, numpy as np
from finite_algebra import *
from bd41_core import *

out = []
def do(A, y_space=None, full_check=True):
    t=time.time()
    idx = radical_basis_indices(A)
    B = np.eye(A.d, dtype=np.int64)[idx]
    fullS = int(A.square_zero_elements().size) if (full_check and A.n <= 60000) else None
    res, V, Smask, Cmask, dist = analyze_space(A, B, y_space=y_space, full_s_check=fullS)
    res["algebra_names"] = A.names
    res["maxk_all_J"] = None
    out.append(res)
    print(json.dumps(res), flush=True)
    return A,V,Smask,Cmask,dist,res

for p in (2,3):
    # path algebras
    A2 = path_algebra(p, 2, [(0,1,'a')], f"kA2(F{p})")
    A3 = path_algebra(p, 3, [(0,1,'a'),(1,2,'b')], f"kA3(F{p})")
    K  = path_algebra(p, 2, [(0,1,'a'),(0,1,'b')], f"kKron(F{p})")
    for A in (A2,A3,K):
        do(A)
    # dual numbers T(k,k) = k[eps]/eps^2; construct as trivial extension of k (d=1)
    k = Algebra(p, [[[1]]], names=["1"], label=f"k(F{p})")
    D = trivial_extension(k, label=f"T(k,k)(F{p})")
    print("dual numbers d=",D.d, "names", D.names)
    do(D)
    # trivial extensions of A2, A3, Kronecker
    for A in (A2,A3,K):
        B = trivial_extension(A, label=f"T({A.label},{A.label})")
        if B.n <= 60000:
            do(B, full_check=True)
        else:
            print(f"{B.label}: d={B.d} n={B.n} too big for full y-space scan; skipped here", flush=True)
            idx = radical_basis_indices(B)
            basis = np.eye(B.d, dtype=np.int64)[idx]
            V = Space(B, basis)
            Smask = V.square_zero_elements_ambient_check()
            print(f"  subspace dim={V.r} size={V.n} nS={int(Smask.sum())}", flush=True)
            dist, counts = V.bfs_distances(Smask)
            print(f"  layers over all J: {counts}, maxdist={int(dist.max())}, count reached={int((dist>=0).sum())}", flush=True)

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "results", "bd41-paths-trivial-data.json"), "w") as f:
    json.dump(out, f, indent=1)
