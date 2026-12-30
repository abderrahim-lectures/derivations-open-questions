import json, time, os, numpy as np
from finite_algebra import *
from bd41_core import *

out = []
for p in (2, 3):
    for n in (3, 4):
        posets = unlabelled_posets(n)
        print(f"p={p} n={n}: {len(posets)} unlabelled posets", flush=True)
        for k, rel in enumerate(posets):
            A, pairs = incidence_algebra(p, n, rel, label=f"I(P{n}_{k},F{p})")
            idx = radical_basis_indices(A)
            B = np.eye(A.d, dtype=np.int64)[idx]
            # full S check
            fullS = int(A.square_zero_elements().size) if A.n <= 60000 else None
            res, V, Smask, Cmask, dist = analyze_space(A, B, full_s_check=fullS)
            res["n_vertices"] = n
            res["poset_index"] = k
            res["poset_rel"] = sorted(list(rel))
            res["algebra_names"] = A.names
            res["abs_relations"] = len(rel)
            out.append(res)
            print(json.dumps(res), flush=True)

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "results", "bd41-incidence-data.json"), "w") as f:
    json.dump(out, f, indent=1)
