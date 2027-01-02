#!/usr/bin/env python3
"""
Independent audit of the symbolic (exponent-reduced) constraint rank in
finite_semisimple.py against direct evaluation of [q(x),x]=0 on every
x in F_p^D.  Exact integer arithmetic modulo p.
"""
import sys, itertools
import numpy as np
sys.path.insert(0, 'research/bd45-banning-mathieu')
from finite_semisimple import SemisimpleAlg, rref_mod

def direct_rank(alg):
    p = alg.p; D = alg.D
    pairs = [(a, b) for a in range(D) for b in range(a, D)]
    M = len(pairs) * D
    rows = []
    for x in itertools.product(range(p), repeat=D):
        C = np.zeros((D, D), dtype=np.int64)
        for gamma in range(D):
            for bp in range(D):
                if x[bp]:
                    C[gamma, :] = (C[gamma, :] + x[bp] * (alg.mult[gamma, bp, :] - alg.mult[bp, gamma, :])) % p
        for delta in range(D):
            row = np.zeros(M, dtype=np.int64)
            for pi, (a, b) in enumerate(pairs):
                fac = (x[a] * x[b]) % p
                if fac:
                    nz = np.nonzero(C[:, delta])[0]
                    for gamma in nz:
                        row[pi * D + int(gamma)] = (fac * C[gamma, delta]) % p
            if np.any(row):
                rows.append(row)
    R, piv = rref_mod(np.array(rows, dtype=np.int64), p)
    return R.shape[0], M

for name, p, comps, expected in [
    ("M2(F3)", 3, [(2, 1)], 26),
    ("M2(F3)xF3", 3, [(2, 1), (1, 1)], 40),
    ("M2(F5)", 5, [(2, 1)], 26),
    ("M2(F2)", 2, [(2, 1)], 25),
]:
    alg = SemisimpleAlg(p, comps)
    Cmat, M, pairs = alg.constraint_matrix()
    Rs, _ = rref_mod(Cmat, p)
    rd, Md = direct_rank(alg)
    print(f"{name}: symbolic_rank={Rs.shape[0]}, direct_rank={rd}, vars={M}, expected={expected}")
    assert Rs.shape[0] == rd == expected and M == Md
print("DIRECT_RANK_AUDIT_PASSED")
