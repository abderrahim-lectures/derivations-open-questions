#!/usr/bin/env python3
"""
n=4 parameter-kernel check using numpy for deterministic exact modular row
reduction over F_p (p=3,5).  Exact integer arithmetic mod p, no randomness.
"""
import numpy as np
from param_kernel import evaluate_family

def rank_left_nullity_np(maps, p):
    A = np.array(maps, dtype=np.int64) % p
    m, D = A.shape
    rank = 0
    for col in range(D):
        if rank == m:
            break
        nz = np.nonzero(A[rank:, col])[0]
        if nz.size == 0:
            continue
        piv = rank + int(nz[0])
        if piv != rank:
            tmp = A[rank].copy(); A[rank] = A[piv]; A[piv] = tmp
        inv = pow(int(A[rank, col]), p - 2, p)
        A[rank] = (A[rank] * inv) % p
        colv = A[:, col].copy()
        colv[rank] = 0
        idx = np.nonzero(colv)[0]
        if idx.size:
            A[idx] = (A[idx] - colv[idx, None] * A[rank][None, :]) % p
        rank += 1
    return rank, m - rank

if __name__ == "__main__":
    n = 4
    for p in (2, 3, 5):
        for fam in ("K_sym", "T917", "C920", "T916"):
            maps, names = evaluate_family(n, p, fam)
            rank, null = rank_left_nullity_np(maps, p)
            print(f"n={n} p={p} {fam}: #params={len(maps)} rank={rank} nullity={null}", flush=True)
