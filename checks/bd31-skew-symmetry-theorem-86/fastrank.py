import numpy as np

def rref_mod_p_rows(rows, ncols, p):
    A = np.array(rows, dtype=np.int64) % p
    nrows = A.shape[0]
    rank = 0
    pivots = []
    for col in range(ncols):
        nz = np.nonzero(A[rank:, col])[0]
        if len(nz) == 0:
            continue
        piv = rank + int(nz[0])
        if piv != rank:
            tmp = A[rank].copy(); A[rank] = A[piv]; A[piv] = tmp
        inv = pow(int(A[rank, col]), -1, p)
        if inv != 1:
            A[rank] = (A[rank] * inv) % p
        pivot_row = A[rank].copy()
        mask = A[:, col] != 0
        mask[rank] = False
        if np.any(mask):
            fac = A[mask, col].copy()
            A[mask] = (A[mask] - np.outer(fac, pivot_row)) % p
        pivots.append(col)
        rank += 1
        if rank == nrows:
            break
    return rank, pivots, A

def nullspace_mod_p(rows, ncols, p):
    rank, pivots, A = rref_mod_p_rows(rows, ncols, p)
    free = [c for c in range(ncols) if c not in pivots]
    basis = []
    for fc in free:
        v = np.zeros(ncols, dtype=np.int64)
        v[fc] = 1
        for r, pc in enumerate(pivots):
            v[pc] = (-A[r, fc]) % p
        basis.append(v)
    return basis
