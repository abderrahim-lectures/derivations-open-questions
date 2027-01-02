"""Exact modular linear algebra helpers (no floating point)."""
from __future__ import annotations

def rref_mod(rows, ncols, p):
    """Return (rref_rows, pivots) for list of sparse/dense rows over F_p.
    Rows are dict {col: val} or list length ncols."""
    # convert to dict for sparsity
    mat = []
    for r in rows:
        if isinstance(r, dict):
            d = {int(c): int(v) % p for c, v in r.items() if int(v) % p}
        else:
            d = {j: int(v) % p for j, v in enumerate(r) if int(v) % p}
        mat.append(d)
    pivots = []
    rowpos = 0
    # We need column-wise elimination; use pivot row dicts and eliminate all rows
    # Standard: process rows in order, find first nonzero col; use to eliminate others.
    basis = []  # list of (pivot_col, rowdict normalized)
    # maintain basis sorted by pivot? eliminate against basis
    for d in mat:
        # reduce d by existing basis
        for pc, br in basis:
            coeff = d.get(pc, 0)
            if coeff:
                # d <- d - coeff*br
                for c, v in br.items():
                    nv = (d.get(c, 0) - coeff * v) % p
                    if nv:
                        d[c] = nv
                    elif c in d:
                        del d[c]
        if not d:
            continue
        pc = min(d.keys())
        inv = pow(d[pc], p - 2, p)
        d = {c: (v * inv) % p for c, v in d.items()}
        # eliminate pc from existing basis
        for i, (pc2, br2) in enumerate(basis):
            coeff = br2.get(pc, 0)
            if coeff:
                for c, v in d.items():
                    nv = (br2.get(c, 0) - coeff * v) % p
                    if nv:
                        br2[c] = nv
                    elif c in br2:
                        del br2[c]
        # insert keeping order by pivot
        basis.append((pc, d))
        basis.sort(key=lambda x: x[0])
    return basis

def rank_mod(rows, ncols, p):
    return len(rref_mod(rows, ncols, p))

def nullity_mod(rows, ncols, p):
    return ncols - rank_mod(rows, ncols, p)
