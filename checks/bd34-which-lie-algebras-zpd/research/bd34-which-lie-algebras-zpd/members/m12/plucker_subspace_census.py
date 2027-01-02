#!/usr/bin/env python3
"""Exhaustive Pluecker-subspace census over prime fields.

Every two-dimensional row space R in F_p^6 is generated exactly once in RREF.
For K=R^perp (dimension four), a vector of K is decomposable in Lambda^2 F_p^4
exactly when its Pluecker coordinate q=af-be+cd vanishes.  The script checks
whether those isotropic vectors span K.  This is equivalent to the zpd test
for every rank-two B:Lambda^2 F_p^4->F_p^2 with kernel K.
"""
from itertools import product
import json
from zpd_exact import nullspace, rank


def row_spaces_2(n, p):
    for i in range(n - 1):
        for j in range(i + 1, n):
            row1_free = list(range(i + 1, j)) + list(range(j + 1, n))
            row2_free = list(range(j + 1, n))
            positions = [(0, c) for c in row1_free] + [(1, c) for c in row2_free]
            for values in product(range(p), repeat=len(positions)):
                rows = [[0] * n for _ in range(2)]
                rows[0][i] = 1
                rows[1][j] = 1
                for (r, c), value in zip(positions, values):
                    rows[r][c] = value
                yield rows, (i, j)


def pluecker(v, p):
    a, b, c, d, e, f = v
    return (a * f - b * e + c * d) % p


def census(p):
    counts = {}
    total = 0
    failure = None
    for rows, pivots in row_spaces_2(6, p):
        total += 1
        kernel = nullspace(rows, 6, p)
        assert len(kernel) == 4
        isotropic = []
        for coefficients in product(range(p), repeat=4):
            v = [sum(coefficients[j] * kernel[j][i] for j in range(4)) % p
                 for i in range(6)]
            if pluecker(v, p) == 0:
                isotropic.append(v)
        dimension = rank(isotropic, 6, p)
        counts[dimension] = counts.get(dimension, 0) + 1
        if dimension != 4 and failure is None:
            failure = {"row_space": rows, "pivots": pivots,
                       "kernel_basis": kernel, "isotropic_span_rank": dimension,
                       "isotropic_vectors": isotropic}
    expected = 1
    # Gaussian binomial [6 choose 2]_p, computed exactly.
    expected = ((p**6 - 1) * (p**5 - 1)) // ((p**2 - 1) * (p - 1))
    assert total == expected, (total, expected)
    return {"p": p, "subspaces": total, "isotropic_span_rank_counts": counts,
            "first_failure": failure}


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("p", type=int)
    args = parser.parse_args()
    result = census(args.p)
    print(json.dumps(result, indent=2))
    with open(f"plucker-subspaces-p{args.p}.json", "w") as handle:
        json.dump(result, handle, indent=2)
