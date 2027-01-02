"""Exact census of 2-dimensional b_1-modules over F_2 and F_3.

A module is a pair (H,E) of 2x2 matrices over F_p with [H,E]=E.
Uses the pencil criterion of Theorem 3.1 (direction d4) over F_p.
No floating point, no randomized steps.
"""
from itertools import product


def rank_mod(rows, p):
    rows = [list(r) for r in rows]
    if not rows:
        return 0
    n = len(rows)
    m = len(rows[0])
    r = 0
    for c in range(m):
        piv = None
        for i in range(r, n):
            if rows[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][c], p - 2, p)
        rows[r] = [(x * inv) % p for x in rows[r]]
        for i in range(n):
            if i != r and rows[i][c] % p:
                f = rows[i][c]
                rows[i] = [(rows[i][j] - f * rows[r][j]) % p for j in range(m)]
        r += 1
        if r == n:
            break
    return r


def nullspace_mod(rows, m, p):
    A = [[x % p for x in row] for row in rows]
    pivots = []
    r = 0
    for c in range(m):
        piv = None
        for i in range(r, len(A)):
            if A[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], p - 2, p)
        A[r] = [(x * inv) % p for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] % p:
                f = A[i][c]
                A[i] = [(A[i][j] - f * A[r][j]) % p for j in range(m)]
        pivots.append(c)
        r += 1
        if r == len(A):
            break
    free = [c for c in range(m) if c not in pivots]
    basis = []
    for f in free:
        v = [0] * m
        v[f] = 1
        for i, pc in enumerate(pivots):
            v[pc] = (-A[i][f]) % p
        basis.append(v)
    return basis


def matmul2(A, B, p):
    a, b, c, d = A
    e, f, g, h = B
    return ((a * e + b * g) % p, (a * f + b * h) % p,
            (c * e + d * g) % p, (c * f + d * h) % p)


def is_rep(H, E, p):
    HE = matmul2(H, E, p)
    EH = matmul2(E, H, p)
    return all((HE[i] - EH[i] - E[i]) % p == 0 for i in range(4))


def criterion_2d(H, E, p):
    # K = ker [H | E]
    rows = [[H[0], H[1], E[0], E[1]],
            [H[2], H[3], E[2], E[3]]]
    K = nullspace_mod(rows, 4, p)
    U = []
    for alpha, beta in product(range(p), repeat=2):
        if alpha == 0 and beta == 0:
            continue
        M = [(alpha * H[i] + beta * E[i]) % p for i in range(4)]
        for z in nullspace_mod([[M[0], M[1]], [M[2], M[3]]], 2, p):
            vec = [(alpha * z[0]) % p, (alpha * z[1]) % p,
                   (beta * z[0]) % p, (beta * z[1]) % p]
            if any(vec):
                U.append(vec)
    return rank_mod(U, p) == rank_mod(K, p)


def census(p):
    mats = [tuple(x) for x in product(range(p), repeat=4)]
    reps = [(H, E) for H in mats for E in mats if is_rep(H, E, p)]
    zpd = sum(1 for H, E in reps if criterion_2d(H, E, p))
    return len(reps), zpd, len(reps) - zpd


if __name__ == "__main__":
    for p in (2, 3):
        total, zpd, non = census(p)
        print(f"F_{p}: representation pairs={total}, zpd={zpd}, non-zpd={non}")
