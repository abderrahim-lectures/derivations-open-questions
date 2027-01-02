"""Exact exploratory utilities for zpd of finite-dimensional Lie algebras.

All arithmetic is exact: Fraction / integers or prime fields.
Two computations:
  * zpd_status_prime(bracket, p): enumerate all pairs over F_p exactly.
  * zpd_status_Q via algebraic span of commuting wedges sampled symbolically?
For exploration we use prime fields only; final certificates use rational/symbolic identities.
"""
import itertools
from fractions import Fraction


def rank_mod(rows, p):
    """rows: list of lists of ints mod p. Gaussian elimination over F_p."""
    rows = [list(r) for r in rows]
    if not rows:
        return 0
    m = len(rows[0])
    rank = 0
    r = 0
    for c in range(m):
        piv = None
        for i in range(r, len(rows)):
            if rows[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][c], p - 2, p)
        rows[r] = [(x * inv) % p for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] % p:
                f = rows[i][c]
                rows[i] = [(rows[i][j] - f * rows[r][j]) % p for j in range(m)]
        r += 1
        rank += 1
        if r == len(rows):
            break
    return rank


def bracket_of(v, w, B):
    """B is list of n lists of n lists (structure constants): [e_i,e_j]=sum_k B[i][j][k]e_k."""
    n = len(v)
    out = [0] * n
    for i in range(n):
        if v[i]:
            for j in range(n):
                if w[j]:
                    c = v[i] * w[j]
                    bij = B[i][j]
                    for k in range(n):
                        if bij[k]:
                            out[k] += c * bij[k]
    return out


def zpd_status_prime(B, p):
    """Return (is_zpd, dimK, dimM, n, dim_derived) over F_p.

    B: n x n x n integer structure constants with B[j][i] = -B[i][j].
    """
    n = len(B)
    # Derived algebra dimension = rank of bracket map on basis pairs
    br = []
    for i in range(n):
        for j in range(i + 1, n):
            br.append([x % p for x in B[i][j]])
    dim_der = rank_mod(br, p)
    dimM = n * (n - 1) // 2 - dim_der

    # coordinates of wedge of v,w in basis e_i ^ e_j (i<j)
    idx = {}
    c = 0
    for i in range(n):
        for j in range(i + 1, n):
            idx[(i, j)] = c
            c += 1
    rows = []
    all_vecs = list(itertools.product(range(p), repeat=n))
    for x in all_vecs:
        for y in all_vecs:
            z = bracket_of(x, y, B)
            if all(t % p == 0 for t in z):
                # wedge x ^ y: coeff e_i^e_j = x_i y_j - x_j y_i
                w = [0] * (n * (n - 1) // 2)
                for i in range(n):
                    for j in range(i + 1, n):
                        w[idx[(i, j)]] = (x[i] * y[j] - x[j] * y[i]) % p
                if any(w):
                    rows.append(w)
    dimK = rank_mod(rows, p)
    return dimK == dimM, dimK, dimM, n, dim_der
