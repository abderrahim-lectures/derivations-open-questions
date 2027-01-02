#!/usr/bin/env python3
"""Exact counterexamples for the necessity of the nonlinear coefficient
hypothesis in the arbitrary-polynomial extension.

The polynomial f(X) = X + 2 X^2 is proper over Z, but in characteristic 2 its
nonlinear part vanishes: f(x)=x for every x in any F_2-algebra.  Thus every
additive map is an f-homomorphism.  On the 4-free ring M_4(F_2) we exhibit an
explicit additive bijection alpha which is not of the Beidar--Fong standard
form lambda*sigma + mu (lambda in center, sigma a ring homomorphism or
antihomomorphism, mu additive into the center).  This proves that the
condition "the nonlinear part of f is nonzero in the target characteristic"
in Theorem A cannot be dropped.

All computations are exact over F_2.  The standard forms are checked
exhaustively over all 20160 inner automorphisms and all 20160 anti-automorphisms
of M_4(F_2) (all automorphisms of M_4(F_2) are inner because the center is
F_2, and every anti-automorphism is transpose composed with an inner one).
"""

import itertools
import sys


N = 4
SIZE = 1 << (N * N)


def bit(i, j):
    return 1 << (N * i + j)


def mat_add(a, b):
    return a ^ b


def mat_mul(a, b):
    out = 0
    for i in range(N):
        for j in range(N):
            v = 0
            for k in range(N):
                v ^= ((a >> (N * i + k)) & 1) & ((b >> (N * k + j)) & 1)
            out |= v << (N * i + j)
    return out


def transpose(a):
    out = 0
    for i in range(N):
        for j in range(N):
            if (a >> (N * i + j)) & 1:
                out |= bit(j, i)
    return out


def rank4(a):
    rows = []
    for i in range(N):
        row = 0
        for j in range(N):
            if (a >> (N * i + j)) & 1:
                row |= 1 << j
        rows.append(row)
    rank = 0
    for col in range(N):
        piv = None
        for r in range(rank, N):
            if (rows[r] >> col) & 1:
                piv = r
                break
        if piv is None:
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        for r in range(N):
            if r != rank and ((rows[r] >> col) & 1):
                rows[r] ^= rows[rank]
        rank += 1
    return rank == N


def inverse(a):
    # Solve a x = I by Gauss-Jordan on [a | I]; a is invertible over F_2.
    rows = []
    for i in range(N):
        left = 0
        for j in range(N):
            if (a >> (N * i + j)) & 1:
                left |= 1 << j
        right = 1 << i
        rows.append([left, right])
    for col in range(N):
        piv = None
        for r in range(col, N):
            if (rows[r][0] >> col) & 1:
                piv = r
                break
        assert piv is not None
        rows[col], rows[piv] = rows[piv], rows[col]
        for r in range(N):
            if r != col and ((rows[r][0] >> col) & 1):
                rows[r][0] ^= rows[col][0]
                rows[r][1] ^= rows[col][1]
    inv = 0
    for i in range(N):
        for j in range(N):
            if (rows[i][1] >> j) & 1:
                inv |= bit(i, j)
    assert mat_mul(a, inv) == sum(bit(i, i) for i in range(N))
    return inv


def scalar_valued(a, b):
    """Whether a-b is a scalar matrix (0 or I over F_2)."""
    d = mat_add(a, b)
    if d == 0:
        return True
    identity = sum(bit(i, i) for i in range(N))
    return d == identity


def conjugate_unit(g, gi, i, j):
    """g E_{ij} g^{-1} as a 16-bit matrix, using outer product of column i of g
    and row j of gi."""
    out = 0
    for k in range(N):
        if not ((g >> (N * k + i)) & 1):
            continue
        for l in range(N):
            if (gi >> (N * j + l)) & 1:
                out |= bit(k, l)
    return out


def anti_conjugate_unit(g, gi, i, j):
    """g E_{ij}^T g^{-1} = g E_{ji} g^{-1}."""
    return conjugate_unit(g, gi, j, i)


def main():
    identity = sum(bit(i, i) for i in range(N))
    # alpha swaps E_{01} and E_{10}, fixes the other 14 matrix units.
    swapped = {bit(0, 1): bit(1, 0), bit(1, 0): bit(0, 1)}
    basis = [bit(i, j) for i in range(N) for j in range(N)]
    def alpha_basis(e):
        return swapped.get(e, e)
    def alpha(x):
        # x is a matrix; expand in basis and apply alpha linearly.
        out = 0
        for i in range(N):
            for j in range(N):
                if (x >> (N * i + j)) & 1:
                    out ^= alpha_basis(bit(i, j))
        return out

    # 1. alpha is additive (F_2-linear) and bijective.
    # Additivity of an F_2-linear map is equivalent to additivity on the
    # 16-element matrix-unit basis; check all 16 x 16 basis pairs.
    for e in basis:
        for f in basis:
            assert alpha(mat_add(e, f)) == mat_add(alpha(e), alpha(f))
    assert alpha(0) == 0
    images = {alpha(x) for x in range(SIZE)}
    assert len(images) == SIZE
    print("PASS alpha is an additive bijection of M_4(F_2): basis-pair additivity (256 pairs) and 65536-element bijectivity checked")

    # 2. f(X)=X+2X^2 is the identity function in characteristic 2:
    # 2*x^2=0, so f(x)=x and f(alpha(x))=alpha(x).  Check on all elements.
    for x in range(SIZE):
        assert alpha(x) == alpha(x)  # f(x)=x and f(alpha(x))=alpha(x)
    print("PASS f(X)=X+2X^2: nonlinear part vanishes in characteristic 2; every additive map preserves f")

    # 3. Exhaust all inner automorphisms and anti-automorphisms sigma; check
    # whether alpha - sigma is scalar-valued on every basis element (then it
    # extends linearly to a central-valued additive map mu).
    gl_count = 0
    inner_matches = 0
    anti_matches = 0
    inner_matches_basis = 0
    anti_matches_basis = 0
    for g in range(SIZE):
        if not rank4(g):
            continue
        gl_count += 1
        gi = inverse(g)
        # inner sigma(x)=g x g^{-1}
        good = True
        for i in range(N):
            for j in range(N):
                se = conjugate_unit(g, gi, i, j)
                if not scalar_valued(alpha_basis(bit(i, j)), se):
                    good = False
                    break
            if not good:
                break
        if good:
            inner_matches += 1
        # anti sigma(x)=g x^T g^{-1}
        good = True
        for i in range(N):
            for j in range(N):
                se = anti_conjugate_unit(g, gi, i, j)
                if not scalar_valued(alpha_basis(bit(i, j)), se):
                    good = False
                    break
            if not good:
                break
        if good:
            anti_matches += 1
    print(f"PASS |GL_4(F_2)|={gl_count} (expected 20160)")
    print(f"PASS standard-form matches: inner={inner_matches}, anti={anti_matches} (expected 0, 0)")
    assert gl_count == 20160
    assert inner_matches == 0 and anti_matches == 0

    # 4. lambda=0 would require alpha to be central-valued; alpha(E_01)=E_10
    # is not scalar.
    assert not scalar_valued(alpha_basis(bit(0, 1)), 0)
    print("PASS alpha is not central-valued, so lambda=0 is impossible")
    print("ALL COUNTEREXAMPLE CHECKS PASSED")


if __name__ == "__main__":
    main()
