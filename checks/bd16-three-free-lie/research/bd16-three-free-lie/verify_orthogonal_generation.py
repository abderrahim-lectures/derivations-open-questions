#!/usr/bin/env python3
"""Exact integer sanity checks for the formulas in proof.md.

These checks do not decide d-freeness and do not replace the arbitrary-n proofs.
No floating point, randomness, or external packages are used.
"""

from itertools import combinations


def zeros(n):
    return [[0 for _ in range(n)] for _ in range(n)]


def eye(n):
    a = zeros(n)
    for i in range(n):
        a[i][i] = 1
    return a


def unit(n, i, j):
    a = zeros(n)
    a[i][j] = 1
    return a


def skew_unit(n, i, j):
    assert i != j
    a = unit(n, i, j)
    b = unit(n, j, i)
    return [[a[r][c] - b[r][c] for c in range(n)] for r in range(n)]


def add(a, b):
    return [[x + y for x, y in zip(ra, rb)] for ra, rb in zip(a, b)]


def neg(a):
    return [[-x for x in row] for row in a]


def sub(a, b):
    return add(a, neg(b))


def mul(a, b):
    n = len(a)
    m = len(b[0])
    inner = len(b)
    out = [[0 for _ in range(m)] for _ in range(n)]
    for i in range(n):
        for k in range(inner):
            aik = a[i][k]
            if aik:
                for j in range(m):
                    out[i][j] += aik * b[k][j]
    return out


def transpose(a):
    return [list(row) for row in zip(*a)]


def comm(a, b):
    return sub(mul(a, b), mul(b, a))


def block_diag(a, b):
    na, nb = len(a), len(b)
    out = zeros(na + nb)
    for i in range(na):
        for j in range(na):
            out[i][j] = a[i][j]
    for i in range(nb):
        for j in range(nb):
            out[na + i][na + j] = b[i][j]
    return out


def main():
    identity_checks = 0
    diagonal_checks = 0
    commutator_checks = 0
    centrality_checks = 0
    properness_checks = 0

    for n in range(3, 11):
        # S_ij S_jk = E_ik for pairwise distinct i,j,k, including all signs.
        for i in range(n):
            for j in range(n):
                if j == i:
                    continue
                for k in range(n):
                    if k == i or k == j:
                        continue
                    lhs = mul(skew_unit(n, i, j), skew_unit(n, j, k))
                    rhs = unit(n, i, k)
                    assert lhs == rhs, (n, i, j, k, lhs, rhs)
                    identity_checks += 1

        # E_ii = E_ij E_ji.
        for i in range(n):
            for j in range(n):
                if i == j:
                    continue
                assert mul(unit(n, i, j), unit(n, j, i)) == unit(n, i, i)
                diagonal_checks += 1

        basis = [skew_unit(n, i, j) for i, j in combinations(range(n), 2)]
        identity = eye(n)

        # The commutator of two skew-symmetric basis elements is skew-symmetric.
        for a in basis:
            for b in basis:
                c = comm(a, b)
                assert transpose(c) == neg(c), (n, a, b, c)
                commutator_checks += 1

        # I_n is central and, over integers (hence in char != 2), is not skew.
        for a in basis:
            assert comm(identity, a) == zeros(n)
            centrality_checks += 1
        assert transpose(identity) == identity
        assert transpose(identity) != neg(identity)
        assert len(basis) + 1 < n * n
        properness_checks += 1

    # Central-idempotent formulas on explicit block products.
    idempotent_checks = 0
    for n, m in [(3, 2), (4, 3), (1, 2), (7, 2)]:
        z = zeros(n)
        e = block_diag(z, eye(m))  # (0,I_m), the projection to the second factor.
        assert mul(e, e) == e
        for i in range(n):
            for j in range(n):
                x = block_diag(unit(n, i, j), zeros(m))
                assert comm(e, x) == zeros(n + m)
                idempotent_checks += 1
        for i in range(m):
            for j in range(m):
                x = block_diag(zeros(n), unit(m, i, j))
                assert comm(e, x) == zeros(n + m)
                assert mul(e, x) == x
                idempotent_checks += 1

    print("Exact integer formula checks (no freeness decision):")
    print(f"  S_ij S_jk = E_ik: {identity_checks} checks, n=3..10")
    print(f"  E_ii = E_ij E_ji: {diagonal_checks} checks, n=3..10")
    print(f"  skew basis commutators: {commutator_checks} checks")
    print(f"  centrality of I_n: {centrality_checks} checks")
    print(f"  properness/dimension formulas: {properness_checks} checks")
    print(f"  block central-idempotent formulas: {idempotent_checks} checks")
    print("ALL EXACT FORMULA CHECKS PASSED")


if __name__ == "__main__":
    main()
