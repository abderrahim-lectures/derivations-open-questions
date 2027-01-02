#!/usr/bin/env python3
"""Exact certificates for N(T_n(F)) <= 4.

All arithmetic is in Z/pZ using Python integers.  No floating point or random
choices are used.  The script exhaustively checks every strictly upper
triangular matrix in the stated finite ranges, and directly checks the stronger
regular-matrix two-summand construction whenever the enumerated matrix is
regular.
"""
from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path


def zero(n):
    return [[0 for _ in range(n)] for _ in range(n)]


def eye(n, p):
    a = zero(n)
    for i in range(n):
        a[i][i] = 1 % p
    return a


def jordan(n):
    a = zero(n)
    for i in range(n - 1):
        a[i][i + 1] = 1
    return a


def add(a, b, p):
    return [[(x + y) % p for x, y in zip(ra, rb)] for ra, rb in zip(a, b)]


def sub(a, b, p):
    return [[(x - y) % p for x, y in zip(ra, rb)] for ra, rb in zip(a, b)]


def neg(a, p):
    return [[(-x) % p for x in row] for row in a]


def mul(a, b, p):
    n = len(a)
    c = zero(n)
    for i in range(n):
        for k in range(n):
            if a[i][k]:
                aik = a[i][k]
                for j in range(n):
                    if b[k][j]:
                        c[i][j] = (c[i][j] + aik * b[k][j]) % p
    return c


def inv(a, p):
    """Gauss-Jordan inverse over the prime field Z/pZ."""
    n = len(a)
    m = [row[:] + erow[:] for row, erow in zip(a, eye(n, p))]
    for col in range(n):
        pivot = next((r for r in range(col, n) if m[r][col] % p), None)
        assert pivot is not None, "singular matrix"
        m[col], m[pivot] = m[pivot], m[col]
        scale = pow(m[col][col] % p, -1, p)
        m[col] = [(x * scale) % p for x in m[col]]
        for r in range(n):
            if r != col and m[r][col] % p:
                scale = m[r][col] % p
                m[r] = [(x - scale * y) % p for x, y in zip(m[r], m[col])]
    return [row[n:] for row in m]


def is_strict_upper(a):
    n = len(a)
    return all(a[i][j] == 0 for i in range(n) for j in range(n) if i >= j)


def is_square_zero(a, p):
    return mul(a, a, p) == zero(len(a))


def first_superdiagonal(a):
    n = len(a)
    b = zero(n)
    for i in range(n - 1):
        b[i][i + 1] = a[i][i + 1]
    return b


def is_regular(a):
    return all(a[i][i + 1] != 0 for i in range(len(a) - 1))


def intertwiner(r, p):
    """Upper invertible X with R X = X J_n, from the report recurrence."""
    n = len(r)
    x = zero(n)
    x[0][0] = 1
    # x[0][j] = 0 for j > 0, as required by the chosen free values.
    for j in range(1, n):
        for i in range(j - 1, -1, -1):
            tail = sum(r[i][k] * x[k][j] for k in range(i + 2, j + 1)) % p
            x[i + 1][j] = ((x[i][j - 1] - tail) *
                           pow(r[i][i + 1] % p, -1, p)) % p
    return x


def decompose_regular(r, p):
    """Return two strict upper square-zero matrices summing to regular R."""
    assert is_regular(r)
    n = len(r)
    j = jordan(n)
    x = intertwiner(r, p)
    xi = inv(x, p)
    assert mul(x, xi, p) == eye(n, p)
    assert mul(r, x, p) == mul(x, j, p)
    s0, t0 = zero(n), zero(n)
    for i in range(n - 1):
        if i % 2 == 0:
            s0[i][i + 1] = 1
        else:
            t0[i][i + 1] = 1
    s = mul(mul(x, s0, p), xi, p)
    t = mul(mul(x, t0, p), xi, p)
    return s, t


def decompose_four(a, p):
    """Return four strict upper square-zero matrices with sum A."""
    n = len(a)
    j = jordan(n)
    b = first_superdiagonal(a)
    r = add(sub(a, b, p), j, p)
    assert all(r[i][i + 1] == 1 % p for i in range(n - 1))
    s, t = decompose_regular(r, p)
    d = sub(b, j, p)
    u, v = zero(n), zero(n)
    for i in range(n - 1):
        if i % 2 == 0:
            u[i][i + 1] = d[i][i + 1]
        else:
            v[i][i + 1] = d[i][i + 1]
    return s, t, u, v


def check_regular(r, p):
    s, t = decompose_regular(r, p)
    assert is_strict_upper(s) and is_strict_upper(t)
    assert is_square_zero(s, p) and is_square_zero(t, p)
    assert add(s, t, p) == r


def check_four(a, p):
    summands = decompose_four(a, p)
    assert len(summands) == 4
    assert all(is_strict_upper(s) for s in summands)
    assert all(is_square_zero(s, p) for s in summands)
    total = zero(len(a))
    for s in summands:
        total = add(total, s, p)
    assert total == a


def matrices(n, p):
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    for values in itertools.product(range(p), repeat=len(pairs)):
        a = zero(n)
        for (i, j), value in zip(pairs, values):
            a[i][j] = value
        yield a


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=Path("exact-certificates.json"))
    args = parser.parse_args()
    records = []
    # Every matrix in J_n(F_p) in these ranges, not a sample.
    for p, max_n in ((2, 6), (3, 5)):
        for n in range(1, max_n + 1):
            count = 0
            regular_count = 0
            for a in matrices(n, p):
                check_four(a, p)
                count += 1
                if is_regular(a):
                    check_regular(a, p)
                    regular_count += 1
            expected = p ** (n * (n - 1) // 2)
            assert count == expected
            records.append({
                "prime": p,
                "n": n,
                "matrices_exhaustively_checked": count,
                "regular_matrices_two_summands_checked": regular_count,
                "four_summand_identities_passed": True,
            })
            print(f"F_{p}, n={n}: {count} matrices; four-summand certificates PASS; "
                  f"{regular_count} regular two-summand certificates PASS")
    result = {
        "arithmetic": "exact Python integers modulo the stated prime",
        "selection": "exhaustive; no random or floating-point checks",
        "records": records,
        "all_checks_passed": True,
    }
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print("ALL FINITE CERTIFICATES PASSED")


if __name__ == "__main__":
    main()
