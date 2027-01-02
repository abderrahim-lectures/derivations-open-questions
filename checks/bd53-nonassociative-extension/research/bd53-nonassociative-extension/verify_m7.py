#!/usr/bin/env python3
"""Exact finite sanity checks for BD-53 direction d10.

No floating point and no randomness.  These checks do not prove the
infinite-dimensional statements; see proof.md for those proofs.
"""
from itertools import product
import sympy as sp


def comm(a, b):
    return a * b - b * a


def units(n):
    for i, j in product(range(n), repeat=2):
        e = sp.zeros(n)
        e[i, j] = 1
        yield (i, j), e


def right_shift(n):
    u = sp.zeros(n)
    for i in range(n - 1):
        u[i + 1, i] = 1
    return u


def check_shift_formulas(n):
    u = right_shift(n)
    us = list(units(n))

    def star(x, y):
        return x * y + sp.Rational(1, 2) * (u - sp.eye(n)) * comm(x, y)

    for (ix, x), (iy, y) in product(us, repeat=2):
        assert star(x, y) - star(y, x) == u * comm(x, y)
    for _, x in us:
        assert star(x, x) == x * x
        assert star(star(x, x), x) == star(x, star(x, x))

    # This particular shifted bracket is NOT being certified as Jacobi.
    # A deterministic counterexample in the infinite model is already visible
    # in the three-dimensional truncation.
    if n == 3:
        d = dict(units(n))

        def b(x, y):
            return u * comm(x, y)

        x, y, z = d[0, 0], d[0, 1], d[0, 2]
        j = b(b(x, y), z) + b(b(z, x), y) + b(b(y, z), x)
        expected = sp.zeros(3)
        expected[1, 2] = 1
        assert j == expected


def check_central_formulas(n):
    # omega(X)=X_{00}, the finite truncation of the vector state in Theorem 5.
    us = list(units(n))

    def t(x):
        return x - x[0, 0] * sp.eye(n)

    def star(x, y):
        return x * y - sp.Rational(1, 2) * comm(x, y)[0, 0] * sp.eye(n)

    def b(x, y):
        return t(comm(x, y))

    for (ix, x), (iy, y) in product(us, repeat=2):
        assert star(x, y) - star(y, x) == b(x, y)
    for _, x in us:
        assert star(x, x) == x * x
        assert star(star(x, x), x) == star(x, star(x, x))
    for (ix, x), (iy, y), (iz, z) in product(us, repeat=3):
        assert b(b(x, y), z) + b(b(z, x), y) + b(b(y, z), x) == sp.zeros(n)
    assert t(sp.eye(n)) == sp.zeros(n)


def check_recurrence(n):
    # Deterministic finite-support case of [s,f]=g from Section 3.
    # Rows/columns are 1-based in the formula, 0-based in the program.
    g = sp.zeros(n)
    for i, j in product(range(n), repeat=2):
        g[i, j] = ((2 * i + 3 * j) % 5) - 2
    # f has one extra row so that the backward shift can be evaluated on all
    # rows of g.  Extra columns are harmless and are set to zero.
    f = sp.zeros(n + 1, n)
    for i1 in range(1, n + 2):       # i1=i+1, in 1,...,n+1
        for j1 in range(1, n + 1):   # j1=j+1, in 1,...,n
            upper = min(i1 - 2, j1 - 1)
            for r in range(upper + 1):
                gi = i1 - 1 - r       # 1-based row of g
                gj = j1 - r           # 1-based column of g
                if 1 <= gi <= n and 1 <= gj <= n:
                    f[i1 - 1, j1 - 1] += g[gi - 1, gj - 1]
    s = sp.zeros(n + 1, n + 1)
    for i in range(n):
        s[i, i + 1] = 1
    # Embed f and compare the first n rows/columns of sf-fs.
    ff = sp.zeros(n + 1)
    ff[:n + 1, :n] = f
    lhs = s * ff - ff * s
    assert lhs[:n, :n] == g


def main():
    check_recurrence(4)
    for n in (2, 3):
        check_shift_formulas(n)
        check_central_formulas(n)
    print("ALL D10 EXACT CHECKS PASSED")
    print("covered: recurrence at n=4; shift and central matrix-unit formulas at n=2,3")
    print("infinite-dimensional claims: proved in proof.md, not asserted by finite enumeration")


if __name__ == "__main__":
    main()
