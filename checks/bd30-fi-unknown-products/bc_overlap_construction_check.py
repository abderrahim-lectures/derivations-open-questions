#!/usr/bin/env python3
"""Exact checks for the characteristic-free construction on M_n(F).

f(X)=E11 X E11 and g(X)=E11 X E21-E21 X E11.  The script uses
sympy for a symbolic 2x2 identity and independent integer arithmetic for
exhaustive finite-field checks.  No floating point or randomness is used.
"""
from itertools import product
import sympy as sp


def eye_matrix(n, i, j):
    return tuple(tuple(1 if (r, c) == (i, j) else 0 for c in range(n))
                 for r in range(n))


def add(A, B, p):
    return tuple(tuple((A[i][j] + B[i][j]) % p for j in range(len(A)))
                 for i in range(len(A)))


def neg(A, p):
    return tuple(tuple((-A[i][j]) % p for j in range(len(A)))
                 for i in range(len(A)))


def mul(A, B, p):
    n = len(A)
    return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(n)) % p
                       for j in range(n)) for i in range(n))


def maps(X, p):
    n = len(X)
    e = eye_matrix(n, 0, 0)
    a = eye_matrix(n, 1, 0)
    f = mul(mul(e, X, p), e, p)
    g = add(mul(mul(e, X, p), a, p), neg(mul(mul(a, X, p), e, p), p), p)
    return f, g


def finite_check(n, p):
    zero = tuple(tuple(0 for _ in range(n)) for _ in range(n))
    count = 0
    for flat in product(range(p), repeat=n * n):
        X = tuple(tuple(flat[n * i:n * (i + 1)] for i in range(n)))
        f, g = maps(X, p)
        assert mul(mul(f, X, p), g, p) == zero, (n, p, X)
        count += 1
    e = eye_matrix(n, 0, 0)
    a = eye_matrix(n, 1, 0)
    f, g = maps(e, p)
    assert f == e and g == neg(a, p) and f != zero and g != zero
    print(f"M_{n}(F_{p}): {count} matrices checked; f(e)=e, g(e)=-a nonzero")


def symbolic_check():
    x11, x12, x21, x22 = sp.symbols("x11 x12 x21 x22")
    X = sp.Matrix([[x11, x12], [x21, x22]])
    e = sp.Matrix([[1, 0], [0, 0]])
    a = sp.Matrix([[0, 0], [1, 0]])
    f = e * X * e
    g = e * X * a - a * X * e
    assert sp.expand(f * X * g) == sp.zeros(2)
    print("symbolic 2x2 product:", sp.expand(f * X * g))
    print("symbolic f =", f, "; g =", g)


if __name__ == "__main__":
    symbolic_check()
    for n, p in [(2, 2), (2, 3), (2, 5), (2, 7), (3, 2), (3, 3)]:
        finite_check(n, p)
