#!/usr/bin/env python3
"""Exact symbolic certificates for the BD-54 transpose counterexample.

No floating point, randomness, or finite-field enumeration is used.  All
identities are simplified over Z[a,b,c,d,...]; consequently they remain valid
after reduction to any field, including characteristic 2.
"""

import sympy as sp


def zero_matrix(matrix):
    return all(sp.simplify(entry) == 0 for entry in matrix)


def check_2x2():
    a, b, c, d = sp.symbols("a b c d")
    A = sp.Matrix([[a, b], [c, d]])

    # If b != 0, this P is invertible (det = -b^2) and P*A = A^T*P.
    P_b = sp.Matrix([[d - a, -b], [-b, 0]])
    assert sp.simplify(P_b.det() + b**2) == 0
    assert zero_matrix(P_b * A - A.T * P_b)

    # If b = 0 and c != 0, use this P (det = -c^2).
    P_c = sp.Matrix([[0, c], [c, d - a]])
    assert sp.simplify(P_c.det() + c**2) == 0
    assert zero_matrix(P_c * A - A.T * P_c)

    # If b = c = 0 then A is diagonal, so A^T = A and P = I works.

    E11 = sp.Matrix([[1, 0], [0, 0]])
    E12 = sp.Matrix([[0, 1], [0, 0]])
    E21 = sp.Matrix([[0, 0], [1, 0]])
    E22 = sp.Matrix([[0, 0], [0, 1]])

    # Transpose is not multiplicative: tau(E12*E21) != tau(E12)*tau(E21).
    assert E12 * E21 == E11
    assert E12.T == E21 and E21.T == E12
    assert E11.T != E21 * E12
    assert E21 * E12 == E22

    # The zero-product defect fails even on idempotents.  Here
    # e=E11 and f=E21+E22 satisfy e^2=e, f^2=f, ef=0, fe=E21,
    # while tau(e)*tau(f)=(fe)^T=E12 != 0=tau(ef).
    e = E11
    f = E21 + E22
    assert e * e == e and f * f == f
    assert e * f == sp.zeros(2)
    assert f * e == E21
    assert e.T * f.T - (e * f).T == E12

    # The multiplication defect also fails on a simple zero-product pair.
    x, y = E12, E11
    assert x * y == sp.zeros(2)
    assert x.T * y.T - (x * y).T == E21

    # The local-derivation trilinear identity also fails:
    # xy = yz = 0, but x*tau(y)*z != 0.
    x, y, z = E11, E21, E21
    assert x * y == sp.zeros(2)
    assert y * z == sp.zeros(2)
    assert x * y.T * z == E11

    print("2x2 certificates: OK (P_b, P_c, nonmultiplicativity, idempotent/bilinear/trilinear obstructions)")


def companion_data(degree):
    """Return C, P for f=t^m+sum(a_i*t^i), using the report's construction."""
    t = sp.symbols("t")
    coeffs = sp.symbols(f"a0:{degree}")
    f = t**degree + sum(coeffs[i] * t**i for i in range(degree))

    # Columns are coordinates of t*e_j in the basis 1,t,...,t^(m-1).
    C = sp.zeros(degree)
    for j in range(degree - 1):
        C[j + 1, j] = 1
    for i in range(degree):
        C[i, degree - 1] = -coeffs[i]

    def ell(poly):
        remainder = sp.rem(sp.Poly(sp.expand(poly), t), sp.Poly(f, t)).as_expr()
        return sp.expand(remainder).coeff(t, degree - 1)

    P = sp.Matrix(degree, degree, lambda i, j: ell(t ** (i + j)))
    return t, coeffs, C, P


def check_companions(max_degree=6):
    for degree in range(1, max_degree + 1):
        _, _, C, P = companion_data(degree)
        assert zero_matrix(P - P.T)
        assert zero_matrix(C.T * P - P * C)
        expected_det = (-1) ** (degree * (degree - 1) // 2)
        assert sp.simplify(P.det() - expected_det) == 0
        print(f"companion degree {degree}: symmetry, C^T*P=P*C, det={expected_det}: OK")


if __name__ == "__main__":
    check_2x2()
    check_companions()
    print("All exact symbolic checks passed.")
