#!/usr/bin/env python3
"""Exact linear-algebra certificates for the BD-24 center/supercenter notes.

All computations use SymPy domain matrices over QQ, GF(2), QQ<sqrt(2)>,
and the rational function field GF(2)(u). No floating point, randomization,
or numerical rank estimation is used.
Run from this directory with: python3 verify.py
"""

from pathlib import Path
import sympy as sp
from sympy.polys.domains import QQ, GF
from sympy.polys.matrices import DomainMatrix

OUT = Path(__file__).resolve().parent / "verification-output.txt"
LINES = []


def emit(text=""):
    print(text)
    LINES.append(str(text))


def dm(rows, ncols, domain):
    return DomainMatrix.from_list_sympy(len(rows), ncols, rows).convert_to(domain)


def nullspace(rows, ncols, domain):
    if not rows:
        return [[domain.one if i == j else domain.zero for i in range(ncols)]
                for j in range(ncols)]
    ns = dm(rows, ncols, domain).nullspace().to_list()
    return [[domain.to_sympy(x) for x in row] for row in ns]


def rank(rows, ncols, domain):
    return dm(rows, ncols, domain).rank()


def products(n, nonzero):
    """Return mul[i][j][k], the coordinate of e_i e_j along e_k."""
    mul = [[[0 for _ in range(n)] for _ in range(n)] for _ in range(n)]
    for (i, j), vector in nonzero.items():
        assert len(vector) == n
        mul[i][j] = list(vector)
    return mul


def identity_products(n, zero_square=None):
    """Products for a basis whose first vector is the identity."""
    p = {}
    for j in range(n):
        p[0, j] = [1 if k == j else 0 for k in range(n)]
        p[j, 0] = [1 if k == j else 0 for k in range(n)]
    if zero_square:
        for i in zero_square:
            p[i, i] = [0] * n
    return p


def bracket_rows(parity, mul, superbracket):
    """Rows of the linear map z -> [z,e_j] for all basis vectors e_j."""
    n = len(parity)
    rows = []
    for j in range(n):
        for k in range(n):
            row = []
            for r in range(n):
                sign = (-1) ** (parity[r] * parity[j]) if superbracket else 1
                row.append(mul[r][j][k] - sign * mul[j][r][k])
            rows.append(row)
    return rows


def bracket(x, y, parity, mul):
    """Bilinear (super)bracket of two coordinate vectors."""
    n = len(parity)
    out = [0] * n
    for r in range(n):
        for j in range(n):
            sign = (-1) ** (parity[r] * parity[j])
            for k in range(n):
                out[k] += x[r] * y[j] * (
                    mul[r][j][k] - sign * mul[j][r][k]
                )
    return [sp.expand(v) for v in out]


def check_space(label, rows, expected, n, domain):
    actual = nullspace(rows, n, domain)
    # Each expected vector must be in the computed kernel, and the expected
    # vectors must be independent. Equality of dimensions then proves equality.
    for v in expected:
        assert len(v) == n
        for row in rows:
            value = sum((domain.convert(a) * domain.convert(b)
                         for a, b in zip(row, v)), domain.zero)
            assert sp.simplify(domain.to_sympy(value)) == 0, (label, row, v)
    assert rank(expected, n, domain) == len(expected), label
    assert len(actual) == len(expected), (label, actual, expected)
    printable = [[sp.simplify(x) for x in v] for v in actual]
    emit(f"{label}: dimension {len(actual)}; nullspace basis {printable}")
    return actual


def clifford(domain):
    # A = F[t]/(t^2-2), with |1|=0 and |t|=1.
    p = identity_products(2)
    p[1, 1] = [2, 0]
    mul = products(2, p)
    return ["1", "t"], [0, 1], mul


def exterior_two(domain):
    # Basis 1,x,y,xy; x^2=y^2=0 and xy=-yx.
    p = identity_products(4, zero_square=[1, 2, 3])
    p[1, 2] = [0, 0, 0, 1]
    p[2, 1] = [0, 0, 0, -1]
    for i, j in [(1, 3), (3, 1), (2, 3), (3, 2)]:
        p[i, j] = [0, 0, 0, 0]
    mul = products(4, p)
    return ["1", "x", "y", "xy"], [0, 1, 1, 0], mul


def matrix_11(domain):
    # Basis e11,e22,e12,e21; even diagonal, odd off-diagonal.
    pairs = [(0, 0), (1, 1), (0, 1), (1, 0)]
    p = {}
    for i, (a, b) in enumerate(pairs):
        for j, (c, d) in enumerate(pairs):
            if b == c:
                target = pairs.index((a, d))
                p[i, j] = [1 if k == target else 0 for k in range(4)]
    mul = products(4, p)
    return ["e11", "e22", "e12", "e21"], [0, 0, 1, 1], mul


def diagonal(domain):
    p = {(0, 0): [1, 0], (1, 1): [0, 1], (0, 1): [0, 0], (1, 0): [0, 0]}
    mul = products(2, p)
    return ["d1", "d2"], [0, 0], mul


def dual_numbers_f2(domain):
    p = identity_products(2, zero_square=[1])
    mul = products(2, p)
    return ["1", "t"], [0, 1], mul


def purely_inseparable_f2(domain, u):
    # K=F[t]/(t^2-u), where F=GF(2)(u). This is GF(2)(t), with u=t^2.
    p = identity_products(2)
    p[1, 1] = [u, 0]
    mul = products(2, p)
    return ["1", "t"], [0, 1], mul


def main():
    emit("Exact BD-24 certificates")
    emit("Domains: QQ, GF(2), QQ<sqrt(2)>, GF(2)(u); all ranks/nullspaces are exact.")

    # Clifford field over Q and its scalar extension to K=Q(sqrt(2)).
    for domain, label in [(QQ, "Q"), (QQ.algebraic_field(sp.sqrt(2)), "Q(sqrt2)")]:
        names, parity, mul = clifford(domain)
        ordinary = bracket_rows(parity, mul, False)
        super_rows = bracket_rows(parity, mul, True)
        check_space(f"Clifford over {label}: ordinary center", ordinary,
                    [[1, 0], [0, 1]], 2, domain)
        check_space(f"Clifford over {label}: supercenter", super_rows,
                    [[1, 0]], 2, domain)
        if domain == QQ:
            trivial_rows = bracket_rows([0, 0], mul, True)
            check_space("Same Clifford algebra with trivial grading: supercenter",
                        trivial_rows, [[1, 0], [0, 1]], 2, domain)

            # Symbolic classification of linear k-supercommuting maps.
            a, b, c, d = sp.symbols("a b c d")
            x = [a, b]
            y = [c, d]
            general = bracket(x, y, parity, mul)
            assert general == [4 * b * d, 0], general
            emit("Clifford superbracket [a+bt,c+dt]_s = " + str(general))

            u0, u1, v0, v1 = sp.symbols("u0 u1 v0 v1")
            # f(1)=u0+v0*t and f(t)=u1+v1*t.
            fx = [a * u0 + b * u1, a * v0 + b * v1]
            first = bracket(fx, x, parity, mul)
            second = bracket(first, x, parity, mul)
            emit("For f(x), first iterated bracket = " + str(first))
            emit("For f(x), second iterated bracket = " + str(second))
            assert first == [sp.expand(4 * b * (a * v0 + b * v1)), 0]
            assert second == [0, 0]
            poly = sp.Poly(first[0], a, b)
            assert poly.coeff_monomial(a * b) == 4 * v0
            assert poly.coeff_monomial(b**2) == 4 * v1
            emit("k=1 forces v0=v1=0; hence f(x)=(a*u0+b*u1)*1 lies in the supercenter.")
            emit("k=2 imposes no condition on u0,u1,v0,v1; every linear f is 2-supercommuting.")
            identity_first = [4 * b**2, 0]
            assert bracket(identity_first, x, parity, mul) == [0, 0]
            emit("Identity map certificate: first bracket [4*b^2,0], second bracket [0,0], but t is not supercentral.")

    names, parity, mul = exterior_two(QQ)
    check_space("Exterior algebra on two odd generators: ordinary center",
                bracket_rows(parity, mul, False),
                [[1, 0, 0, 0], [0, 0, 0, 1]], 4, QQ)
    check_space("Exterior algebra on two odd generators: supercenter",
                bracket_rows(parity, mul, True),
                [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]],
                4, QQ)

    names, parity, mul = matrix_11(QQ)
    check_space("M_2(Q), diagonal/off-diagonal grading: ordinary center",
                bracket_rows(parity, mul, False), [[1, 1, 0, 0]], 4, QQ)
    check_space("M_2(Q), diagonal/off-diagonal grading: supercenter",
                bracket_rows(parity, mul, True), [[1, 1, 0, 0]], 4, QQ)
    _, _, diag_mul = diagonal(QQ)
    check_space("Even diagonal subalgebra alone: ordinary center",
                bracket_rows([0, 0], diag_mul, False), [[1, 0], [0, 1]], 2, QQ)

    names, parity, mul = dual_numbers_f2(GF(2))
    check_space("Dual numbers over F_2: ordinary center",
                bracket_rows(parity, mul, False), [[1, 0], [0, 1]], 2, GF(2))
    check_space("Dual numbers over F_2: supercenter",
                bracket_rows(parity, mul, True), [[1, 0], [0, 1]], 2, GF(2))

    u = sp.symbols("u")
    function_field = GF(2).frac_field(u)
    names, parity, mul = purely_inseparable_f2(function_field, u)
    check_space("Prime field GF(2)(t) over GF(2)(t^2): ordinary center",
                bracket_rows(parity, mul, False), [[1, 0], [0, 1]],
                2, function_field)
    check_space("Prime field GF(2)(t) over GF(2)(t^2): supercenter",
                bracket_rows(parity, mul, True), [[1, 0], [0, 1]],
                2, function_field)

    emit("ALL EXACT CHECKS PASSED")
    OUT.write_text("\n".join(LINES) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
