#!/usr/bin/env python3
"""Exact finite sanity checks for the finite building blocks in
bd35-directed-union-zpd.md.

All arithmetic is exact over prime fields.  The finite Lie algebras are tested
with the deterministic grid theorem from research/bd34-which-lie-algebras-zpd/
zpd_core.py.  This script checks examples only; the infinite-dimensional
theorems are proved in the Markdown document.
"""
from itertools import product
from pathlib import Path
import sys

REPO_ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO_ROOT / "research" / "bd34-which-lie-algebras-zpd"))

from zpd_core import Field, LieAlgebra, rref  # noqa: E402


def mat_unit(n, i, j, p):
    M = [[0] * n for _ in range(n)]
    M[i][j] = 1 % p
    return M


def mat_mul(A, B, p):
    n = len(A)
    C = [[0] * n for _ in range(n)]
    for i in range(n):
        for k in range(n):
            aik = A[i][k]
            if aik == 0:
                continue
            for j in range(n):
                if B[k][j]:
                    C[i][j] = (C[i][j] + aik * B[k][j]) % p
    return C


def mat_sub(A, B, p):
    n = len(A)
    return [[(A[i][j] - B[i][j]) % p for j in range(n)] for i in range(n)]


def mat_flat(M):
    return [x for row in M for x in row]


def coords_in_basis(F, flat_basis, target):
    """Return coordinates of target in the span of flat_basis, exactly.

    flat_basis is a list of vectors of equal length over F_p.  Raises if the
    target is not in the span or the basis is not linearly independent.
    """
    m = len(flat_basis)
    l = len(target)
    # Columns are basis vectors; append target as last column.
    rows = [[flat_basis[j][i] for j in range(m)] + [target[i]] for i in range(l)]
    A, piv = rref(F, rows, m + 1)
    if m in piv:
        raise ValueError("target is not in the span of the proposed basis")
    # Require the proposed basis columns to be independent (rank m).
    basis_piv = [c for c in piv if c < m]
    if len(basis_piv) != m:
        raise ValueError("proposed basis is linearly dependent")
    sol = [F.zero()] * m
    for r, c in enumerate(piv):
        if c < m:
            sol[c] = A[r][m]
    return sol


def lie_from_matrices(p, matrices, name):
    """Build zpd_core.LieAlgebra from a list of square matrices over F_p."""
    F = Field("mod", p)
    n = len(matrices[0])
    flat_basis = [mat_flat(M) for M in matrices]
    m = len(matrices)
    brackets = [[[F.zero() for _ in range(m)] for _ in range(m)] for _ in range(m)]
    for i in range(m):
        for j in range(m):
            comm = mat_sub(mat_mul(matrices[i], matrices[j], p),
                           mat_mul(matrices[j], matrices[i], p), p)
            brackets[i][j] = coords_in_basis(F, flat_basis, mat_flat(comm))
    return LieAlgebra(F, m, brackets, name)


def gl_n(p, n):
    mats = [mat_unit(n, i, j, p) for i in range(n) for j in range(n)]
    return lie_from_matrices(p, mats, f"gl_{n}(F_{p})")


def sl_2(p):
    # H = diag(1,-1) (in char 2 this is diag(1,1) = I_2), E=E12, F=E21.
    one = 1 % p
    minus_one = (-1) % p
    H = [[one, 0], [0, minus_one]]
    E = mat_unit(2, 0, 1, p)
    F = mat_unit(2, 1, 0, p)
    return lie_from_matrices(p, [H, E, F], f"sl_2(F_{p})")


def upper_triangular(p, n):
    mats = [mat_unit(n, i, j, p) for i in range(n) for j in range(i, n)]
    return lie_from_matrices(p, mats, f"t_{n}(F_{p})")


def b3_trace_zero_f3():
    p = 3
    # BD-34 basis D1=diag(2,1,0), D2=diag(2,0,1), X=E12, Y=E13, Z=E23.
    D1 = [[2, 0, 0], [0, 1, 0], [0, 0, 0]]
    D2 = [[2, 0, 0], [0, 0, 0], [0, 0, 1]]
    X = mat_unit(3, 0, 1, p)
    Y = mat_unit(3, 0, 2, p)
    Z = mat_unit(3, 1, 2, p)
    return lie_from_matrices(p, [D1, D2, X, Y, Z], "b_3^0(F_3)")


def row_suffix_f2():
    # n=3, q=(1,3,4): allowed units E11,E12,E13,E23.
    p = 2
    allowed = [(0, 0), (0, 1), (0, 2), (1, 2)]
    mats = [mat_unit(3, i, j, p) for i, j in allowed]
    return lie_from_matrices(p, mats, "L_3(q=(1,3,4)) over F_2")


def check_zpd(L, expected):
    ok, msg = L.check_lie()
    if not ok:
        raise AssertionError(f"{L.name}: not a Lie algebra: {msg}")
    is_zpd, stats = L.is_zpd()
    if is_zpd != expected:
        raise AssertionError(
            f"{L.name}: expected zpd={expected}, got {is_zpd}, stats={stats}"
        )
    print(f"{L.name}: zpd={is_zpd} stats={stats}")
    return stats


def verify_b3_certificate(L):
    """Verify the explicit certificate phi(D1,Y)=2, phi(D2,Y)=1 for b_3^0(F_3)."""
    p = 3
    F = L.F
    # Basis order in b3_trace_zero_f3: D1(0), D2(1), X(2), Y(3), Z(4).
    c = [F.zero()] * L.m
    def setc(i, j, val):
        a, b = (i, j) if i < j else (j, i)
        c[L.wedge_index[(a, b)]] = val % p
    setc(0, 3, 2)  # phi(D1,Y)=2
    setc(1, 3, 1)  # phi(D2,Y)=1

    # omega = D1 wedge Y + X wedge Z.
    omega = [F.zero()] * L.m
    omega[L.wedge_index[(0, 3)]] = F.one()
    omega[L.wedge_index[(2, 4)]] = F.one()

    # Check omega is in M' (bracket sum zero).
    br = [F.zero()] * L.n
    for idx, (i, j) in enumerate(L.wedges):
        coeff = omega[idx]
        if not F.is_zero(coeff):
            for k in range(L.n):
                br[k] = F.add(br[k], F.mul(coeff, L.brackets[i][j][k]))
    assert all(F.is_zero(x) for x in br), "omega is not in M'"

    phi_omega = F.zero()
    for idx in range(L.m):
        phi_omega = F.add(phi_omega, F.mul(c[idx], omega[idx]))
    assert phi_omega == 2 % p, "phi(omega) should be 2"

    # Exhaustively verify phi vanishes on every commuting ordered pair over F_3^5.
    elems = list(product(range(p), repeat=L.n))
    checked = 0
    for x in elems:
        for y in elems:
            b = L.bracket(list(x), list(y))
            if all(v % p == 0 for v in b):
                checked += 1
                xy = L.wedge_vector(list(x), list(y))
                val = F.zero()
                for idx in range(L.m):
                    val = F.add(val, F.mul(c[idx], xy[idx]))
                if not F.is_zero(val):
                    raise AssertionError(
                        f"certificate failed on commuting pair x={x}, y={y}"
                    )
    print(f"b_3^0(F_3) explicit certificate verified on {checked} commuting ordered pairs; phi(omega)=2")
    return checked


def main():
    check_zpd(gl_n(2, 2), True)
    check_zpd(gl_n(3, 2), True)
    check_zpd(sl_2(2), True)
    check_zpd(sl_2(3), True)
    check_zpd(upper_triangular(2, 3), True)
    check_zpd(row_suffix_f2(), True)

    b3 = b3_trace_zero_f3()
    stats = check_zpd(b3, False)
    assert stats["dim_M"] > stats["dim_spanK"], "expected a non-zero defect for b_3^0(F_3)"
    verify_b3_certificate(b3)

    print("=== ALL DIRECTED-UNION BUILDING-BLOCK CHECKS PASSED ===")


if __name__ == "__main__":
    main()
