"""Deterministic exact sanity checks for BD-35/m12.

The linear-algebra routines in zpd_core.py are copied unchanged from the
BD-34 project file research/bd34-which-lie-algebras-zpd/zpd_core.py.  The
matrix constructors and checks below are for this note.  All arithmetic is
Fraction arithmetic over Q or integer arithmetic modulo a prime; there is no
randomness and no floating point.

These are small finite-stage checks only.  The universal directed-union and
filtered-colimit proofs are in proof.md and do not depend on this script.
"""
from itertools import product
from zpd_core import Field, LieAlgebra


def add_entry(F, A, i, j, value):
    """Add value to the sparse matrix A at (i,j)."""
    if F.is_zero(value):
        return
    key = (i, j)
    A[key] = F.add(A.get(key, F.zero()), value)
    if F.is_zero(A[key]):
        del A[key]


def mat_mul(F, A, B):
    C = {}
    for (i, k), a in A.items():
        for (kk, j), b in B.items():
            if k == kk:
                add_entry(F, C, i, j, F.mul(a, b))
    return C


def mat_sub(F, A, B):
    C = dict(A)
    for (i, j), b in B.items():
        add_entry(F, C, i, j, F.neg(b))
    return C


def commutator(F, A, B):
    return mat_sub(F, mat_mul(F, A, B), mat_mul(F, B, A))


def matrix_unit(F, i, j):
    return {(i, j): F.one()}


def matrix_basis(F, n, kind):
    """Return (pivots, sparse matrices) for a coordinate matrix Lie algebra.

    Every basis matrix vanishes at every other pivot, so coordinates of a
    bracket can be read at the pivots.  The reconstruction assertion below
    checks that this coordinate calculation is valid in every case.
    """
    pivots = []
    matrices = []
    if kind in ("gl", "t", "n"):
        for i in range(n):
            for j in range(n):
                if kind == "gl" or (kind == "t" and i <= j) or (kind == "n" and i < j):
                    pivots.append((i, j))
                    matrices.append(matrix_unit(F, i, j))
    elif kind in ("b0", "sl"):
        # D_i=E_ii-E_nn, i=0,...,n-2, followed by off-diagonal units.
        # b0 keeps only upper off-diagonal units; sl keeps both directions.
        for i in range(n - 1):
            D = matrix_unit(F, i, i)
            add_entry(F, D, n - 1, n - 1, F.neg(F.one()))
            pivots.append((i, i))
            matrices.append(D)
        for i in range(n):
            for j in range(n):
                if (kind == "b0" and i < j) or (kind == "sl" and i != j):
                    pivots.append((i, j))
                    matrices.append(matrix_unit(F, i, j))
    else:
        raise ValueError(kind)
    return pivots, matrices


def make_matrix_lie(F, n, kind):
    pivots, basis = matrix_basis(F, n, kind)
    d = len(basis)
    if d == 0:
        raise ValueError("this checker uses nonempty algebras only")
    brackets = [[[F.zero() for _ in range(d)] for _ in range(d)] for _ in range(d)]
    for i, A in enumerate(basis):
        for j, B in enumerate(basis):
            C = commutator(F, A, B)
            coords = [C.get(p, F.zero()) for p in pivots]
            # Verify both membership in the span and the coordinate reading.
            reconstructed = {}
            for coeff, M in zip(coords, basis):
                for (r, s), value in M.items():
                    add_entry(F, reconstructed, r, s, F.mul(coeff, value))
            keys = set(C) | set(reconstructed)
            for key in keys:
                if not F.is_zero(F.sub(C.get(key, F.zero()), reconstructed.get(key, F.zero()))):
                    raise AssertionError((kind, n, i, j, key, C, reconstructed))
            brackets[i][j] = coords
    L = LieAlgebra(F, d, brackets, "%s%d" % (kind, n))
    ok, why = L.check_lie()
    if not ok:
        raise AssertionError((L.name, "not Lie", why))
    return L


def dot(F, a, b):
    out = F.zero()
    for x, y in zip(a, b):
        out = F.add(out, F.mul(x, y))
    return out


def exhaustive_certificate_check(L, certificate):
    """Check a finite-field non-zpd certificate on every pair, not a grid."""
    c, omega, value = certificate
    F = L.F
    if F.kind != "mod":
        raise ValueError("exhaustive check requires a prime field")
    # omega is in M' and c(omega) is nonzero.
    bracket_matrix = L.bracket_wedge_matrix()
    for row in bracket_matrix:
        if not F.is_zero(dot(F, row, omega)):
            raise AssertionError("certificate omega is not in M'")
    detected = dot(F, c, omega)
    if F.is_zero(detected) or F.is_zero(value) or not F.is_zero(F.sub(detected, value)):
        raise AssertionError("certificate does not detect omega with the recorded value")
    vectors = [list(v) for v in product(F.elements(), repeat=L.n)]
    for x in vectors:
        for y in vectors:
            if all(F.is_zero(z) for z in L.bracket(x, y)):
                if not F.is_zero(dot(F, c, L.wedge_vector(x, y))):
                    raise AssertionError(("commuting pair not killed", x, y))
    return len(vectors) ** 2


def main():
    # The expected Boolean is the known finite-stage zpd status.  The grid
    # sizes are deterministic and small; no case is selected randomly.
    cases = [
        ("gl2_F2", 2, "gl", Field("mod", 2), True),
        ("gl2_F3", 2, "gl", Field("mod", 3), True),
        ("t3_F2", 3, "t", Field("mod", 2), True),
        ("n3_Q", 3, "n", Field("Q"), True),
        ("sl2_F3", 2, "sl", Field("mod", 3), True),
        ("sl3_F2", 3, "sl", Field("mod", 2), True),
        ("b0_3_F3", 3, "b0", Field("mod", 3), False),
        ("b0_4_F2", 4, "b0", Field("mod", 2), True),
        ("b0_4_F3", 4, "b0", Field("mod", 3), True),
    ]
    for name, n, kind, F, expected in cases:
        L = make_matrix_lie(F, n, kind)
        actual, stats = L.is_zpd()
        print(name, "dim=", L.n, "zpd=", actual, stats)
        if actual != expected:
            raise AssertionError((name, "unexpected zpd status", actual, expected))
        if name == "b0_3_F3":
            certificate = L.witness_non_zpd()
            if certificate is None:
                raise AssertionError("missing non-zpd certificate")
            pairs = exhaustive_certificate_check(L, certificate)
            c, omega, value = certificate
            print("  exhaustive commuting pairs checked:", pairs)
            print("  certificate c:", c)
            print("  certificate omega:", omega, "value:", value)
    print("ALL EXACT SANITY CHECKS PASSED")


if __name__ == "__main__":
    main()
