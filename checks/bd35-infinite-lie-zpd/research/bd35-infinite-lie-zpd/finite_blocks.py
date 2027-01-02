#!/usr/bin/env python3
"""Exact finite-dimensional building-block checks for BD-35.

Uses the exact grid decider from BD-34 (research/bd34-which-lie-algebras-zpd/zpd_core.py).
All arithmetic is exact over F_p; no floating point and no randomization.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "research", "bd34-which-lie-algebras-zpd"))
import zpd_core as zc  # noqa: E402


def zero_matrix(F, n):
    return [[F.zero()] * n for _ in range(n)]


def mat_mul(F, A, C, n):
    out = [[F.zero()] * n for _ in range(n)]
    for i in range(n):
        for k in range(n):
            a = A[i][k]
            if F.is_zero(a):
                continue
            for j in range(n):
                c = C[k][j]
                if not F.is_zero(c):
                    out[i][j] = F.add(out[i][j], F.mul(a, c))
    return out


def matrix_lie(F, basis, label):
    """Build the Lie algebra structure constants for a matrix basis (exact)."""
    nb = len(basis)
    n = len(basis[0])
    flat = [[M[i][j] for i in range(n) for j in range(n)] for M in basis]
    B = [[[F.zero()] * nb for _ in range(nb)] for _ in range(nb)]

    def solve(vec):
        rows = n * n
        M = [[flat[k][r] for k in range(nb)] + [vec[r]] for r in range(rows)]
        A, piv = zc.rref(F, M, nb + 1)
        if nb in piv:
            raise ValueError(f"bracket not in the span of the basis for {label}")
        c = [F.zero()] * nb
        for r, col in enumerate(piv):
            c[col] = A[r][nb]
        return c

    for a in range(nb):
        for b in range(nb):
            P = mat_mul(F, basis[a], basis[b], n)
            Q = mat_mul(F, basis[b], basis[a], n)
            vec = [F.sub(P[i][j], Q[i][j]) for i in range(n) for j in range(n)]
            if any(not F.is_zero(x) for x in vec):
                B[a][b] = solve(vec)
    L = zc.LieAlgebra(F, nb, B, label)
    ok, why = L.check_lie()
    if not ok:
        raise AssertionError(f"Lie identity failed for {label}: {why}")
    return L


def E(F, n, i, j):
    M = zero_matrix(F, n)
    M[i][j] = F.one()
    return M


def gl_basis(F, n):
    return [E(F, n, i, j) for i in range(n) for j in range(n)]


def sl_basis(F, n):
    out = [E(F, n, i, j) for i in range(n) for j in range(n) if i != j]
    for i in range(n - 1):
        M = zero_matrix(F, n)
        M[i][i] = F.one()
        M[n - 1][n - 1] = F.neg(F.one())
        out.append(M)
    return out


def upper_basis(F, n, strict=False):
    return [E(F, n, i, j) for i in range(n) for j in range(n)
            if (i < j if strict else i <= j)]


def row_suffix_basis(F, n, q):
    # 1-indexed q, with i <= q_i <= n+1
    assert len(q) == n
    return [E(F, n, i, j) for i in range(n) for j in range(q[i] - 1, n)]


def decide(F, basis, label):
    L = matrix_lie(F, basis, label)
    zpd, info = L.is_zpd()
    return (label, L.n, info["dim_bracket_image"], info["dim_M"],
            info["dim_spanK"], zpd)


def run_cases(cases, title):
    print(f"=== {title} ===", flush=True)
    print("name | dim | dim L' | dim M' | dim spanK' | zpd", flush=True)
    ok = True
    for F, basis, label in cases:
        row = decide(F, basis, label)
        print(f"{row[0]} | {row[1]} | {row[2]} | {row[3]} | {row[4]} | "
              f"{'zpd' if row[5] else 'NOT ZPD'}", flush=True)
        ok = ok and row[5]
    print(f"all zpd in {title}: {ok}", flush=True)
    return ok


def main():
    quick = "--quick" in sys.argv
    ok = True
    F2 = zc.Field("mod", 2)
    F3 = zc.Field("mod", 3)

    cases = []
    for n in range(2, 5):
        cases.append((F2, upper_basis(F2, n, False), f"t_{n}(F_2)"))
        cases.append((F2, upper_basis(F2, n, True), f"n_{n}(F_2)"))
    for n in range(2, 4):
        cases.append((F3, upper_basis(F3, n, False), f"t_{n}(F_3)"))
        cases.append((F3, upper_basis(F3, n, True), f"n_{n}(F_3)"))
    ok &= run_cases(cases, "triangular and strictly upper triangular blocks")

    cases = [(F2, gl_basis(F2, 2), "gl_2(F_2)"),
             (F2, sl_basis(F2, 2), "sl_2(F_2)"),
             (F2, gl_basis(F2, 3), "gl_3(F_2)"),
             (F2, sl_basis(F2, 3), "sl_3(F_2)"),
             (F3, gl_basis(F3, 2), "gl_2(F_3)"),
             (F3, sl_basis(F3, 2), "sl_2(F_3)")]
    ok &= run_cases(cases, "small full-matrix and traceless blocks")

    cases = []
    for F, p in ((F2, 2), (F3, 3)):
        qs = ([1, 2, 3], [2, 2, 4], [2, 3, 4]) if p == 3 else \
             ([1, 2, 3], [2, 2, 4], [2, 3, 4], [1, 1, 3])
        for q in qs:
            cases.append((F, row_suffix_basis(F, 3, q), f"L(q={q},n=3)(F_{p})"))
    ok &= run_cases(cases, "row-suffix blocks (finite truncations of L_inf(q))")

    if not quick:
        # Optional larger blocks (kept out of the default fast run because they
        # enumerate 2^15 points over F_2; run with --full when desired).
        cases = [(F2, upper_basis(F2, 5, False), "t_5(F_2)"),
                 (F2, upper_basis(F2, 5, True), "n_5(F_2)")]
        ok &= run_cases(cases, "larger F_2 triangular blocks")

    print(f"ALL FINITE BUILDING-BLOCK CHECKS PASSED: {ok}", flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
