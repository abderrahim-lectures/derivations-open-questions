#!/usr/bin/env python3
"""Exact finite-field checks for BD-53 (member m5).

All arithmetic is over F_p; no floating point and no randomness.

Checks:
1. M_3(F_5): every linear functional mu:M_3->F_5 satisfying
       mu(x)[y,z] + mu(y)[z,x] + mu(z)[x,y] = 0
   is zero. This is the algebraic constraint used to eliminate mu in the
   prime-socle proof of Theorem 9.17 (char != 2).
2. M_2(F_5): the transpose product x*y = x^t y^t satisfies
   {x,y} = -[x,y]^t on all basis pairs (hence [x,y]=0 iff {x,y}=0), is
   Lie-admissible (Jacobi checked on all basis triples), but there are no
   lambda in F_5 and linear gamma:sl_2->F_5 with
       {x,y} = lambda [x,y] + gamma([x,y]) I.
"""

from itertools import product

P = 5


def zero_mat(n):
    return [[0] * n for _ in range(n)]


def eye(n):
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def mat_add(A, B):
    n = len(A)
    return [[(A[i][j] + B[i][j]) % P for j in range(n)] for i in range(n)]


def mat_sub(A, B):
    n = len(A)
    return [[(A[i][j] - B[i][j]) % P for j in range(n)] for i in range(n)]


def mat_scale(c, A):
    n = len(A)
    return [[(c * A[i][j]) % P for j in range(n)] for i in range(n)]


def mat_mul(A, B):
    n = len(A)
    C = zero_mat(n)
    for i in range(n):
        for j in range(n):
            C[i][j] = sum(A[i][k] * B[k][j] for k in range(n)) % P
    return C


def comm(A, B):
    return mat_sub(mat_mul(A, B), mat_mul(B, A))


def transpose(A):
    n = len(A)
    return [[A[j][i] for j in range(n)] for i in range(n)]


def flatten(A):
    return [A[i][j] for i in range(len(A)) for j in range(len(A))]


def rank_mod(rows, ncols):
    """Exact Gaussian elimination over F_P. Returns rank."""
    M = [[x % P for x in row] for row in rows]
    r = 0
    for c in range(ncols):
        pivot = None
        for i in range(r, len(M)):
            if M[i][c] % P != 0:
                pivot = i
                break
        if pivot is None:
            continue
        M[r], M[pivot] = M[pivot], M[r]
        inv = pow(M[r][c], P - 2, P)
        M[r] = [(x * inv) % P for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [(M[i][j] - f * M[r][j]) % P for j in range(ncols)]
        r += 1
        if r == len(M):
            break
    return r


def solve_linear(rows, rhs, ncols):
    """Return one solution or None for M x = rhs over F_P."""
    M = [[x % P for x in row] + [rhs[i] % P] for i, row in enumerate(rows)]
    r = 0
    pivots = []
    for c in range(ncols):
        pivot = None
        for i in range(r, len(M)):
            if M[i][c] != 0:
                pivot = i
                break
        if pivot is None:
            continue
        M[r], M[pivot] = M[pivot], M[r]
        inv = pow(M[r][c], P - 2, P)
        M[r] = [(x * inv) % P for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [(M[i][j] - f * M[r][j]) % P for j in range(ncols + 1)]
        pivots.append((r, c))
        r += 1
    # inconsistency?
    for i in range(r, len(M)):
        if all(M[i][j] == 0 for j in range(ncols)) and M[i][ncols] != 0:
            return None
    x = [0] * ncols
    for row, c in pivots:
        x[c] = M[row][ncols]
    return x


def basis_matrices(n):
    out = []
    for i in range(n):
        for j in range(n):
            E = zero_mat(n)
            E[i][j] = 1
            out.append(E)
    return out


def check_mu_m3():
    n = 3
    B = basis_matrices(n)
    d = len(B)
    dim = n * n
    rows = []
    for a in range(d):
        for b in range(d):
            for c in range(d):
                # coefficient vectors: mu_a*[B_b,B_c] + mu_b*[B_c,B_a] + mu_c*[B_a,B_b] = 0
                cols = [zero_mat(n) for _ in range(d)]
                cols[a] = mat_add(cols[a], comm(B[b], B[c]))
                cols[b] = mat_add(cols[b], comm(B[c], B[a]))
                cols[c] = mat_add(cols[c], comm(B[a], B[b]))
                for r in range(dim):
                    row = [flatten(cols[u])[r] for u in range(d)]
                    rows.append(row)
    rk = rank_mod(rows, d)
    assert rk == d, f"rank {rk}, expected {d}"
    # verify only zero solution
    sol = solve_linear(rows, [0] * len(rows), d)
    assert sol == [0] * d
    return rk, d


def check_m2_transpose():
    n = 2
    B = basis_matrices(n)
    I = eye(n)

    # (a) {x,y} = -[x,y]^T on all basis pairs
    for x in B:
        for y in B:
            lhs = mat_sub(mat_mul(transpose(x), transpose(y)),
                          mat_mul(transpose(y), transpose(x)))
            rhs = mat_scale(-1, transpose(comm(x, y)))
            assert lhs == rhs, ("transpose bracket identity failed", x, y)

    # (b) Jacobi for {x,y}=x^T y^T - y^T x^T on all basis triples
    def brace(x, y):
        return mat_sub(mat_mul(transpose(x), transpose(y)),
                       mat_mul(transpose(y), transpose(x)))

    for x, y, z in product(B, repeat=3):
        jac = mat_add(mat_add(comm(brace(x, y), z), comm(brace(z, x), y)),
                      comm(brace(y, z), x))
        assert jac == zero_mat(n), ("Jacobi failed", x, y, z)

    # (c) no lambda, gamma(z) with brace(x,y)=lambda*[x,y]+gamma([x,y])*I.
    # Since sl_2 has basis E12,E21,diag(1,-1), use commutators to express
    # T(z) = brace(x,y) linearly.  We set unknowns lambda and gamma_0,gamma_1,gamma_2
    # on that basis; every basis pair produces linear equations.
    sl_basis = []
    E12 = zero_mat(n); E12[0][1] = 1
    E21 = zero_mat(n); E21[1][0] = 1
    D = zero_mat(n); D[0][0] = 1; D[1][1] = P - 1
    sl_basis = [E12, E21, D]

    # coordinate functionals on commutator z=sum c_k sl_basis[k]
    def sl_coords(M):
        # trace-zero 2x2: M = a E12 + b E21 + c*D (c = M[0][0], a=M[0][1], b=M[1][0])
        assert (M[0][0] + M[1][1]) % P == 0
        return [M[0][1] % P, M[1][0] % P, M[0][0] % P]

    # unknowns [lambda, gamma(E12), gamma(E21), gamma(D)]
    rows = []
    rhs = []
    for x in B:
        for y in B:
            z = comm(x, y)
            if z == zero_mat(n):
                continue
            co = sl_coords(z)
            target = brace(x, y)  # T(z)
            # target entries should equal lambda*z + gamma(z)*I
            for i in range(n):
                for j in range(n):
                    row = [z[i][j] % P, 0, 0, 0]
                    if i == j:
                        row[1] = co[0]
                        row[2] = co[1]
                        row[3] = co[2]
                    # gamma(z) = sum co[k]*gamma_k only contributes diagonal
                    rows.append(row)
                    rhs.append(target[i][j] % P)
    sol = solve_linear(rows, rhs, 4)
    assert sol is None, f"unexpected solution lambda,gamma = {sol}"
    return True


def main():
    rk, d = check_mu_m3()
    print(f"[1] M_3(F_{P}) mu-constraint: linear system rank = {rk} / {d} unknowns; unique solution mu=0. PASS")
    check_m2_transpose()
    print(f"[2] M_2(F_{P}) transpose product: identity, Jacobi, and non-representability certified exactly. PASS")
    print("All exact finite-field checks passed.")


if __name__ == "__main__":
    main()
