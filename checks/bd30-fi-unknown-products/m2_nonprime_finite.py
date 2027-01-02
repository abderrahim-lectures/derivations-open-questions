#!/usr/bin/env python3
"""Exact finite-field linear algebra for the two-term identity

    a*x*F(y) + G(x)*y*b = 0       (x,y in A)

No floating point and no randomized checks.  All arithmetic is in F_p.
"""
from itertools import product


def mul(v, w, table, p):
    d = len(v)
    out = [0] * d
    nz_v = [(i, x) for i, x in enumerate(v) if x % p]
    nz_w = [(j, y) for j, y in enumerate(w) if y % p]
    for i, vi in nz_v:
        for j, wj in nz_w:
            coeff = (vi * wj) % p
            for k in range(d):
                c = table[k][i][j]
                if c:
                    out[k] = (out[k] + coeff * c) % p
    return tuple(out)


def basis_vectors(d, p):
    for i in range(d):
        v = [0] * d
        v[i] = 1
        yield tuple(v)


def make_product(p):
    # F_p x F_p, basis (1,0), (0,1)
    d = 2
    table = [[[0] * d for _ in range(d)] for _ in range(d)]
    table[0][0][0] = 1
    table[1][1][1] = 1
    return d, table


def make_dual(p):
    # F_p[e]/(e^2), basis 1,e
    d = 2
    table = [[[0] * d for _ in range(d)] for _ in range(d)]
    table[0][0][0] = 1
    table[1][0][1] = 1
    table[1][1][0] = 1
    return d, table


def make_t2(p):
    # upper triangular 2x2, basis E11,E22,E12
    d = 3
    table = [[[0] * d for _ in range(d)] for _ in range(d)]
    idx = {(1, 1): 0, (2, 2): 1, (1, 2): 2}
    for (i, j), a in idx.items():
        for (k, l), b in idx.items():
            if j == k:
                c = idx[(i, l)]
                table[c][a][b] = (table[c][a][b] + 1) % p
    return d, table


def make_matrix(n, p):
    # M_n(F_p), basis E_ij ordered lexicographically
    d = n * n
    pos = {}
    for i in range(n):
        for j in range(n):
            pos[(i, j)] = i * n + j
    table = [[[0] * d for _ in range(d)] for _ in range(d)]
    for (i, j), a in pos.items():
        for (k, l), b in pos.items():
            if j == k:
                c = pos[(i, l)]
                table[c][a][b] = (table[c][a][b] + 1) % p
    return d, table


def vec_from_indices(d, p, inds):
    v = [0] * d
    for i, c in inds.items():
        v[i] = c % p
    return tuple(v)


def rank_and_nullspace(rows, nvars, p):
    """RREF over F_p. Returns (rank, nullspace basis list)."""
    A = [[x % p for x in row] for row in rows if any(x % p for x in row)]
    nrows = len(A)
    pivots = []
    r = 0
    for col in range(nvars):
        pivot = None
        for i in range(r, nrows):
            if A[i][col]:
                pivot = i
                break
        if pivot is None:
            continue
        A[r], A[pivot] = A[pivot], A[r]
        inv = pow(A[r][col], -1, p)
        rowr = A[r]
        if inv != 1:
            for j in range(col, nvars):
                rowr[j] = (rowr[j] * inv) % p
        for i in range(nrows):
            if i == r:
                continue
            f = A[i][col]
            if f:
                rowi = A[i]
                for j in range(col, nvars):
                    rowi[j] = (rowi[j] - f * rowr[j]) % p
        pivots.append(col)
        r += 1
        if r == nrows:
            break
    rank = r
    pivot_set = set(pivots)
    free = [j for j in range(nvars) if j not in pivot_set]
    basis = []
    for fcol in free:
        v = [0] * nvars
        v[fcol] = 1
        for i, pcol in enumerate(pivots):
            v[pcol] = (-A[i][fcol]) % p
        basis.append(v)
    return rank, basis


def setup_data(A, a, b, p):
    d, table = A
    elems = list(product(range(p), repeat=d))
    ax = {x: mul(a, x, table, p) for x in elems}
    yb = {y: mul(y, b, table, p) for y in elems}
    left_basis = {x: [mul(ax[x], e, table, p) for e in basis_vectors(d, p)]
                  for x in elems}
    right_basis = {y: [mul(e, yb[y], table, p) for e in basis_vectors(d, p)]
                   for y in elems}
    return elems, left_basis, right_basis


def build_arbitrary(A, a, b, p):
    d, table = A
    elems, LB, RB = setup_data(A, a, b, p)
    N = len(elems)
    nvars = 2 * N * d
    rows = []
    for xi, x in enumerate(elems):
        lb = LB[x]
        for yi, y in enumerate(elems):
            rb = RB[y]
            for k in range(d):
                row = [0] * nvars
                base_y = yi * d
                base_x = N * d + xi * d
                for c in range(d):
                    row[base_y + c] = lb[c][k] % p
                    row[base_x + c] = rb[c][k] % p
                if any(row):
                    rows.append(row)
    rank, _ = rank_and_nullspace(rows, nvars, p)
    return dict(kind="arbitrary", d=d, N=N, nvars=nvars,
                neq=len(rows), rank=rank, nullity=nvars - rank)


def build_additive(A, a, b, p):
    d, table = A
    elems, LB, RB = setup_data(A, a, b, p)
    nvars = 2 * d * d
    rows = []
    bs = list(basis_vectors(d, p))
    # Testing basis pairs x=e_i, y=e_j suffices by bilinearity.
    for x in bs:
        lb = LB[x]
        for y in bs:
            rb = RB[y]
            for k in range(d):
                row = [0] * nvars
                for j in range(d):
                    yj = y[j] % p
                    if yj:
                        for c in range(d):
                            row[j * d + c] = (
                                row[j * d + c] + yj * lb[c][k]) % p
                for i in range(d):
                    xi_coord = x[i] % p
                    if xi_coord:
                        for c in range(d):
                            idx = d * d + i * d + c
                            row[idx] = (row[idx] + xi_coord * rb[c][k]) % p
                if any(row):
                    rows.append(row)
    rank, _ = rank_and_nullspace(rows, nvars, p)
    return dict(kind="additive", d=d, N=len(elems), nvars=nvars,
                neq=len(rows), rank=rank, nullity=nvars - rank)


def standard_dim(A, a, b, p):
    """Rank of q -> (F_q, G_q), F_q(y)=q*y*b, G_q(x)=-a*x*q."""
    d, table = A
    bs = list(basis_vectors(d, p))
    cols = []
    for q in bs:
        vec = []
        for j in range(d):
            val = mul(mul(q, bs[j], table, p), b, table, p)
            vec.extend(val)
        for i in range(d):
            val = mul(mul(a, bs[i], table, p), q, table, p)
            vec.extend(((-z) % p for z in val))
        cols.append(vec)
    L = len(cols[0])
    rows = [[cols[c][r] for c in range(d)] for r in range(L)]
    rank, _ = rank_and_nullspace(rows, d, p)
    return rank


def run_case(name, A, a, b, p, kinds=("arbitrary", "additive")):
    print(f"== {name}, p={p}, a={a}, b={b} ==")
    for kind in kinds:
        if kind == "arbitrary":
            res = build_arbitrary(A, a, b, p)
        else:
            res = build_additive(A, a, b, p)
        print(f"  {kind}: vars={res['nvars']} nonzero_eqs={res['neq']} "
              f"rank={res['rank']} nullity={res['nullity']}")
    print(f"  standard-family dimension (q in A): {standard_dim(A, a, b, p)}")
    sys.stdout.flush()


def main():
    p = 2
    M2 = make_matrix(2, p)
    d = M2[0]
    z = (0,) * d
    aM = vec_from_indices(d, p, {0: 1})  # E11
    bM = vec_from_indices(d, p, {3: 1})  # E22
    run_case("M2(F2), a=E11,b=E22", M2, aM, bM, p)
    run_case("M2(F2), a=0,b=E22", M2, z, bM, p)
    run_case("M2(F2), a=E11,b=0", M2, aM, z, p)
    run_case("M2(F2), a=b=0", M2, z, z, p)

    p3 = 3
    M2_3 = make_matrix(2, p3)
    d = M2_3[0]
    aM3 = vec_from_indices(d, p3, {0: 1})
    bM3 = vec_from_indices(d, p3, {3: 1})
    run_case("M2(F3), a=E11,b=E22", M2_3, aM3, bM3, p3,
             kinds=("additive",))
    a13 = vec_from_indices(d, p3, {1: 1})  # E12
    run_case("M2(F3), a=b=E12", M2_3, a13, a13, p3,
             kinds=("additive",))

    M3 = make_matrix(3, 2)
    d = M3[0]
    a3 = vec_from_indices(d, 2, {0: 1})
    b3 = vec_from_indices(d, 2, {8: 1})
    run_case("M3(F2), a=E11,b=E33", M3, a3, b3, 2, kinds=("additive",))

    Prod = make_product(2)
    run_case("F2 x F2, a=(1,0),b=(0,1)", Prod, (1, 0), (0, 1), 2)

    T2 = make_t2(2)
    aT = vec_from_indices(3, 2, {2: 1})
    run_case("T2(F2), a=b=E12", T2, aT, aT, 2)

    T2_3 = make_t2(3)
    aT3 = vec_from_indices(3, 3, {2: 1})
    run_case("T2(F3), a=b=E12", T2_3, aT3, aT3, 3)

    Dual = make_dual(2)
    aD = (0, 1)
    run_case("F2[e]/(e^2), a=b=epsilon", Dual, aD, aD, 2)


if __name__ == "__main__":
    import sys
    main()
