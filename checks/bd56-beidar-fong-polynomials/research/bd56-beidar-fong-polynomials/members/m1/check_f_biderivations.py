#!/usr/bin/env python3
"""Exact finite-field certificates for f-biderivations of M_2(F_p).

Here f(X,Y) = XY + YX.  An additive map F:M_2(F_p)^2 -> M_2(F_p)
is an f-biderivation when both slot identities hold:

  F(f(x1,x2),z) = f(F(x1,z),x2) + f(x1,F(x2,z)),
  F(z,f(x1,x2)) = f(F(z,x1),x2) + f(x1,F(z,x2)).

All arithmetic is exact modulo the prime p.  Since p is prime, additive
maps between finite F_p-vector spaces are automatically F_p-linear.
Therefore the equations need only be imposed on elementary-matrix basis
triples, and they are decoded as a homogeneous linear system over F_p.

Outputs:
  p=2: rank 53, nullity 11.  A sparse non-commutator f-biderivation is
       checked exhaustively on all 16^3 triples.
  p=3: rank 63, nullity 1, and the kernel is spanned by (x,y)->[x,y].
  p=5: rank 63, nullity 1 (same conclusion).
"""

import itertools


def matmul(x, y, p):
    a, b, c, d = x
    e, f, g, h = y
    return (
        (a * e + b * g) % p,
        (a * f + b * h) % p,
        (c * e + d * g) % p,
        (c * f + d * h) % p,
    )


def matadd(x, y, p):
    return tuple((x[i] + y[i]) % p for i in range(4))


def matsub(x, y, p):
    return tuple((x[i] - y[i]) % p for i in range(4))


def fpoly(x, y, p):
    # f(X,Y)=XY+YX
    return matadd(matmul(x, y, p), matmul(y, x, p), p)


E = [
    (1, 0, 0, 0),  # E11
    (0, 1, 0, 0),  # E12
    (0, 0, 1, 0),  # E21
    (0, 0, 0, 1),  # E22
]


def vidx(i, j, outbit):
    """Coefficient of output bit outbit in F(E_i,E_j)."""
    return (i * 4 + j) * 4 + outbit


def rref_mod(rows, nvars, p):
    """RREF of a homogeneous system over F_p. Returns rank, pivot cols, kernel basis."""
    mat = []
    for row in rows:
        vec = [0] * (nvars + 1)
        for col, val in row.items():
            vec[col] = (vec[col] + val) % p
        mat.append(vec)
    m = len(mat)
    rank = 0
    pivots = []
    for col in range(nvars):
        pivrow = None
        for i in range(rank, m):
            if mat[i][col] % p:
                pivrow = i
                break
        if pivrow is None:
            continue
        mat[rank], mat[pivrow] = mat[pivrow], mat[rank]
        inv = pow(mat[rank][col] % p, -1, p)
        mat[rank] = [(v * inv) % p for v in mat[rank]]
        for i in range(m):
            if i != rank and mat[i][col] % p:
                fac = mat[i][col] % p
                mat[i] = [
                    (mat[i][j] - fac * mat[rank][j]) % p
                    for j in range(nvars + 1)
                ]
        pivots.append(col)
        rank += 1
    for i in range(rank, m):
        assert all(mat[i][j] == 0 for j in range(nvars))
        assert mat[i][nvars] == 0
    free = [c for c in range(nvars) if c not in pivots]
    kernel = []
    for fcol in free:
        sol = [0] * nvars
        sol[fcol] = 1
        for r, pc in enumerate(pivots):
            sol[pc] = (-mat[r][fcol]) % p
        kernel.append(sol)
    return rank, pivots, kernel


def build_rows(p):
    nvars = 4 * 4 * 4
    rows = []

    def ac(row, col, val):
        val %= p
        if val:
            row[col] = (row.get(col, 0) + val) % p

    # First slot, separated by the four output components.
    for i, j, k, comp in itertools.product(range(4), repeat=4):
        x, y, z = E[i], E[j], E[k]
        row = {}
        fav = fpoly(x, y, p)
        # F(f(x,y),z)_comp
        for q in range(4):
            if fav[q]:
                ac(row, vidx(q, k, comp), fav[q])
        # - f(F(x,z), y)_comp
        for q in range(4):
            val = fpoly(E[q], y, p)
            if val[comp]:
                ac(row, vidx(i, k, q), -val[comp])
        # - f(x, F(y,z))_comp
        for q in range(4):
            val = fpoly(x, E[q], p)
            if val[comp]:
                ac(row, vidx(j, k, q), -val[comp])
        rows.append(row)

    # Second slot, separated by the four output components.
    for i, j, k, comp in itertools.product(range(4), repeat=4):
        x, y, z = E[i], E[j], E[k]
        row = {}
        fav = fpoly(x, y, p)
        # F(z,f(x,y))_comp
        for q in range(4):
            if fav[q]:
                ac(row, vidx(k, q, comp), fav[q])
        # - f(F(z,x), y)_comp
        for q in range(4):
            val = fpoly(E[q], y, p)
            if val[comp]:
                ac(row, vidx(k, i, q), -val[comp])
        # - f(x, F(z,y))_comp
        for q in range(4):
            val = fpoly(x, E[q], p)
            if val[comp]:
                ac(row, vidx(k, j, q), -val[comp])
        rows.append(row)
    return rows, nvars


def eval_F(sol, x, y, p):
    """Evaluate the F_p-linear biadditive map encoded by sol."""
    out = [0, 0, 0, 0]
    for i in range(4):
        if x[i]:
            for j in range(4):
                if y[j]:
                    coeff = x[i] * y[j] % p
                    base = (i * 4 + j) * 4
                    for ob in range(4):
                        out[ob] = (out[ob] + coeff * sol[base + ob]) % p
    return tuple(out)


def check_exhaustive_M2F2(sol):
    elems = list(itertools.product(range(2), repeat=4))
    for x, y, z in itertools.product(elems, repeat=3):
        lhs1 = eval_F(sol, fpoly(x, y, 2), z, 2)
        rhs1 = matadd(
            fpoly(eval_F(sol, x, z, 2), y, 2),
            fpoly(x, eval_F(sol, y, z, 2), 2),
            2,
        )
        assert lhs1 == rhs1, ("first slot", x, y, z, lhs1, rhs1)
        lhs2 = eval_F(sol, z, fpoly(x, y, 2), 2)
        rhs2 = matadd(
            fpoly(eval_F(sol, z, x, 2), y, 2),
            fpoly(x, eval_F(sol, z, y, 2), 2),
            2,
        )
        assert lhs2 == rhs2, ("second slot", x, y, z, lhs2, rhs2)
    return len(elems) ** 3


def main():
    results = {}
    for p in (2, 3, 5):
        rows, nvars = build_rows(p)
        rank, _, kernel = rref_mod(rows, nvars, p)
        results[p] = (rank, len(kernel), kernel)
        print(f"p={p}: equations={len(rows)}, rank={rank}, nullity={len(kernel)}")

    # ---- p=2 explicit sparse counterexample ----
    # F0(E12,E12)=E21 and zero on every other basis pair.
    sol0 = [0] * 64
    sol0[vidx(1, 1, 2)] = 1  # input pair (E12,E12), output coordinate E21
    triples = check_exhaustive_M2F2(sol0)
    print(f"p=2 explicit F0 verified on all {triples} triples of M_2(F_2)^3")
    e21 = E[2]
    e12 = E[1]
    assert eval_F(sol0, e12, e12, 2) == e21
    # Every scalar multiple lambda[x,y] vanishes at (E12,E12).
    assert matsub(matmul(e12, e12, 2), matmul(e12, e12, 2), 2) == (0, 0, 0, 0)
    print("p=2 F0(E12,E12)=E21 != 0, so F0 is not lambda*[x,y].")
    # It also is not a Jordan biderivation in the square sense.
    lhs = eval_F(sol0, matmul(e12, e12, 2), e12, 2)
    t = eval_F(sol0, e12, e12, 2)
    rhs = matadd(matmul(t, e12, 2), matmul(e12, t, 2), 2)
    assert lhs == (0, 0, 0, 0) and rhs != (0, 0, 0, 0)
    print(f"p=2 Jordan square identity fails: lhs={lhs}, rhs={rhs}")

    # ---- p=3 unique solution must be the commutator ----
    rank, nullity, kernel = results[3]
    assert (rank, nullity) == (63, 1)
    sol_comm = [0] * 64
    for i in range(4):
        for j in range(4):
            val = matsub(matmul(E[i], E[j], 3), matmul(E[j], E[i], 3), 3)
            for ob in range(4):
                sol_comm[vidx(i, j, ob)] = val[ob] % 3
    # The commutator is in the kernel (immediate), and kernel is one-dimensional.
    # Check proportionality to the computed basis vector.
    b = kernel[0]
    first = next(i for i, v in enumerate(sol_comm) if v % 3)
    assert b[first] % 3 != 0
    factor = sol_comm[first] * pow(b[first], -1, 3) % 3
    assert all((sol_comm[i] - factor * b[i]) % 3 == 0 for i in range(64))
    print("p=3: kernel dimension 1 and spanned by F(x,y)=[x,y].")

    assert results[5][:2] == (63, 1)
    print("p=5: kernel dimension 1 (same commutator family).")


if __name__ == "__main__":
    main()
