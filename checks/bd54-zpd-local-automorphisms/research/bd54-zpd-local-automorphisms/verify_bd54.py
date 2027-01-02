#!/usr/bin/env python3
"""Exact finite checks for BD-54 over prime fields F_2 and F_3.

Only integer arithmetic modulo 2 or 3 is used.  There is no floating point,
sampling, or randomized verification.  The script checks:

  * zpd tensor ranks for M_2(F_p), T_2(F_p), p = 2, 3;
  * exhaustive local-automorphism counts for F_p^2, F_p^3, T_2(F_p),
    M_2(F_2), and M_2(F_3);
  * explicit transpose conjugators and the zero-product obstruction;
  * the exact rank certificate for F_2[epsilon]/(epsilon^2) inside
    verify_m2_dual_z3.py (run separately).
"""

import itertools


def all_vectors(n, p):
    return list(itertools.product(range(p), repeat=n))


def vadd(u, v, p):
    return tuple((a + b) % p for a, b in zip(u, v))


def vsub(u, v, p):
    return tuple((a - b) % p for a, b in zip(u, v))


def apply_linear(cols, x, p):
    """Image of x under the linear map whose basis images are cols."""
    n = len(x)
    d = len(cols[0])
    out = [0] * d
    for k, coef in enumerate(x):
        if coef:
            ck = cols[k]
            for i in range(d):
                out[i] = (out[i] + coef * ck[i]) % p
    return tuple(out)


def rank_mod(rows, ncols, p):
    """Exact rank of a list of row vectors over F_p (p prime)."""
    a = [[x % p for x in row] for row in rows]
    r = 0
    nrows = len(a)
    for c in range(ncols):
        piv = None
        for i in range(r, nrows):
            if a[i][c]:
                piv = i
                break
        if piv is None:
            continue
        a[r], a[piv] = a[piv], a[r]
        inv = pow(a[r][c], -1, p)
        a[r] = [(x * inv) % p for x in a[r]]
        for i in range(r + 1, nrows):
            if a[i][c]:
                f = a[i][c]
                a[i] = [(x - f * y) % p for x, y in zip(a[i], a[r])]
        r += 1
        if r == nrows:
            break
    return r


class Algebra:
    """Finite-dimensional F_p-algebra given by products of a basis."""

    def __init__(self, name, n, p, basis_products, one):
        self.name = name
        self.n = n
        self.p = p
        self.basis_products = basis_products
        self.one = one

    def prod(self, u, v):
        p = self.p
        n = self.n
        out = [0] * n
        for i, ui in enumerate(u):
            if not ui:
                continue
            for j, vj in enumerate(v):
                if not vj:
                    continue
                coef = (ui * vj) % p
                bp = self.basis_products[i][j]
                for k in range(n):
                    if bp[k]:
                        out[k] = (out[k] + coef * bp[k]) % p
        return tuple(out)


def make_matrix_alg(p):
    # Basis E11, E12, E21, E22; E_ij E_kl = delta_{jk} E_il.
    n = 4
    bp = [[[0] * n for _ in range(n)] for _ in range(n)]
    for i in range(2):
        for j in range(2):
            a = 2 * i + j
            for k in range(2):
                for l in range(2):
                    b = 2 * k + l
                    if j == k:
                        bp[a][b][2 * i + l] = 1
    bp = [[tuple(x) for x in row] for row in bp]
    return Algebra("M2(F%d)" % p, 4, p, bp, (1, 0, 0, 1))


def make_upper_alg(d, p):
    # Basis e_{ij} with 0 <= i <= j < d.
    pos = [(i, j) for i in range(d) for j in range(i, d)]
    idx = {q: k for k, q in enumerate(pos)}
    n = len(pos)
    bp = [[[0] * n for _ in range(n)] for _ in range(n)]
    for a, (i, j) in enumerate(pos):
        for b, (k, l) in enumerate(pos):
            if j == k:
                bp[a][b][idx[(i, l)]] = 1
    bp = [[tuple(x) for x in row] for row in bp]
    one = [0] * n
    for i in range(d):
        one[idx[(i, i)]] = 1
    return Algebra("T%d(F%d)" % (d, p), n, p, bp, tuple(one))


def make_product_of_fields(k, p):
    # F_p^k with basis of coordinate idempotents e_1,...,e_k.
    bp = [[[0] * k for _ in range(k)] for _ in range(k)]
    for i in range(k):
        bp[i][i][i] = 1
    bp = [[tuple(x) for x in row] for row in bp]
    return Algebra("F%d^%d" % (p, k), k, p, bp, (1,) * k)


def zpd_tensor_rank(A):
    """Return (rank U, n^2 - dim A^2, n^2, dim A^2, zero-pair count).

    U = span{x tensor y : x*y = 0} inside A tensor A.  The algebra is zpd
    exactly when rank(U) = n^2 - dim(A^2).
    """
    n = A.n
    p = A.p
    vecs = all_vectors(n, p)
    rows = []
    products = []
    zero_pairs = 0
    for x in vecs:
        for y in vecs:
            z = A.prod(x, y)
            products.append(z)
            if not any(z):
                zero_pairs += 1
                row = [0] * (n * n)
                for i in range(n):
                    if x[i]:
                        for j in range(n):
                            if y[j]:
                                row[i * n + j] = (x[i] * y[j]) % p
                rows.append(row)
    rank_u = rank_mod(rows, n * n, p)
    dim_a2 = rank_mod(products, n, p)
    return rank_u, n * n - dim_a2, n * n, dim_a2, zero_pairs


def unique_autos_from_matrix_candidates(candidates):
    seen = set()
    out = []
    for cols in candidates:
        key = tuple(cols)
        if key not in seen:
            seen.add(key)
            out.append(key)
    return out


def autos_of_matrix_m2(p):
    """All F_p-algebra automorphisms of M_2(F_p): inner conjugations.

    p is 2 or 3, so the field has no nontrivial automorphism and every
    algebra automorphism of M_2(F_p) is inner (Skolem-Noether).
    """
    vecs = all_vectors(4, p)

    def mmul(x, y):
        a, b, c, d = x
        e, f, g, h = y
        return ((a * e + b * g) % p, (a * f + b * h) % p,
                (c * e + d * g) % p, (c * f + d * h) % p)

    def det(x):
        return (x[0] * x[3] - x[1] * x[2]) % p

    def inv(x):
        dt = det(x)
        iv = pow(dt, -1, p)
        a, b, c, d = x
        return ((d * iv) % p, (-b * iv) % p,
                (-c * iv) % p, (a * iv) % p)

    basis = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    cand = []
    for g in vecs:
        if det(g) == 0:
            continue
        gi = inv(g)
        cols = tuple(mmul(mmul(g, b), gi) for b in basis)
        cand.append(cols)
    return unique_autos_from_matrix_candidates(cand)


def autos_of_upper_t2(p):
    # Basis e11 (0), e12 (1), e22 (2).  Autos:
    # e11 -> e11 + gamma e12, e12 -> delta e12, e22 -> e22 - gamma e12.
    autos = []
    for gamma in range(p):
        for delta in range(1, p):
            cols = (
                (1, gamma % p, 0),
                (0, delta, 0),
                (0, (-gamma) % p, 1),
            )
            autos.append(cols)
    return autos


def autos_of_field_power(k, p):
    # F_p^k: coordinate permutations.
    autos = []
    for perm in itertools.permutations(range(k)):
        cols = []
        for j in range(k):
            col = [0] * k
            col[perm[j]] = 1
            cols.append(tuple(col))
        autos.append(tuple(cols))
    return autos


def orbits_under(autos, vecs, p):
    return {x: {apply_linear(g, x, p) for g in autos} for x in vecs}


def is_anti_automorphism(cols, A):
    basis = []
    for i in range(A.n):
        v = [0] * A.n
        v[i] = 1
        basis.append(tuple(v))
    for bi in basis:
        for bj in basis:
            lhs = apply_linear(cols, A.prod(bi, bj), A.p)
            rhs = A.prod(apply_linear(cols, bj, A.p),
                         apply_linear(cols, bi, A.p))
            if lhs != rhs:
                return False
    return True


def local_autos_by_unital_enumeration(A, autos, enumerate_all=False):
    """Exhaustively enumerate all F_p-linear local automorphisms of A.

    If enumerate_all is True, all q^(n^2) linear maps are enumerated.
    Otherwise only unital maps are enumerated using T(1)=1; for a unital
    algebra every local automorphism is unital.
    """
    n = A.n
    p = A.p
    vecs = all_vectors(n, p)
    orbits = orbits_under(autos, vecs, p)
    one = A.one
    basis_vecs = []
    for i in range(n):
        v = [0] * n
        v[i] = 1
        basis_vecs.append(tuple(v))
    local = []
    if enumerate_all:
        iterator = itertools.product(vecs, repeat=n)
        for cols in iterator:
            if apply_linear(cols, one, p) != one:
                continue
            ok = True
            for x in vecs:
                if apply_linear(cols, x, p) not in orbits[x]:
                    ok = False
                    break
            if ok:
                local.append(tuple(cols))
    else:
        # Parameterize the last basis image by T(1)=1.
        # Find a pivot coordinate of one; solve for the last column.
        one_indices = [i for i, bit in enumerate(one) if bit]
        # For our algebras, one has a simple expression in the basis.
        # General approach: enumerate the first n-1 columns and solve the
        # vector equation sum_i one_i col_i = one.
        # Choose the last basis vector appearing in one with coefficient 1.
        if not one_indices:
            raise ValueError("zero identity")
        last = one_indices[-1]
        # The coefficient of basis vector 'last' in one must be 1 in all
        # algebras used here (after basis choice); provide general solve for p=2,3.
        coeff_last = one[last] % p
        inv_coeff = pow(coeff_last, -1, p)
        free_indices = [i for i in range(n) if i != last]
        for free_cols in itertools.product(vecs, repeat=n - 1):
            cols = [None] * n
            for idx, c in zip(free_indices, free_cols):
                cols[idx] = c
            # col_last = inv_coeff * (one - sum_{i != last} one_i col_i)
            acc = [0] * n
            for i in free_indices:
                if one[i]:
                    ci = cols[i]
                    for j in range(n):
                        acc[j] = (acc[j] + one[i] * ci[j]) % p
            diff = [(one[j] - acc[j]) % p for j in range(n)]
            cols[last] = tuple((inv_coeff * x) % p for x in diff)
            cols = tuple(cols)
            ok = True
            # Fast basis check first.
            for b in basis_vecs:
                if apply_linear(cols, b, p) not in orbits[b]:
                    ok = False
                    break
            if not ok:
                continue
            for x in vecs:
                if apply_linear(cols, x, p) not in orbits[x]:
                    ok = False
                    break
            if ok:
                local.append(cols)
    return local


def transpose_2x2(x):
    a, b, c, d = x
    return (a, c, b, d)


def mat2_mul(x, y, p):
    a, b, c, d = x
    e, f, g, h = y
    return ((a * e + b * g) % p, (a * f + b * h) % p,
            (c * e + d * g) % p, (c * f + d * h) % p)


def mat2_det(x, p):
    return (x[0] * x[3] - x[1] * x[2]) % p


def main():
    print("=== BD-54 exact finite checks ===")

    print("\n[1] zpd tensor-rank certificates (rank U = n^2 - dim A^2)")
    for A in [make_matrix_alg(2), make_matrix_alg(3),
              make_upper_alg(2, 2), make_upper_alg(2, 3)]:
        r, expected, n2, dim_a2, zcount = zpd_tensor_rank(A)
        assert r == expected, (A.name, r, expected)
        print(f"  {A.name}: dim={A.n}, dim A^2={dim_a2}, "
              f"dim span(x tensor y:xy=0)={r}, n^2-dim A^2={expected}, "
              f"zero pairs={zcount}: ZPD")

    print("\n[2] exact local-automorphism census")
    # F_p^2 and F_p^3
    for p in (2, 3):
        for k in (2, 3):
            A = make_product_of_fields(k, p)
            autos = autos_of_field_power(k, p)
            locals_ = local_autos_by_unital_enumeration(A, autos)
            assert len(locals_) == len(autos)
            print(f"  {A.name}: |Aut|={len(autos)}, |LocAut|={len(locals_)}, "
                  f"non-auto=0")
    # T_2(F_p)
    for p in (2, 3):
        A = make_upper_alg(2, p)
        autos = autos_of_upper_t2(p)
        assert len(autos) == p * (p - 1)
        locals_ = local_autos_by_unital_enumeration(A, autos, enumerate_all=True)
        assert len(locals_) == len(autos)
        print(f"  {A.name}: |Aut|={len(autos)}, |LocAut|={len(locals_)}, "
              f"non-auto=0")
    # M_2(F_p)
    for p in (2, 3):
        A = make_matrix_alg(p)
        autos = autos_of_matrix_m2(p)
        locals_ = local_autos_by_unital_enumeration(A, autos)
        autoset = set(autos)
        anti = [T for T in locals_ if T not in autoset and is_anti_automorphism(T, A)]
        extra = [T for T in locals_ if T not in autoset and T not in anti]
        assert len(autos) == (p * (p * p - 1))  # p=2:6, p=3:24
        assert len(anti) == len(autos)
        assert not extra
        print(f"  {A.name}: |Aut|={len(autos)}, |LocAut|={len(locals_)}, "
              f"non-auto anti-autos={len(anti)}, other={len(extra)}")

    print("\n[3] transpose witnesses and obstruction certificates")
    for p in (2, 3):
        vecs = all_vectors(4, p)
        gl = [x for x in vecs if mat2_det(x, p) != 0]
        certified = 0
        for x in vecs:
            for g in gl:
                if mat2_mul(mat2_mul(g, x, p), (
                        (g[3] * pow(mat2_det(g, p), -1, p)) % p,
                        (-g[1] * pow(mat2_det(g, p), -1, p)) % p,
                        (-g[2] * pow(mat2_det(g, p), -1, p)) % p,
                        (g[0] * pow(mat2_det(g, p), -1, p)) % p), p) == transpose_2x2(x):
                    certified += 1
                    break
        assert certified == p ** 4
        print(f"  M_2(F_{p}): {certified}/{p**4} matrices have an explicit "
              f"invertible conjugator to transpose")
    # Nonmultiplicativity and zero-product defect over F_2 (entries 0/1,
    # hence the identities hold in every characteristic).
    E11 = (1, 0, 0, 0)
    E12 = (0, 1, 0, 0)
    E21 = (0, 0, 1, 0)
    E22 = (0, 0, 0, 1)
    assert mat2_mul(E12, E21, 2) == E11
    assert mat2_mul(transpose_2x2(E12), transpose_2x2(E21), 2) == E22
    assert mat2_mul(E11, E21, 2) == (0, 0, 0, 0)
    defect = mat2_mul(transpose_2x2(E11), transpose_2x2(E21), 2)
    assert defect == E12
    # trilinear derivation-style identity fails:
    assert mat2_mul(E11, E21, 2) == (0, 0, 0, 0)
    assert mat2_mul(E21, E21, 2) == (0, 0, 0, 0)
    tril = mat2_mul(mat2_mul(E11, transpose_2x2(E21), 2), E21, 2)
    assert tril == E11
    print("  transpose nonmultiplicative: tau(E12 E21)=E11 != E22=tau(E12)tau(E21)")
    print("  zero-product defect: E11 E21=0, Delta_tau(E11,E21)=E12 != 0")
    print("  trilinear identity: E11 E21=E21 E21=0, E11 tau(E21) E21=E11 != 0")

    print("\nALL BD-54 FINITE CHECKS PASSED")


if __name__ == "__main__":
    main()
