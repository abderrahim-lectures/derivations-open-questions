#!/usr/bin/env python3
"""Exact checks for the nilpotent zpd findings of member m4 (BD-34).

All arithmetic is exact (Fraction over Q, integers modulo a prime over F_p).
No floating-point arithmetic and no randomized choices are used.
"""

from fractions import Fraction
from itertools import combinations, product


class QField:
    zero = Fraction(0)
    one = Fraction(1)

    @staticmethod
    def norm(x):
        return Fraction(x)

    @staticmethod
    def add(a, b):
        return a + b

    @staticmethod
    def neg(a):
        return -a

    @staticmethod
    def mul(a, b):
        return a * b

    @staticmethod
    def inv(a):
        if a == 0:
            raise ZeroDivisionError
        return Fraction(1, 1) / a

    @staticmethod
    def eq(a, b):
        return a == b


class GFp:
    def __init__(self, p):
        self.p = p
        self.zero = 0
        self.one = 1

    def norm(self, x):
        return x % self.p

    def add(self, a, b):
        return (a + b) % self.p

    def neg(self, a):
        return (-a) % self.p

    def mul(self, a, b):
        return (a * b) % self.p

    def inv(self, a):
        a %= self.p
        if a == 0:
            raise ZeroDivisionError
        return pow(a, self.p - 2, self.p)


QF = QField()


def rref(mat, F):
    """Reduced row echelon form over F. Returns (rows, pivot_columns)."""
    if not mat:
        return [], []
    rows = [[F.norm(x) for x in row] for row in mat]
    nrows = len(rows)
    ncols = len(rows[0])
    pivots = []
    r = 0
    for c in range(ncols):
        pivot_row = None
        for i in range(r, nrows):
            if rows[i][c] != F.zero:
                pivot_row = i
                break
        if pivot_row is None:
            continue
        rows[r], rows[pivot_row] = rows[pivot_row], rows[r]
        inv = F.inv(rows[r][c])
        rows[r] = [F.mul(inv, x) for x in rows[r]]
        for i in range(nrows):
            if i != r and rows[i][c] != F.zero:
                factor = rows[i][c]
                rows[i] = [F.add(rows[i][j], F.neg(F.mul(factor, rows[r][j])))
                           for j in range(ncols)]
        pivots.append(c)
        r += 1
        if r == nrows:
            break
    return rows, pivots


def matrix_rank(mat, F):
    return len(rref(mat, F)[1])


def nullspace(matrix, F, ncols=None):
    """Basis of {x : matrix * x = 0}. Matrix rows are equations."""
    if matrix:
        rows, pivots = rref(matrix, F)
        if ncols is None:
            ncols = len(matrix[0])
    else:
        rows, pivots = [], []
        if ncols is None:
            raise ValueError("ncols required for an empty matrix")
    pivot_set = set(pivots)
    free = [j for j in range(ncols) if j not in pivot_set]
    basis = []
    for f in free:
        vec = [F.zero] * ncols
        vec[f] = F.one
        for ridx, p in enumerate(pivots):
            vec[p] = F.neg(rows[ridx][f])
        basis.append(vec)
    return basis


# ---------- Lie algebra utilities ----------

def zero_vector(n, F):
    return [F.zero] * n


def vec_add(a, b, F):
    return [F.add(x, y) for x, y in zip(a, b)]


def vec_scale(c, a, F):
    return [F.mul(c, x) for x in a]


def bracket_vec(u, v, bracket_table, n, F):
    """Bracket of two coordinate vectors; bracket_table[i][j] is a length-n list."""
    res = [F.zero] * n
    for i in range(len(u)):
        if u[i] == F.zero:
            continue
        for j in range(len(v)):
            if v[j] == F.zero:
                continue
            coeff = F.mul(u[i], v[j])
            bij = bracket_table[i][j]
            for k in range(n):
                if bij[k] != F.zero:
                    res[k] = F.add(res[k], F.mul(coeff, bij[k]))
    return res


def make_table(entries, n, F):
    """entries: list of (i,j,k,c) meaning [e_i,e_j]=c e_k."""
    table = [[[F.zero] * n for _ in range(n)] for _ in range(n)]
    for i, j, k, c in entries:
        c = F.norm(c)
        table[i][j][k] = F.add(table[i][j][k], c)
        table[j][i][k] = F.add(table[j][i][k], F.neg(c))
    return table


def check_lie(table, n, F):
    skew = True
    for i in range(n):
        for j in range(n):
            for k in range(n):
                if F.add(table[i][j][k], table[j][i][k]) != F.zero:
                    skew = False
        for k in range(n):
            if table[i][i][k] != F.zero:
                skew = False
    jacobi = True
    for i in range(n):
        for j in range(n):
            for k in range(n):
                aij = table[i][j]
                term1 = bracket_vec(aij, [F.one if t == k else F.zero for t in range(n)], table, n, F)
                ajk = table[j][k]
                term2 = bracket_vec(ajk, [F.one if t == i else F.zero for t in range(n)], table, n, F)
                aki = table[k][i]
                term3 = bracket_vec(aki, [F.one if t == j else F.zero for t in range(n)], table, n, F)
                total = [F.add(F.add(term1[t], term2[t]), term3[t]) for t in range(n)]
                if any(x != F.zero for x in total):
                    jacobi = False
    return skew, jacobi


def center_basis(table, n, F):
    # Unknown z=(z_i): for each basis e_j and output coordinate k,
    # sum_i z_i [e_i,e_j]_k = 0.
    rows = []
    for j in range(n):
        for k in range(n):
            rows.append([table[i][j][k] for i in range(n)])
    return nullspace(rows, F)


def derived_vectors(table, n, F):
    rows = []
    for i in range(n):
        for j in range(i + 1, n):
            rows.append(table[i][j])
    return rows


def wedge_basis(n):
    return list(combinations(range(n), 2))


def wedge_coords(u, v, pairs, F):
    out = []
    for i, j in pairs:
        out.append(F.add(F.mul(u[i], v[j]), F.neg(F.mul(u[j], v[i]))))
    return out


def bracket_on_wedges(table, n, F, source_dim=None):
    """Matrix of Lambda^2(F^d) -> L induced by the bracket.

    If source_dim is d, the first d basis vectors of L are the source basis
    (a complement to the center in our examples); output is in all n coords.
    """
    if source_dim is None:
        source_dim = n
    pairs = wedge_basis(source_dim)
    # matrix has rows = coordinates in L, columns = domain wedge basis
    rows = [[F.zero] * len(pairs) for _ in range(n)]
    for col, (i, j) in enumerate(pairs):
        bij = table[i][j]
        for k in range(n):
            rows[k][col] = bij[k]
    return rows, pairs


def add_to_row_basis(basis, vector, F):
    """Incremental row-echelon basis. basis is dict pivot -> normalized row."""
    v = list(vector)
    for p in sorted(basis):
        if v[p] != F.zero:
            factor = v[p]
            v = [F.add(v[t], F.neg(F.mul(factor, basis[p][t]))) for t in range(len(v))]
    pivot = None
    for i, x in enumerate(v):
        if x != F.zero:
            pivot = i
            break
    if pivot is None:
        return False
    inv = F.inv(v[pivot])
    v = [F.mul(inv, x) for x in v]
    basis[pivot] = v
    return True


# ---------- The 5-dimensional non-zpd nilpotent algebra L5 ----------

def check_L5(F, verbose=True):
    n = 5
    entries = [
        (0, 1, 2, 1),  # [e1,e2]=e3
        (0, 2, 3, 1),  # [e1,e3]=e4
        (0, 3, 4, 1),  # [e1,e4]=e5
        (1, 2, 4, 1),  # [e2,e3]=e5
    ]
    table = make_table(entries, n, F)
    skew, jacobi = check_lie(table, n, F)
    assert skew and jacobi

    Z = center_basis(table, n, F)
    assert len(Z) == 1
    # The span of Z is Fe5 (check vector has only coordinate 4).
    assert any(v[4] != F.zero for v in Z) and all(
        all(v[t] == F.zero for t in range(4)) for v in Z
    )

    W = derived_vectors(table, n, F)
    assert matrix_rank(W, F) == 3

    # Residual bracket beta: Lambda^2(F^4) -> L, using e1..e4 as lifts of L/Z.
    bmat, pairs = bracket_on_wedges(table, n, F, source_dim=4)
    K = nullspace(bmat, F, ncols=len(pairs))
    assert len(K) == 3

    # Over F_p, enumerate all commuting residual pairs exactly.
    span_basis = {}
    comm_pairs = 0
    for u in product(range(F.p), repeat=4):
        u = [F.norm(x) for x in u]
        for v in product(range(F.p), repeat=4):
            v = [F.norm(x) for x in v]
            buv = bracket_vec(u, v, table, n, F)
            if all(x == F.zero for x in buv):
                comm_pairs += 1
                w = wedge_coords(u, v, pairs, F)
                add_to_row_basis(span_basis, w, F)
                # Phi(e1,e4)=1, all other basis values zero.
                phi_uv = F.add(F.mul(u[0], v[3]), F.neg(F.mul(u[3], v[0])))
                assert phi_uv == F.zero
    assert len(span_basis) == 2
    assert len(K) == 3
    assert comm_pairs > 0

    # Witness omega = e1^e4 - e2^e3 in ker beta, phi(omega)=1.
    omega = [F.zero] * len(pairs)
    omega[pairs.index((0, 3))] = F.one
    omega[pairs.index((1, 2))] = F.neg(F.one)
    beta_omega = [F.zero] * n
    for col, c in enumerate(omega):
        if c != F.zero:
            i, j = pairs[col]
            for t in range(n):
                beta_omega[t] = F.add(beta_omega[t], F.mul(c, table[i][j][t]))
    assert all(x == F.zero for x in beta_omega)
    phi_omega = omega[pairs.index((0, 3))]
    assert phi_omega == F.one

    if verbose:
        print(f"L5 over F_{F.p}: skew={skew}, Jacobi={jacobi}, dimZ=1, dimDerived=3, "
              f"dimK_U=3, commuting_pairs={comm_pairs}, dimSpanK_U={len(span_basis)} -> non-zpd")
    return {
        "dimZ": len(Z), "dimDerived": matrix_rank(W, F), "dimK": len(K),
        "dimSpanK": len(span_basis), "commuting_pairs": comm_pairs,
    }


# ---------- The 7-dimensional 2-step non-zpd algebra L7 ----------

def check_L7(F, verbose=True):
    n = 7
    # Basis e1,e2,e3,e4,w1,w2,w3; W is central.
    entries = [
        (0, 3, 4, 1),   # [e1,e4]=w1
        (1, 2, 4, -1),  # [e2,e3]=-w1
        (1, 3, 5, 1),   # [e2,e4]=w2
        (2, 3, 6, 1),   # [e3,e4]=w3
    ]
    table = make_table(entries, n, F)
    skew, jacobi = check_lie(table, n, F)
    assert skew and jacobi

    Z = center_basis(table, n, F)
    assert len(Z) == 3  # span(w1,w2,w3)
    for v in Z:
        assert all(v[t] == F.zero for t in range(4))

    W = derived_vectors(table, n, F)
    assert matrix_rank(W, F) == 3

    bmat, pairs = bracket_on_wedges(table, n, F, source_dim=4)
    K = nullspace(bmat, F, ncols=len(pairs))
    assert len(K) == 3

    span_basis = {}
    comm_pairs = 0
    for u in product(range(F.p), repeat=4):
        u = [F.norm(x) for x in u]
        for v in product(range(F.p), repeat=4):
            v = [F.norm(x) for x in v]
            buv = bracket_vec(u, v, table, n, F)
            if all(x == F.zero for x in buv):
                comm_pairs += 1
                w = wedge_coords(u, v, pairs, F)
                add_to_row_basis(span_basis, w, F)
                # Phi(e1,e4)=1.
                phi_uv = F.add(F.mul(u[0], v[3]), F.neg(F.mul(u[3], v[0])))
                assert phi_uv == F.zero
    assert len(span_basis) == 2
    assert len(K) == 3
    assert comm_pairs > 0

    # Witness omega = e1^e4 + e2^e3 (since [e2,e3]=-w1).
    omega = [F.zero] * len(pairs)
    omega[pairs.index((0, 3))] = F.one
    omega[pairs.index((1, 2))] = F.one
    beta_omega = [F.zero] * n
    for col, c in enumerate(omega):
        if c != F.zero:
            i, j = pairs[col]
            for t in range(n):
                beta_omega[t] = F.add(beta_omega[t], F.mul(c, table[i][j][t]))
    assert all(x == F.zero for x in beta_omega)
    assert omega[pairs.index((0, 3))] == F.one

    if verbose:
        print(f"L7 (2-step) over F_{F.p}: skew={skew}, Jacobi={jacobi}, dimZ=3, dimDerived=3, "
              f"dimK_U=3, commuting_pairs={comm_pairs}, dimSpanK_U={len(span_basis)} -> non-zpd")
    return {
        "dimZ": len(Z), "dimDerived": matrix_rank(W, F), "dimK": len(K),
        "dimSpanK": len(span_basis), "commuting_pairs": comm_pairs,
    }


def check_rational_exterior_dimensions():
    """Exact Q linear algebra for both examples."""
    for name, n, entries, expected_z in [
        ("L5", 5, [(0, 1, 2, 1), (0, 2, 3, 1), (0, 3, 4, 1), (1, 2, 4, 1)], 1),
        ("L7", 7, [(0, 3, 4, 1), (1, 2, 4, -1), (1, 3, 5, 1), (2, 3, 6, 1)], 3),
    ]:
        table = make_table(entries, n, QF)
        skew, jacobi = check_lie(table, n, QF)
        assert skew and jacobi
        Z = center_basis(table, n, QF)
        assert len(Z) == expected_z
        W = derived_vectors(table, n, QF)
        assert matrix_rank(W, QF) == 3
        bmat, pairs = bracket_on_wedges(table, n, QF, source_dim=4)
        K = nullspace(bmat, QF, ncols=len(pairs))
        assert len(K) == 3
        print(f"{name} over Q: skew={skew}, Jacobi={jacobi}, dimZ={len(Z)}, "
              f"dimDerived=3, dimK_U={len(K)}")


def main():
    print("=== Exact checks for member m4 nilpotent BD-34 findings ===")
    check_rational_exterior_dimensions()
    for p in (2, 3, 5):
        check_L5(GFp(p))
    for p in (2, 3, 5):
        check_L7(GFp(p))
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
