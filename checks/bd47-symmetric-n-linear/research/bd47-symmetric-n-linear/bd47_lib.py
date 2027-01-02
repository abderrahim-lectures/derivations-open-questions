"""Exact finite-field linear algebra and algebra checks for BD-47.

All arithmetic is exact modulo a prime p.  No floating point, no randomization.
"""
from itertools import product, permutations, combinations_with_replacement


def mod_inv(a, p):
    a %= p
    if a == 0:
        raise ZeroDivisionError
    return pow(a, p - 2, p)


def vec_add(u, v, p):
    return tuple((a + b) % p for a, b in zip(u, v))


def vec_scale(c, u, p):
    return tuple((c * a) % p for a in u)


def rref_mod(rows, ncols, p):
    """Row-reduced echelon form of a list of row vectors over F_p.

    Returns (rref_rows, pivot_columns), dropping zero rows.
    """
    mat = [[x % p for x in row] for row in rows]
    m = len(mat)
    piv = []
    r = 0
    for c in range(ncols):
        pivrow = None
        for i in range(r, m):
            if mat[i][c] % p:
                pivrow = i
                break
        if pivrow is None:
            continue
        mat[r], mat[pivrow] = mat[pivrow], mat[r]
        inv = mod_inv(mat[r][c], p)
        mat[r] = [(x * inv) % p for x in mat[r]]
        for i in range(m):
            if i != r and mat[i][c] % p:
                f = mat[i][c]
                mat[i] = [(mat[i][j] - f * mat[r][j]) % p for j in range(ncols)]
        piv.append(c)
        r += 1
        if r == m:
            break
    return mat[:r], piv


def rank_mod(rows, ncols, p):
    return len(rref_mod(rows, ncols, p)[1])


def nullspace_mod(rows, ncols, p):
    """Basis of {x in F_p^{ncols}: rows * x = 0}."""
    rr, piv = rref_mod(rows, ncols, p)
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for f in free:
        x = [0] * ncols
        x[f] = 1
        for i, c in enumerate(piv):
            x[c] = (-rr[i][f]) % p
        basis.append(tuple(x))
    return basis


class Algebra:
    """Finite-dimensional F_p-algebra given by a multiplication table.

    mult[i][j][k] is the coefficient of e_k in e_i * e_j.
    """

    def __init__(self, p, mult, name="A"):
        self.p = p
        self.d = len(mult)
        self.mult = mult
        self.name = name

    def mul(self, x, y):
        p, d = self.p, self.d
        out = [0] * d
        for i in range(d):
            xi = x[i]
            if not xi:
                continue
            for j in range(d):
                yj = y[j]
                if not yj:
                    continue
                c = (xi * yj) % p
                if not c:
                    continue
                row = self.mult[i][j]
                for k in range(d):
                    if row[k]:
                        out[k] = (out[k] + c * row[k]) % p
        return tuple(out)

    def add(self, x, y):
        p = self.p
        return tuple((a + b) % p for a, b in zip(x, y))

    def one(self):
        # assumes a unit exists; callers pass the vector explicitly where needed
        raise NotImplementedError

    def elements(self):
        return list(product(range(self.p), repeat=self.d))

    def is_commutative(self):
        d, p = self.d, self.p
        for i in range(d):
            for j in range(i + 1, d):
                for k in range(d):
                    if (self.mult[i][j][k] - self.mult[j][i][k]) % p:
                        return False
        return True

    def has_unit(self, one):
        p, d = self.p, self.d
        for i in range(d):
            if self.mul(one, (1,) + (0,) * (d - 1) if i == 0 else tuple(1 if t == i else 0 for t in range(d))) != ((1,) + (0,) * (d - 1) if i == 0 else tuple(1 if t == i else 0 for t in range(d))):
                pass
        for x in self.elements():
            if self.mul(one, x) != x or self.mul(x, one) != x:
                return False
        return True


def coordinate_algebra_Fr(p, r):
    """F_p^r with coordinatewise multiplication and standard idempotent basis."""
    d = r
    mult = [[[0] * d for _ in range(d)] for _ in range(d)]
    for i in range(d):
        mult[i][i][i] = 1
    return Algebra(p, mult, name=f"F_{p}^{r}")


def multi_indices(d, n):
    """Nondecreasing tuples of length n with entries 0..d-1."""
    return list(combinations_with_replacement(range(d), n))


def distinct_perms(multiset):
    return sorted(set(permutations(multiset)))


def coeff_vector_eval(d, n, tuple_vecs, p):
    """Coefficient vector over the multi-index basis of phi(tuple_vecs).

    For a symmetric n-linear form phi = sum_m c_m e_m^*, the evaluation is
    sum_i1..in c_{sort(i1..in)} prod_k x_k[i_k].
    """
    inds = multi_indices(d, n)
    pos = {m: i for i, m in enumerate(inds)}
    out = [0] * len(inds)
    for idx in product(range(d), repeat=n):
        prodv = 1
        for k in range(n):
            v = tuple_vecs[k][idx[k]]
            if not v:
                prodv = 0
                break
            prodv = (prodv * v) % p
        if prodv:
            m = tuple(sorted(idx))
            out[pos[m]] = (out[pos[m]] + prodv) % p
    return out


def diagonal_eval_matrix(alg, n):
    """Matrix E[x][m] with P_phi(x) = sum_m E[x][m] c_m."""
    p, d = alg.p, alg.d
    inds = multi_indices(d, n)
    rows = []
    for x in alg.elements():
        rows.append(coeff_vector_eval(d, n, (x,) * n, p))
    return rows


def power_eval_matrix(alg, n):
    """Matrix T[x][k] = coefficient of e_k in x^n."""
    p, d = alg.p, alg.d
    rows = []
    for x in alg.elements():
        y = x
        for _ in range(n - 1):
            y = alg.mul(y, x)
        rows.append(list(y))
    return rows


def image_dim_in_values(T, p):
    """Dimension of the span of columns of T (values as functions of x)."""
    ncols = len(T[0]) if T else 0
    # rank of T equals rank of its columns, computed via transpose rows
    cols = [[T[i][j] for i in range(len(T))] for j in range(ncols)]
    return rank_mod(cols, len(T), p)


def rank_with_extra_column(T, extra, p):
    """Rank of [columns(T), extra]."""
    nrows = len(T)
    ncols = len(T[0]) if nrows else 0
    cols = [[T[i][j] for i in range(nrows)] for j in range(ncols)]
    cols.append(list(extra))
    return rank_mod(cols, nrows, p)


def valid_form_space_dim(alg, n):
    """Dimension of {symmetric n-linear forms phi: P_phi(x)=tau(x^n) for some tau}.

    P_phi vector lies in column space of T.  If E is the matrix of P_phi
    evaluations, the codimension of the valid coefficient space is
    rank([T | E]) - rank(T).
    """
    p = alg.p
    E = diagonal_eval_matrix(alg, n)
    T = power_eval_matrix(alg, n)
    # transpose E so that E columns are coefficient directions in value space
    D = len(E[0]) if E else 0
    Ecols = [[E[x][m] for x in range(len(E))] for m in range(D)]
    Tcols = [[T[x][k] for x in range(len(T))] for k in range(len(T[0]))]
    rT = rank_mod(Tcols, len(T), p)
    rTE = rank_mod(Tcols + Ecols, len(T), p)
    codim = rTE - rT
    return D - codim, D, rT, codim, E, T


def form_condition_fr(p, r, n, condition):
    """Set of killed multi-indices for a condition on A=F_p^r.

    Returns list of multi-indices m whose coefficient c_m must vanish.
    """
    inds = multi_indices(r, n)
    killed = []
    for m in inds:
        vals = sorted(set(m))
        if condition == "orthosymmetric":
            # killed iff multiset has at least two distinct entries
            kill = len(vals) >= 2
        elif condition.startswith("c9.3_k"):
            k = int(condition.split("_k")[1])
            # exists partition of positions into sizes k and n-k with disjoint index supports
            # equivalently partition the distinct values into two groups whose multiplicity sums are k and n-k
            kill = False
            for s in range(1, len(vals)):
                for vals_sub in combinations_with_replacement(vals, 0):
                    pass
            # enumerate subsets of values (nonempty proper)
            if len(vals) >= 2:
                for mask in range(1, (1 << len(vals)) - 1):
                    total = 0
                    for j, v in enumerate(vals):
                        if mask >> j & 1:
                            total += m.count(v)
                    if total == k or total == n - k:
                        kill = True
                        break
            if len(vals) >= 2 and not kill:
                # partition into several groups with total k is allowed via complementary unions;
                # the mask test handles all bipartitions of values
                pass
        elif condition == "c9.6":
            # one position index disjoint from all others: some value occurs exactly once
            kill = any(m.count(v) == 1 for v in vals)
        elif condition == "product_zero":
            # vanishes if product of all entries is zero: product of basis elements nonzero iff all equal
            kill = len(vals) >= 2
        elif condition == "c9.5_all":
            # union over k=1..n-1
            kill = False
            if len(vals) >= 2:
                for mask in range(1, (1 << len(vals)) - 1):
                    total = sum(m.count(v) for j, v in enumerate(vals) if mask >> j & 1)
                    if 1 <= total <= n - 1:
                        kill = True
                        break
            if len(vals) >= 2:
                kill = True  # any nonconstant multiset can be split by values
        else:
            raise ValueError(condition)
        if kill:
            killed.append(m)
    return inds, killed


def basis_of_killed_space(inds, killed_set):
    """Standard basis vectors for coefficients with killed indices set to 0."""
    return [tuple(1 if j == i else 0 for j in range(len(inds)))
            for i, m in enumerate(inds) if m not in killed_set]


def apply_E_to_coeff(E, c, p):
    return [sum(E[x][m] * c[m] for m in range(len(c))) % p for x in range(len(E))]


def in_column_space(T, vec, p):
    """Whether vec is in column space of T (T is list of rows)."""
    nrows = len(T)
    ncols = len(T[0]) if nrows else 0
    cols = [[T[i][j] for i in range(nrows)] for j in range(ncols)]
    r0 = rank_mod(cols, nrows, p)
    r1 = rank_mod(cols + [list(vec)], nrows, p)
    return r0 == r1


# ---------------------------------------------------------------------------
# General small-algebra condition rows
# ---------------------------------------------------------------------------

def zero_vec(d):
    return (0,) * d


def annihilator_basis(alg, xs):
    """Basis of {y: x y = 0 and y x = 0 for all x in xs}."""
    p, d = alg.p, alg.d
    rows = []
    for x in xs:
        # equations for x*y = 0 and y*x = 0, coefficients in y
        for side in (0, 1):
            for k in range(d):
                row = [0] * d
                for j in range(d):
                    if side == 0:  # coefficient of e_k in x * e_j
                        row[j] = sum(x[i] * alg.mult[i][j][k] for i in range(d)) % p
                    else:          # coefficient of e_k in e_j * x
                        row[j] = sum(x[i] * alg.mult[j][i][k] for i in range(d)) % p
                rows.append(row)
    return nullspace_mod(rows, d, p)


def rows_orthosymmetric(alg, n):
    """Rows for symmetric n-linear forms vanishing when a pair is Jordan-orthogonal."""
    p, d = alg.p, alg.d
    elems = alg.elements()
    basis = [tuple(1 if t == i else 0 for t in range(d)) for i in range(d)]
    rows = []
    if n == 2:
        for x in elems:
            for y in elems:
                if alg.mul(x, y) == zero_vec(d) and alg.mul(y, x) == zero_vec(d):
                    rows.append(coeff_vector_eval(d, 2, (x, y), p))
        return rows
    for x in elems:
        for y in elems:
            if alg.mul(x, y) != zero_vec(d) or alg.mul(y, x) != zero_vec(d):
                continue
            for rest in product(basis, repeat=n - 2):
                rows.append(coeff_vector_eval(d, n, (x, y) + rest, p))
    return rows


def rows_split_condition(alg, n, k):
    """Rows for condition (9.3) with fixed k: cross products zero => phi=0.

    Here 'x_i y_j = y_j x_i = 0 for all i<=k<j'.
    """
    p, d = alg.p, alg.d
    elems = alg.elements()
    basis = [tuple(1 if t == i else 0 for t in range(d)) for i in range(d)]
    rows = []
    for left in product(elems, repeat=k):
        rb = annihilator_basis(alg, left)
        if not rb:
            continue
        for right in product(rb, repeat=n - k):
            rows.append(coeff_vector_eval(d, n, left + right, p))
    return rows


def rows_product_zero(alg, n):
    """Rows for symmetric n-linear forms vanishing when x1...xn = 0."""
    p, d = alg.p, alg.d
    elems = alg.elements()
    rows = []
    for tup in product(elems, repeat=n):
        z = tup[0]
        for t in tup[1:]:
            z = alg.mul(z, t)
        if z == zero_vec(d):
            rows.append(coeff_vector_eval(d, n, tup, p))
    return rows


def analyze_condition(alg, n, rows, label=""):
    """Return dimension data for forms satisfying rows and property P in E_n.

    Returns dict with dim_condition, dim_valid, dim_intersection, fail_dim,
    witness (a coefficient vector satisfying rows not satisfying the property,
    or None), and matrices.
    """
    p = alg.p
    E = diagonal_eval_matrix(alg, n)
    T = power_eval_matrix(alg, n)
    D = len(E[0])
    nrows = len(T)
    Tcols = [[T[x][k] for x in range(nrows)] for k in range(len(T[0]))]
    rT = rank_mod(Tcols, nrows, p)
    Cbasis = nullspace_mod(rows, D, p)
    dimC = len(Cbasis)
    # image of Cbasis in value space
    Ecols = []
    for c in Cbasis:
        Ecols.append([sum(E[x][m] * c[m] for m in range(D)) % p for x in range(nrows)])
    rTC = rank_mod(Tcols + Ecols, nrows, p)
    fail_dim = rTC - rT
    dim_inter = dimC - fail_dim
    # find a witness among basis vectors
    witness = None
    for c, v in zip(Cbasis, Ecols):
        if not in_column_space(T, v, p):
            witness = c
            break
    # else a combination may still fail while each basis is in col T? No:
    # if each basis vector is in col T then all combinations are.
    return {
        "label": label, "dim_condition": dimC, "dim_valid_forms": D + rT - rank_mod(Tcols + [[E[x][m] for x in range(nrows)] for m in range(D)], nrows, p),
        "dim_intersection": dim_inter, "fail_dim": fail_dim,
        "witness": witness, "E": E, "T": T, "Cbasis": Cbasis,
        "D": D, "rT": rT,
    }


def eval_phi_coeff(alg, n, c, tuple_vecs):
    """Evaluate a coefficient vector c on a tuple."""
    p, d = alg.p, alg.d
    v = coeff_vector_eval(d, n, tuple_vecs, p)
    return sum(v[i] * c[i] for i in range(len(c))) % p
