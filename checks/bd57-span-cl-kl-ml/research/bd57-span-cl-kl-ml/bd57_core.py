#!/usr/bin/env python3
"""Exact linear algebra for BD-57 (span C_L, span K_L, M_L).

Works over Q (p=0) and prime fields F_p (p prime) using Fraction/int modular
arithmetic only.  No floating point, no randomness.

A Lie algebra is given by its dimension n and an n x n x n array of structure
constants: br[i][j][k] is the coefficient of e_k in [e_i,e_j].
"""
from fractions import Fraction


class Field:
    def __init__(self, p):
        # p == 0 means Q
        self.p = p

    def norm(self, a):
        if isinstance(a, Fraction):
            a = a
        else:
            a = Fraction(a)
        if self.p == 0:
            return a
        # integer mod p
        if a.denominator % self.p == 0:
            raise ZeroDivisionError("denominator divisible by p")
        return (a.numerator % self.p) * pow(a.denominator % self.p, -1, self.p) % self.p

    def zero(self):
        return Fraction(0) if self.p == 0 else 0

    def one(self):
        return Fraction(1) if self.p == 0 else 1

    def iszero(self, a):
        if self.p == 0:
            return a == 0
        return a % self.p == 0

    def add(self, a, b):
        if self.p == 0:
            return a + b
        return (a + b) % self.p

    def sub(self, a, b):
        if self.p == 0:
            return a - b
        return (a - b) % self.p

    def mul(self, a, b):
        if self.p == 0:
            return a * b
        return (a * b) % self.p

    def neg(self, a):
        if self.p == 0:
            return -a
        return (-a) % self.p

    def inv(self, a):
        if self.p == 0:
            return Fraction(1, 1) / a
        return pow(a % self.p, -1, self.p)

    def elt(self, a):
        """Convert integer/rational literal to field element."""
        if self.p == 0:
            return Fraction(a)
        if isinstance(a, Fraction):
            return self.norm(a)
        return a % self.p

    def values(self):
        """A deterministic grid S of field elements.
        For Q: {0,1,...,n} chosen by caller (n+1 elements).
        For F_p: all elements if p <= n, else caller chooses first n+1 elements.
        """
        raise NotImplementedError


def vzero(F, n):
    return [F.zero() for _ in range(n)]


def vadd(F, a, b):
    return [F.add(x, y) for x, y in zip(a, b)]


def vsub(F, a, b):
    return [F.sub(x, y) for x, y in zip(a, b)]


def vscale(F, c, a):
    return [F.mul(c, x) for x in a]


def rank_matrix(F, rows, ncols=None):
    """Exact rank by row reduction; rows is a list of lists (same length)."""
    if not rows:
        return 0
    if ncols is None:
        ncols = len(rows[0])
    M = [list(r) for r in rows]
    m = len(M)
    rank = 0
    for col in range(ncols):
        piv = None
        for r in range(rank, m):
            if not F.iszero(M[r][col]):
                piv = r
                break
        if piv is None:
            continue
        M[rank], M[piv] = M[piv], M[rank]
        invp = F.inv(M[rank][col])
        M[rank] = [F.mul(invp, x) for x in M[rank]]
        for r in range(m):
            if r != rank and not F.iszero(M[r][col]):
                factor = M[r][col]
                M[r] = [F.sub(M[r][c], F.mul(factor, M[rank][c])) for c in range(ncols)]
        rank += 1
        if rank == m:
            break
    return rank


def rref_basis(F, rows, ncols):
    """Return a basis (list of rows) of the row span, in RREF."""
    M = [list(r) for r in rows]
    m = len(M)
    pivcols = []
    r = 0
    for col in range(ncols):
        piv = None
        for i in range(r, m):
            if not F.iszero(M[i][col]):
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        invp = F.inv(M[r][col])
        M[r] = [F.mul(invp, x) for x in M[r]]
        for i in range(m):
            if i != r and not F.iszero(M[i][col]):
                f = M[i][col]
                M[i] = [F.sub(M[i][c], F.mul(f, M[r][c])) for c in range(ncols)]
        pivcols.append(col)
        r += 1
        if r == m:
            break
    # All elimination is complete; the first r rows are in RREF.
    return M[:r], pivcols


def nullspace(F, rows, ncols):
    """Basis of {x: A x = 0} for A with given rows."""
    basis, pivcols = rref_basis(F, rows, ncols)
    pivset = set(pivcols)
    free = [c for c in range(ncols) if c not in pivset]
    out = []
    for f in free:
        v = [F.zero() for _ in range(ncols)]
        v[f] = F.one()
        for row, c in zip(basis, pivcols):
            v[c] = F.neg(row[f])
        out.append(v)
    return out


def span_dim(F, vectors, ncols):
    return len(rref_basis(F, vectors, ncols)[0])


def in_span(F, vec, basis, pivcols, ncols):
    """Test membership of vec in span of basis in RREF."""
    w = list(vec)
    for row, c in zip(basis, pivcols):
        if not F.iszero(w[c]):
            f = w[c]
            w = [F.sub(w[i], F.mul(f, row[i])) for i in range(ncols)]
    return all(F.iszero(x) for x in w)


class LieAlgebra:
    def __init__(self, F, n, br):
        self.F = F
        self.n = n
        self.br = br  # br[i][j][k]

    def bracket(self, i, j):
        return self.br[i][j]

    def br_vec(self, x, y):
        F = self.F
        n = self.n
        out = [F.zero() for _ in range(n)]
        for i in range(n):
            if F.iszero(x[i]):
                continue
            for j in range(n):
                if F.iszero(y[j]):
                    continue
                c = F.mul(x[i], y[j])
                bij = self.br[i][j]
                for k in range(n):
                    if not F.iszero(bij[k]):
                        out[k] = F.add(out[k], F.mul(c, bij[k]))
        return out

    def is_lie(self):
        F = self.F
        n = self.n
        # skew symmetry
        for i in range(n):
            for j in range(n):
                for k in range(n):
                    if F.add(self.br[i][j][k], self.br[j][i][k]) != F.zero():
                        return False
        # Jacobi on basis triples
        for i in range(n):
            for j in range(n):
                for l in range(n):
                    # [[ei,ej],el]+[[ej,el],ei]+[[el,ei],ej]
                    s = [F.zero() for _ in range(n)]
                    for term in ((i, j, l), (j, l, i), (l, i, j)):
                        a, b, c = term
                        v = self.br[a][b]
                        for t in range(n):
                            if F.iszero(v[t]):
                                continue
                            w = self.br[t][c]
                            for k in range(n):
                                if not F.iszero(w[k]):
                                    s[k] = F.add(s[k], F.mul(v[t], w[k]))
                    if any(not F.iszero(x) for x in s):
                        return False
        return True

    # ---- tensor coordinates: index i*n + j for e_i tensor e_j ----
    def bracket_map_matrix(self):
        """Matrix of b: L tensor L -> L, rows indexed by output k."""
        F = self.F
        n = self.n
        rows = []
        for k in range(n):
            row = [F.zero() for _ in range(n * n)]
            for i in range(n):
                for j in range(n):
                    row[i * n + j] = self.br[i][j][k]
            rows.append(row)
        return rows

    def M_basis(self):
        F = self.F
        n = self.n
        ker = nullspace(F, self.bracket_map_matrix(), n * n)
        return ker

    def C_basis(self):
        """Basis of span C_L (as defined in Remark 2.4)."""
        F = self.F
        n = self.n
        vecs = []
        # x tensor y + y tensor x for basis x,y (bilinear in x,y, so basis pairs suffice;
        # x=y gives 2 e_i tensor e_i, which is 0 in char 2 and covered in char !=2)
        for i in range(n):
            for j in range(i, n):
                v = [F.zero() for _ in range(n * n)]
                if i == j:
                    v[i * n + i] = F.elt(2)
                else:
                    v[i * n + j] = F.one()
                    v[j * n + i] = F.one()
                vecs.append(v)
        # Jacobi tensors J(e_i,e_j,e_l): trilinear, basis triples suffice
        for i in range(n):
            for j in range(n):
                for l in range(n):
                    v = [F.zero() for _ in range(n * n)]
                    # [ei,ej] tensor e_l
                    for t in range(n):
                        c = self.br[i][j][t]
                        if not F.iszero(c):
                            v[t * n + l] = F.add(v[t * n + l], c)
                    # [el,ei] tensor e_j
                    for t in range(n):
                        c = self.br[l][i][t]
                        if not F.iszero(c):
                            v[t * n + j] = F.add(v[t * n + j], c)
                    # [ej,el] tensor e_i
                    for t in range(n):
                        c = self.br[j][l][t]
                        if not F.iszero(c):
                            v[t * n + i] = F.add(v[t * n + i], c)
                    vecs.append(v)
        return rref_basis(F, vecs, n * n)[0]

    def Cplus_basis(self):
        """Basis of C_L^+ = span C_L + span{x tensor x}."""
        F = self.F
        n = self.n
        vecs = list(self.C_basis())
        for i in range(n):
            v = [F.zero() for _ in range(n * n)]
            v[i * n + i] = F.one()
            vecs.append(v)
        return rref_basis(F, vecs, n * n)[0]

    def sym2_basis(self):
        F = self.F
        n = self.n
        vecs = []
        for i in range(n):
            for j in range(i, n):
                v = [F.zero() for _ in range(n * n)]
                if i == j:
                    v[i * n + i] = F.one()
                else:
                    v[i * n + j] = F.one()
                    v[j * n + i] = F.one()
                vecs.append(v)
        return rref_basis(F, vecs, n * n)[0]

    def grid(self):
        """Deterministic grid S of field elements for the span-K computation:
        n+1 distinct elements if |F| > n, otherwise all elements of F."""
        F = self.F
        n = self.n
        if F.p == 0:
            return [F.elt(i) for i in range(n + 1)]
        p = F.p
        if p <= n:
            return [F.elt(i) for i in range(p)]
        return [F.elt(i) for i in range(n + 1)]

    def K_span_basis(self, grid_vectors=None, mode='tensor'):
        """Exact basis of span K_L (mode='tensor') or of K'_L (mode='wedge'),
        via sum over grid points x of x tensor ker(ad x) (resp. x wedge ker(ad x)).

        The grid lemma (BD-34 Theorem A / BD-57 report Lemma) guarantees this
        equals the full span for every finite-dimensional Lie algebra over F.
        For finite fields with p <= n the grid is all of F (so exact trivially).
        """
        F = self.F
        n = self.n
        S = self.grid() if grid_vectors is None else grid_vectors
        # index all grid vectors
        vecs = []
        if mode == 'tensor':
            N = n * n
        elif mode == 'wedge':
            pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
            pidx = {p: t for t, p in enumerate(pairs)}
            N = len(pairs)
        else:
            raise ValueError(mode)

        def ad_rows(x):
            # matrix of ad_x: y -> [x,y], n rows (output coord) x n cols (y coord)
            rows = [[F.zero()] * n for _ in range(n)]
            for i in range(n):
                if F.iszero(x[i]):
                    continue
                for j in range(n):
                    # column j: [x, e_j] = sum_i x_i br[i][j]
                    for k in range(n):
                        c = self.br[i][j][k]
                        if not F.iszero(c):
                            rows[k][j] = F.add(rows[k][j], F.mul(x[i], c))
            return rows

        # enumerate grid vectors (cartesian product |S|^n)
        def rec(cur, idx):
            if idx == n:
                x = list(cur)
                # x tensor y for y in ker ad_x
                ker = nullspace(F, ad_rows(x), n)
                for y in ker:
                    if mode == 'tensor':
                        v = [F.zero()] * (n * n)
                        for i in range(n):
                            if F.iszero(x[i]):
                                continue
                            for j in range(n):
                                if not F.iszero(y[j]):
                                    v[i * n + j] = F.add(v[i * n + j], F.mul(x[i], y[j]))
                        vecs.append(v)
                    else:
                        v = [F.zero()] * N
                        for (i, j), t in pidx.items():
                            val = F.sub(F.mul(x[i], y[j]), F.mul(x[j], y[i]))
                            if not F.iszero(val):
                                v[t] = val
                        vecs.append(v)
                return
            for a in S:
                cur.append(a)
                rec(cur, idx + 1)
                cur.pop()
        rec([], 0)
        return rref_basis(F, vecs, N)[0]

    def exterior_d1_d2(self):
        """Return dim Z_2 (ker d1), dim B_2 (im d2), and an independent rank check.
        Basis of Lambda^2 L: (i,j), i<j.  d1(e_i^e_j)=[e_i,e_j].
        d2(e_i^e_j^e_l) = [e_i,e_j]^e_l + [e_j,e_l]^e_i + [e_l,e_i]^e_j.
        """
        F = self.F
        n = self.n
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        pidx = {p: t for t, p in enumerate(pairs)}
        N = len(pairs)
        # d1 matrix: n rows x N cols
        d1 = [[F.zero()] * N for _ in range(n)]
        for (i, j), t in pidx.items():
            for k in range(n):
                c = self.br[i][j][k]
                if not F.iszero(c):
                    d1[k][t] = c
        r1 = rank_matrix(F, d1, N)
        dimZ2 = N - r1
        # d2 columns: for each triple i<j<l
        cols = []
        for i in range(n):
            for j in range(i + 1, n):
                for l in range(j + 1, n):
                    v = [F.zero()] * N
                    # [ei,ej]^e_l
                    for t in range(n):
                        c = self.br[i][j][t]
                        if F.iszero(c):
                            continue
                        if t != l:
                            a, b = (t, l) if t < l else (l, t)
                            sgn = 1 if t < l else -1
                            v[pidx[(a, b)]] = F.add(v[pidx[(a, b)]], F.mul(c, F.elt(sgn)))
                    # [ej,el]^e_i
                    for t in range(n):
                        c = self.br[j][l][t]
                        if F.iszero(c):
                            continue
                        if t != i:
                            a, b = (t, i) if t < i else (i, t)
                            sgn = 1 if t < i else -1
                            v[pidx[(a, b)]] = F.add(v[pidx[(a, b)]], F.mul(c, F.elt(sgn)))
                    # [el,ei]^e_j
                    for t in range(n):
                        c = self.br[l][i][t]
                        if F.iszero(c):
                            continue
                        if t != j:
                            a, b = (t, j) if t < j else (j, t)
                            sgn = 1 if t < j else -1
                            v[pidx[(a, b)]] = F.add(v[pidx[(a, b)]], F.mul(c, F.elt(sgn)))
                    cols.append(v)
        # rank of d2 = rank of matrix whose rows are cols (same rank)
        r2 = rank_matrix(F, cols, N) if cols else 0
        return dimZ2, r2, r1, N

    def exterior_subspaces(self):
        """Return bases of Z_2, B_2, K'_L in Lambda^2 coordinates (i<j)."""
        F = self.F
        n = self.n
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        pidx = {p: t for t, p in enumerate(pairs)}
        N = len(pairs)
        # d1 matrix n x N
        d1 = [[F.zero()] * N for _ in range(n)]
        for (i, j), t in pidx.items():
            for k in range(n):
                c = self.br[i][j][k]
                if not F.iszero(c):
                    d1[k][t] = c
        Z2 = nullspace(F, d1, N)
        # d2 columns
        cols = []
        for i in range(n):
            for j in range(i + 1, n):
                for l in range(j + 1, n):
                    v = [F.zero()] * N
                    for a, b, c_pair in ((i, j, l), (j, l, i), (l, i, j)):
                        for t in range(n):
                            c = self.br[a][b][t]
                            if F.iszero(c):
                                continue
                            if t != c_pair:
                                u, w = (t, c_pair) if t < c_pair else (c_pair, t)
                                sgn = 1 if t < c_pair else -1
                                v[pidx[(u, w)]] = F.add(v[pidx[(u, w)]], F.mul(c, F.elt(sgn)))
                    cols.append(v)
        B2 = rref_basis(F, cols, N)[0] if cols else []
        Kp = self.K_span_basis(mode='wedge')
        return Z2, B2, Kp, N

    def invariants(self):
        F = self.F
        n = self.n
        M = self.M_basis()
        C = self.C_basis()
        Cp = self.Cplus_basis()
        K = self.K_span_basis(mode='tensor')
        S2 = self.sym2_basis()
        Kp = self.K_span_basis(mode='wedge')
        Z2, B2, Kp2, N = self.exterior_subspaces()
        dimM = len(M)
        dimC = len(C)
        dimCp = len(Cp)
        dimK = len(K)
        dimS2 = len(S2)
        dimKp = len(Kp)
        dimB2 = len(B2)
        dimZ2 = len(Z2)
        # intersection / sum of B2 and Kp inside Lambda^2
        if dimB2 == 0 and dimKp == 0:
            dimIntersect = 0
            dimSum = 0
        else:
            combined = rref_basis(F, B2 + Kp, N)[0]
            dimSum = len(combined)
            dimIntersect = dimB2 + dimKp - dimSum
        dimDerived = rank_matrix(F, self.bracket_map_matrix(), n * n)
        dimCKsum = len(rref_basis(F, C + K, n * n)[0])
        dimCpKsum = len(rref_basis(F, Cp + K, n * n)[0])
        return {
            'n': n,
            'dim_B2': dimB2,
            'dim_C': dimC,
            'dim_Cplus': dimCp,
            'dim_H2': dimZ2 - dimB2,
            'dim_Kprime': dimKp,
            'dim_M': dimM,
            'dim_spanK': dimK,
            'dim_Sym2': dimS2,
            'dim_Z2': dimZ2,
            'dim_B2_intersect_Kprime': dimIntersect,
            'dim_B2_plus_Kprime': dimSum,
            'codim_B2_plus_Kprime_in_Z2': dimZ2 - dimSum,
            'B2_subset_Kprime': dimIntersect == dimB2,
            'Kprime_subset_B2': dimIntersect == dimKp,
            'centrally_closed': dimZ2 == dimB2,
            'zpd': dimK == dimM,
            'dim_M_minus_Cplus': dimM - dimCp,
            'dim_M_minus_spanK': dimM - dimK,
            'dim_Cplus_plus_spanK': dimS2 + dimSum,
            'dim_Cplus_intersect_spanK': dimS2 + dimIntersect,
            'Cplus_plus_spanK_eq_M': dimS2 + dimSum == dimM,
            'dim_derived': dimDerived,
            'dim_C_plus_spanK': dimCKsum,
            'dim_Cplus_plus_spanK_direct': dimCpKsum,
            'C_plus_spanK_eq_M': dimCKsum == dimM,
        }


def make_lie(n, brackets, p):
    """brackets: list of (i, j, coeff) meaning [e_i,e_j]=coeff*e_k?  Use
    list (i,j,k,coeff) meaning [e_i,e_j] += coeff e_k; skew completion."""
    F = Field(p)
    br = [[[F.zero() for _ in range(n)] for _ in range(n)] for _ in range(n)]
    for (i, j, k, c) in brackets:
        cc = F.elt(c)
        br[i][j][k] = F.add(br[i][j][k], cc)
        br[j][i][k] = F.sub(br[j][i][k], cc)
    return LieAlgebra(F, n, br)
