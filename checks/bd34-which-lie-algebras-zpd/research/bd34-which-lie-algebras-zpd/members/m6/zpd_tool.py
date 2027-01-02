#!/usr/bin/env python3
"""Exact linear algebra for finite-dimensional Lie algebras over Q and F_p.

No floating point, no randomized checks.  Everything is exact Fraction or
modular arithmetic.  Used by check_bd34_structural.py.
"""
from fractions import Fraction
from itertools import combinations

class Field:
    def __init__(self, p=0):
        # p == 0 means Q; p > 1 prime means F_p
        self.p = p
    def zero(self): return Fraction(0) if self.p == 0 else 0
    def one(self): return Fraction(1) if self.p == 0 else 1
    def norm(self, x):
        if self.p == 0:
            return Fraction(x)
        return int(x) % self.p
    def add(self, a, b):
        if self.p == 0: return a + b
        return (a + b) % self.p
    def sub(self, a, b):
        if self.p == 0: return a - b
        return (a - b) % self.p
    def mul(self, a, b):
        if self.p == 0: return a * b
        return (a * b) % self.p
    def inv(self, a):
        if self.p == 0:
            return Fraction(1, 1) / a
        return pow(a % self.p, self.p - 2, self.p)
    def iszero(self, a):
        if self.p == 0: return a == 0
        return a % self.p == 0
    def eq(self, a, b):
        return self.sub(a, b) == self.zero()
    def scal(self, c, a):
        return self.mul(c, a)

def vec(F, arr):
    return [F.norm(x) for x in arr]

def vadd(F, a, b):
    return [F.add(x, y) for x, y in zip(a, b)]

def vsub(F, a, b):
    return [F.sub(x, y) for x, y in zip(a, b)]

def vscale(F, c, a):
    return [F.mul(c, x) for x in a]

def vzero(F, n):
    return [F.zero()] * n

def rref(F, rows, ncols=None):
    """Return (rref rows, pivot columns).  Rows are lists."""
    if not rows:
        return [], []
    A = [list(r) for r in rows]
    if ncols is None:
        ncols = len(A[0])
    pivots = []
    r = 0
    for c in range(ncols):
        # find nonzero pivot
        piv = None
        for i in range(r, len(A)):
            if not F.iszero(A[i][c]):
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = F.inv(A[r][c])
        A[r] = [F.mul(inv, x) for x in A[r]]
        for i in range(len(A)):
            if i != r and not F.iszero(A[i][c]):
                f = A[i][c]
                A[i] = [F.sub(x, F.mul(f, y)) for x, y in zip(A[i], A[r])]
        pivots.append(c)
        r += 1
        if r == len(A):
            break
    return A, pivots

def rank(F, rows, ncols=None):
    _, piv = rref(F, rows, ncols)
    return len(piv)

def nullspace(F, A, ncols):
    """Basis of {x in F^ncols : A x = 0}.  A is list of rows."""
    if not A:
        # standard basis
        out = []
        for j in range(ncols):
            v = vzero(F, ncols); v[j] = F.one(); out.append(v)
        return out
    R, piv = rref(F, A, ncols)
    pivset = set(piv)
    free = [j for j in range(ncols) if j not in pivset]
    basis = []
    for f in free:
        v = vzero(F, ncols)
        v[f] = F.one()
        for row, pc in zip(R, piv):
            # pivot variable = - row[f]
            v[pc] = F.sub(F.zero(), row[f])
        basis.append(v)
    return basis

def span_basis(F, vectors, n):
    """Return a basis (subset of reduced rows) of the span."""
    if not vectors:
        return []
    R, piv = rref(F, vectors, n)
    return [row for row, pc in zip(R, piv)]

def in_span(F, v, basis, n):
    """Whether v is in span of basis; exact."""
    if not basis:
        return all(F.iszero(x) for x in v)
    # solve coefficients via augmented system (columns basis)^T?  Use rank.
    rows = [[basis[j][i] for j in range(len(basis))] for i in range(n)]
    # check rank of rows equals rank with v appended as an extra column
    rows2 = [r + [v[i]] for i, r in enumerate(rows)]
    r1 = rank(F, rows, len(basis))
    r2 = rank(F, rows2, len(basis) + 1)
    return r1 == r2

class LieAlgebra:
    """Structure constants: bracket[i][j] is list length n, for i,j in 0..n-1."""
    def __init__(self, F, n, bracket):
        self.F = F
        self.n = n
        self.bracket = [[vec(F, bracket[i][j]) for j in range(n)] for i in range(n)]
        self.check()

    def br(self, i, j):
        return self.bracket[i][j]

    def br_vec(self, v, w):
        F = self.F; n = self.n
        out = vzero(F, n)
        for i in range(n):
            if F.iszero(v[i]): continue
            for j in range(n):
                if F.iszero(w[j]): continue
                c = F.mul(v[i], w[j])
                out = vadd(F, out, vscale(F, c, self.bracket[i][j]))
        return out

    def check(self):
        F = self.F; n = self.n
        for i in range(n):
            for j in range(n):
                # antisymmetry
                if not all(F.add(self.br(i,j)[k], self.br(j,i)[k]) == F.zero() for k in range(n)):
                    raise ValueError(f"antisymmetry fails at {i},{j}")
        # Jacobi
        for i in range(n):
            for j in range(n):
                for k in range(n):
                    s = vzero(F, n)
                    s = vadd(F, s, self.br_vec(self.br(i,j), vec(F, [1 if t==k else 0 for t in range(n)])))
                    s = vadd(F, s, self.br_vec(self.br(j,k), vec(F, [1 if t==i else 0 for t in range(n)])))
                    s = vadd(F, s, self.br_vec(self.br(k,i), vec(F, [1 if t==j else 0 for t in range(n)])))
                    if not all(F.iszero(x) for x in s):
                        raise ValueError(f"Jacobi fails at {i},{j},{k}: {s}")

    def pair_indices(self):
        return list(combinations(range(self.n), 2))

    def wedge_coords(self, v, w):
        """Coordinates of v wedge w in the standard basis e_i wedge e_j (i<j)."""
        F = self.F
        coords = []
        for i, j in self.pair_indices():
            coords.append(F.sub(F.mul(v[i], w[j]), F.mul(v[j], w[i])))
        return coords

    def bracket_matrix_columns(self):
        """Matrix (n x C(n,2)) whose column (i,j) is [e_i,e_j]."""
        cols = []
        for i, j in self.pair_indices():
            cols.append(self.br(i, j))
        # transposed rows
        n = self.n
        rows = [[cols[c][r] for c in range(len(cols))] for r in range(n)]
        return rows, cols

    def Mprime_basis(self):
        """Basis in wedge coordinates of ker(Lambda^2 L -> [L,L])."""
        F = self.F
        rows, cols = self.bracket_matrix_columns()
        m = len(cols)
        ns = nullspace(F, rows, m)
        return ns  # coordinate vectors in standard wedge basis

    def derived_basis(self):
        F = self.F
        rows, cols = self.bracket_matrix_columns()
        return span_basis(F, cols, self.n)

    def center_basis(self):
        F = self.F; n = self.n
        # x = sum c_i e_i central iff sum_i c_i [e_i,e_j]=0 all j
        eqs = []
        for j in range(n):
            for k in range(n):
                eqs.append([self.br(i, j)[k] for i in range(n)])
        return nullspace(F, eqs, n)

    def span_Kprime(self):
        """Exact span of commuting wedges.  Only use for finite fields!"""
        F = self.F; n = self.n
        assert F.p != 0, "span_Kprime enumerates all vectors; finite fields only"
        p = F.p
        vecs = []
        # enumerate all vectors
        allv = []
        def rec(cur, idx):
            if idx == n:
                allv.append(list(cur)); return
            for a in range(p):
                cur.append(a); rec(cur, idx+1); cur.pop()
        rec([], 0)
        basis = []  # maintain row echelon basis in wedge coords
        m = len(self.pair_indices())
        for idx_a, v in enumerate(allv):
            for w in allv[idx_a+1:]:
                if all(F.iszero(x) for x in self.br_vec(v, w)):
                    wd = self.wedge_coords(v, w)
                    # add to basis
                    basis = span_basis(F, basis + [wd], m)
        return basis

    def cohomology_H2_dim(self):
        """dim H^2(L,F) over the base field (finite dim, any field)."""
        F = self.F; n = self.n
        pairs = self.pair_indices()
        pidx = {pair: c for c, pair in enumerate(pairs)}
        m = len(pairs)
        # d1: C^1 -> C^2: (d tau)(e_i,e_j) = tau([e_i,e_j])
        # rows indexed pairs, columns tau_j
        rows_d1 = []
        for i, j in pairs:
            row = []
            for r in range(n):
                # tau_r([e_i,e_j]) = coefficient of e_r in bracket
                row.append(self.br(i,j)[r])
            rows_d1.append(row)
        rank_d1 = rank(F, rows_d1, n)
        # d2: C^2 -> C^3; columns indexed pairs, rows triples i<j<k.
        # (d phi)(x,y,z) = - phi([x,y],z) + phi([x,z],y) - phi([y,z],x)
        # For basis triple (i,j,k), use values of phi on pairs.
        triples = list(combinations(range(n), 3))
        rows_d2 = []
        for i, j, k in triples:
            row = [F.zero()] * m
            # helper add phi([u,v], w) coefficient
            def add_term(coeff, u, v, w):
                # compute [e_u,e_v] vector, then sum_r br(u,v)[r] * phi(e_r, e_w)
                br = self.br(u, v)
                for r in range(n):
                    c = br[r]
                    if F.iszero(c): continue
                    if r == w: continue
                    a, b = (r, w) if r < w else (w, r)
                    sign = 1 if r < w else -1
                    col = pidx[(a, b)]
                    val = F.mul(coeff, c)
                    if sign == -1:
                        val = F.sub(F.zero(), val)
                    row[col] = F.add(row[col], val)
            # -phi([i,j],k) + phi([i,k],j) - phi([j,k],i)
            # note formula signs (Cartan differential: -phi([x,y],z)+phi([x,z],y)-phi([y,z],x))
            add_term(F.one(), i, j, k)   # stores +phi([i,j],k); negate below
            row = [F.sub(F.zero(), x) for x in row]
            # add + phi([i,k], j)
            tmp = [F.zero()] * m
            # inline call on zero row
            # We'll write a local helper returning vector.
            def term_vec(coeff, u, v, w):
                rr = [F.zero()] * m
                br = self.br(u, v)
                for r in range(n):
                    c = br[r]
                    if F.iszero(c): continue
                    if r == w: continue
                    a, b = (r, w) if r < w else (w, r)
                    sign = 1 if r < w else -1
                    col = pidx[(a, b)]
                    val = F.mul(coeff, c)
                    if sign == -1: val = F.sub(F.zero(), val)
                    rr[col] = F.add(rr[col], val)
                return rr
            row = term_vec(F.sub(F.zero(), F.one()), i, j, k)
            row = vadd(F, row, term_vec(F.one(), i, k, j))
            row = vadd(F, row, term_vec(F.sub(F.zero(), F.one()), j, k, i))
            rows_d2.append(row)
        rank_d2 = rank(F, rows_d2, m)
        dim_ker_d2 = m - rank_d2
        return dim_ker_d2 - rank_d1

    def dim_derived(self):
        return len(self.derived_basis())
