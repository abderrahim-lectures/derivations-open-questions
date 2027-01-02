#!/usr/bin/env python3
"""Exact linear algebra over prime fields and finite-dimensional algebra f-derivation spaces.

All arithmetic is integer arithmetic reduced modulo a prime.  No floating point,
no randomized choices.
"""
from __future__ import annotations
from itertools import product, permutations
from typing import Dict, List, Sequence, Tuple


def inv(a: int, p: int) -> int:
    a %= p
    if a == 0:
        raise ZeroDivisionError("inverse of zero")
    return pow(a, p - 2, p)


def vec_add(a: Sequence[int], b: Sequence[int], p: int) -> Tuple[int, ...]:
    return tuple((x + y) % p for x, y in zip(a, b))


def vec_scale(a: Sequence[int], c: int, p: int) -> Tuple[int, ...]:
    c %= p
    return tuple((x * c) % p for x in a)


def vec_add_scaled_inplace(a: List[int], b: Sequence[int], c: int, p: int) -> None:
    c %= p
    for i, y in enumerate(b):
        a[i] = (a[i] + c * y) % p


def rref(matrix: Sequence[Sequence[int]], p: int, ncols: int) -> Tuple[List[List[int]], List[int]]:
    """Return RREF rows and pivot columns over F_p."""
    rows = [[x % p for x in row] for row in matrix if any(x % p for x in row)]
    pivots: List[int] = []
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, len(rows)):
            if rows[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        s = inv(rows[r][c], p)
        rows[r] = [(x * s) % p for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c]:
                f = rows[i][c]
                rows[i] = [(rows[i][j] - f * rows[r][j]) % p for j in range(ncols)]
        pivots.append(c)
        r += 1
        if r == len(rows):
            break
    return rows[:r], pivots


def nullspace_basis(matrix: Sequence[Sequence[int]], p: int, ncols: int) -> List[List[int]]:
    """Return a basis of {x in F_p^ncols : matrix x = 0}."""
    rows, pivots = rref(matrix, p, ncols)
    pivset = set(pivots)
    free = [j for j in range(ncols) if j not in pivset]
    basis: List[List[int]] = []
    for f in free:
        x = [0] * ncols
        x[f] = 1
        for row, pc in zip(rows, pivots):
            x[pc] = (-row[f]) % p
        basis.append(x)
    return basis


def span_basis(vectors: Sequence[Sequence[int]], p: int, ncols: int | None = None) -> List[List[int]]:
    if not vectors:
        return []
    if ncols is None:
        ncols = len(vectors[0])
    rows, _ = rref(vectors, p, ncols)
    return rows


def span_dimension(vectors: Sequence[Sequence[int]], p: int, ncols: int | None = None) -> int:
    return len(span_basis(vectors, p, ncols))


def in_span(v: Sequence[int], basis_rref: Sequence[Sequence[int]], p: int, ncols: int | None = None) -> bool:
    """Membership test using RREF basis of rows."""
    if all(x % p == 0 for x in v):
        return True
    if ncols is None:
        ncols = len(v)
    if not basis_rref:
        return False
    # solve coefficients via pivot columns (RREF rows are linearly independent in RREF)
    # Compute pivot cols again from structure
    pivs = []
    for row in basis_rref:
        for j, x in enumerate(row[:ncols]):
            if x % p:
                pivs.append(j)
                break
    # eliminate v using rows at pivots
    w = [x % p for x in v]
    for row, pc in zip(basis_rref, pivs):
        coeff = w[pc] % p
        if coeff:
            for j in range(ncols):
                w[j] = (w[j] - coeff * row[j]) % p
    return all(x % p == 0 for x in w)


class FiniteAlgebra:
    """Finite-dimensional unital associative algebra over F_p with a structure-constant basis."""

    def __init__(self, p: int, dim: int, mult: List[List[Tuple[int, ...]]], unit: Tuple[int, ...], name: str = ""):
        self.p = p
        self.dim = dim
        self.mult = mult  # mult[i][j][k] coefficient of e_k in e_i e_j
        self.unit = tuple(x % p for x in unit)
        self.name = name

    def mul(self, a: Sequence[int], b: Sequence[int]) -> Tuple[int, ...]:
        p, d = self.p, self.dim
        out = [0] * d
        for i, ai in enumerate(a):
            if ai % p == 0:
                continue
            for j, bj in enumerate(b):
                if bj % p == 0:
                    continue
                c = (ai * bj) % p
                row = self.mult[i][j]
                for k in range(d):
                    if row[k]:
                        out[k] = (out[k] + c * row[k]) % p
        return tuple(out)

    def basis(self) -> List[Tuple[int, ...]]:
        return [tuple(1 if k == i else 0 for k in range(self.dim)) for i in range(self.dim)]

    def center_basis(self) -> List[List[int]]:
        p, d = self.p, self.dim
        basis = self.basis()
        constraints: List[List[int]] = []
        for x in basis:
            for i in range(d):
                # z e_i - e_i z = 0
                row = [0] * d
                # z = sum_r z_r e_r; coefficient of e_k in z*e_i is sum_r z_r mult[r][i][k]
                for r in range(d):
                    val = 0
                    for k in range(d):
                        pos = self.mult[r][i][k]
                        neg = self.mult[i][r][k]
                        if pos or neg:
                            # We need one row per output coordinate; cannot combine k.
                            pass
                    # handled below per k
                # build d rows
                for k in range(d):
                    rr = [0] * d
                    for r in range(d):
                        rr[r] = (self.mult[r][i][k] - self.mult[i][r][k]) % p
                    constraints.append(rr)
        return nullspace_basis(constraints, p, d)

    def derivation_space_vectors(self) -> List[List[int]]:
        """Return basis of Der(A) as flattened n x n matrices (var index i*n+j = j-th coord of d(e_i))."""
        p, d = self.p, self.dim
        nvar = d * d
        rows: List[List[int]] = []
        for i in range(d):
            for j in range(d):
                # d(e_i e_j) = d(e_i)e_j + e_i d(e_j)
                prod_ij = self.mult[i][j]
                # left: d(sum_k prod_ij[k] e_k) -> var (k, outcoord t) coeff prod_ij[k]
                # Build per output coordinate t
                for t in range(d):
                    row = [0] * nvar
                    for k in range(d):
                        if prod_ij[k]:
                            row[k * d + t] = (row[k * d + t] + prod_ij[k]) % p
                    # right 1: d(e_i)*e_j. d(e_i)=sum_q M[i,q] e_q; times e_j -> sum_q M[i,q] sum_t mult[q][j][t] e_t
                    for q in range(d):
                        ct = self.mult[q][j][t]
                        if ct:
                            row[i * d + q] = (row[i * d + q] - ct) % p
                    # right 2: e_i*d(e_j): d(e_j)=sum_q M[j,q]e_q
                    for q in range(d):
                        ct = self.mult[i][q][t]
                        if ct:
                            row[j * d + q] = (row[j * d + q] - ct) % p
                    if any(row):
                        rows.append(row)
        return nullspace_basis(rows, p, nvar)

    def eval_poly_basis_tuples(self, coeffs: Dict[Tuple[int, ...], int], degree: int) -> Dict[Tuple[int, ...], Tuple[int, ...]]:
        """Evaluate multilinear f on all basis tuples; coeffs keyed by permutation tuple of 0..degree-1."""
        p, d = self.p, self.dim
        perms = list(coeffs.keys())
        vals: Dict[Tuple[int, ...], Tuple[int, ...]] = {}
        basis = self.basis()
        for tup in product(range(d), repeat=degree):
            acc = [0] * d
            for sigma in perms:
                c = coeffs[sigma] % p
                if c == 0:
                    continue
                # product e_{tup[sigma[0]]} ... e_{tup[sigma[degree-1]]}
                cur = [1 if k == tup[sigma[0]] else 0 for k in range(d)]
                for pos in range(1, degree):
                    cur = list(self.mul(cur, basis[tup[sigma[pos]]]))
                for k in range(d):
                    acc[k] = (acc[k] + c * cur[k]) % p
            vals[tup] = tuple(acc)
        return vals

    def f_derivation_coeff_rows(self, coeffs: Dict[Tuple[int, ...], int], degree: int,
                                tuples: Sequence[Tuple[int, ...]] | None = None) -> List[List[int]]:
        """Linear constraints on flattened d (var i*d+j = j-th coord of d(e_i))."""
        p, d = self.p, self.dim
        perms = list(coeffs.keys())
        nvar = d * d
        basis = self.basis()
        if tuples is None:
            tuples = list(product(range(d), repeat=degree))
        rows: List[List[int]] = []
        for tup in tuples:
            # fval = f(e_tuple)
            fval = [0] * d
            # Also precompute for each position k and replacement q: f(..., e_q, ...)
            repl: List[List[List[int]]] = [[[0] * d for _ in range(d)] for _ in range(degree)]
            for sigma in perms:
                c = coeffs[sigma] % p
                if c == 0:
                    continue
                # base product
                cur = [1 if k == tup[sigma[0]] else 0 for k in range(d)]
                for pos in range(1, degree):
                    cur = list(self.mul(cur, basis[tup[sigma[pos]]]))
                for out in range(d):
                    fval[out] = (fval[out] + c * cur[out]) % p
                # replacements: position k in original tuple. If sigma[r] == k, replace that factor
                for k in range(degree):
                    # find r with sigma[r] == k
                    r = sigma.index(k)
                    for q in range(d):
                        # product with factor at sigma[r] replaced by e_q
                        cur2 = [1 if out0 == 0 else 0 for out0 in range(0)]  # unused
                        # start with first factor
                        first_idx = q if r == 0 else tup[sigma[0]]
                        cur2 = [1 if out0 == first_idx else 0 for out0 in range(d)]
                        for pos in range(1, degree):
                            idx = q if pos == r else tup[sigma[pos]]
                            cur2 = list(self.mul(cur2, basis[idx]))
                        for out in range(d):
                            repl[k][q][out] = (repl[k][q][out] + c * cur2[out]) % p
            # one equation for each output coordinate out
            for out in range(d):
                row = [0] * nvar
                # LHS d(fval): sum_r fval[r] col(r)[out]
                for r in range(d):
                    if fval[r]:
                        row[r * d + out] = (row[r * d + out] + fval[r]) % p
                # RHS sum_k f(..., d(e_{tup[k]}), ...) = sum_{k,q} col(tup[k])[q] f(..., e_q, ...)[out]
                for k in range(degree):
                    ik = tup[k]
                    for q in range(d):
                        coef = repl[k][q][out]
                        if coef:
                            row[ik * d + q] = (row[ik * d + q] - coef) % p
                if any(row):
                    rows.append(row)
        return rows

    def f_derivation_space(self, coeffs: Dict[Tuple[int, ...], int], degree: int) -> List[List[int]]:
        return nullspace_basis(self.f_derivation_coeff_rows(coeffs, degree), self.p, self.dim * self.dim)

    def f_value_span(self, coeffs: Dict[Tuple[int, ...], int], degree: int) -> List[List[int]]:
        vals = self.eval_poly_basis_tuples(coeffs, degree)
        # Since f is multilinear, its values on basis tuples span its full image.  Also constant monomials reduce.
        return span_basis(list(vals.values()), self.p, self.dim)

    def center_valued_gamma_space(self, coeffs: Dict[Tuple[int, ...], int], degree: int,
                                  require_vanishing: bool = True) -> List[List[int]]:
        """Basis of gamma:A->Z(A) linear (flattened n x n), optionally vanishing on f(A,...,A)."""
        p, d = self.p, self.dim
        zb = self.center_basis()
        zdim = len(zb)
        if zdim == 0:
            return []
        # variables g[l,j] = z_l coefficient in gamma(e_j), l=0..zdim-1, j=0..d-1
        nv = zdim * d
        rows: List[List[int]] = []
        if require_vanishing:
            fspan = self.f_value_span(coeffs, degree)
            for w in fspan:
                # gamma(w)=sum_j w_j gamma(e_j)=sum_{j,l} w_j g[l,j] z_l
                # coordinates in ambient basis e_k: sum_l coeff_l * zb[l][k]
                for k in range(d):
                    row = [0] * nv
                    for j in range(d):
                        wj = w[j] if j < len(w) else 0
                        if not wj:
                            continue
                        for l in range(zdim):
                            zk = zb[l][k] if k < len(zb[l]) else 0
                            if zk:
                                row[l * d + j] = (row[l * d + j] + wj * zk) % p
                    if any(row):
                        rows.append(row)
        gb = nullspace_basis(rows, p, nv)
        # Embed into n*n flattened maps
        embedded = []
        for g in gb:
            M = [0] * (d * d)
            for j in range(d):  # input basis e_j
                col = [0] * d
                for l in range(zdim):
                    glj = g[l * d + j]
                    if glj:
                        for k in range(d):
                            col[k] = (col[k] + glj * zb[l][k]) % p
                for k in range(d):
                    M[j * d + k] = col[k]  # var (input j, output k)
            embedded.append(M)
        return embedded

    def gamma_every_space(self) -> List[List[int]]:
        p, d = self.p, self.dim
        zb = self.center_basis()
        zdim = len(zb)
        maps: List[List[int]] = []
        # basis maps gamma_{j}-> z_l on input j
        for j in range(d):
            for l in range(zdim):
                M = [0] * (d * d)
                for k in range(d):
                    M[j * d + k] = zb[l][k] % p
                maps.append(M)
        return maps


def flat_to_matrix(vec: Sequence[int], d: int, p: int) -> List[List[int]]:
    """vec index i*d+j = output coordinate j of d(e_i); return columns view M[j][i]."""
    return [[vec[i * d + j] % p for i in range(d)] for j in range(d)]


def matrix_to_rows(mat: Sequence[Sequence[int]], p: int) -> List[str]:
    return [" ".join(str(x % p) for x in row) for row in mat]


def standard_space(al: FiniteAlgebra, coeffs: Dict[Tuple[int, ...], int], degree: int,
                   require_vanishing: bool = True) -> Tuple[List[List[int]], int, int, int]:
    """Return basis of Der + admissible Gamma, and dimensions (Der, Gamma, intersection)."""
    p, d = al.p, al.dim
    der = al.derivation_space_vectors()
    gam = al.center_valued_gamma_space(coeffs, degree, require_vanishing=require_vanishing)
    sum_basis = span_basis(der + gam, p, d * d)
    # intersection dim by dim formula
    inter = len(der) + len(gam) - len(sum_basis)
    return sum_basis, len(der), len(gam), inter


def format_f(coeffs: Dict[Tuple[int, ...], int], p: int) -> str:
    items = []
    for sig, c in sorted(coeffs.items()):
        c %= p
        if c:
            items.append(f"{c}*{''.join(str(i+1) for i in sig)}")
    return " + ".join(items) if items else "0"
