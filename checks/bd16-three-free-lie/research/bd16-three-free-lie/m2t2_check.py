#!/usr/bin/env python3
"""Exact arbitrary-map basic-FI checker for finite additive subsets R of finite algebras.

For fixed m,I,J, all values of the arbitrary maps are independent linear unknowns.
The zero-identity solution space is ker A.  Standard solutions are the image of a
linear map B from the arbitrary p_ij and lambda_k values.  Since image(B) is always
contained in ker A, condition (a) is exactly dim ker A == rank B.  For condition
(b), as stated in the task, we compare the central-identity and zero-identity
solution spaces.  All arithmetic is exact modulo the prime p.
"""
from itertools import product
from functools import reduce
import json
import sys
import time

from m2t2_enum import matrix_algebra, span, rref, nullspace, describe


def trim(row, p):
    return {i: v % p for i, v in row.items() if v % p}


def add_rows(a, b, scale, p):
    """a - scale*b, sparsely."""
    out = dict(a)
    for i, v in b.items():
        nv = (out.get(i, 0) - scale * v) % p
        if nv:
            out[i] = nv
        elif i in out:
            del out[i]
    return out


class RowSpace:
    """Reduced row-echelon basis of a sparse vector space over F_p."""
    def __init__(self, p, ncols):
        self.p = p
        self.ncols = ncols
        self.rows = {}  # pivot column -> normalized row

    def reduce(self, row):
        r = trim(row, self.p)
        while r:
            c = min(r)
            if c not in self.rows:
                break
            b = self.rows[c]
            r = add_rows(r, b, r[c], self.p)  # b[c] == 1
        return r

    def add(self, row):
        r = self.reduce(row)
        if not r:
            return False
        c = min(r)
        inv = pow(r[c], -1, self.p)
        if inv != 1:
            r = {i: (v * inv) % self.p for i, v in r.items()}
        # Clear the new pivot from old rows, preserving reduced form.
        for d, b in list(self.rows.items()):
            if d != c and b.get(c, 0):
                self.rows[d] = add_rows(b, r, b[c], self.p)
        self.rows[c] = r
        return True

    def add_many(self, rows, stop_after=None):
        count = 0
        for r in rows:
            if self.add(r):
                count += 1
                if stop_after is not None and count >= stop_after:
                    break
        return count

    @property
    def rank(self):
        return len(self.rows)

    def membership_remainder(self, row):
        return self.reduce(row)

    def nullspace(self):
        """Exact sparse basis of the right nullspace of the row space."""
        pivots = sorted(self.rows)
        free = [c for c in range(self.ncols) if c not in self.rows]
        out = []
        for f in free:
            x = {f: 1}
            for pcol in pivots:
                v = self.rows[pcol].get(f, 0)
                if v:
                    x[pcol] = (-v) % self.p
            out.append(trim(x, self.p))
        return out


def matvec(rows, x, p, ncols):
    out = []
    for r in rows:
        out.append(sum(v * x.get(i, 0) for i, v in r.items()) % p)
    return out


class FICase:
    def __init__(self, A, R, m, I, J):
        self.A = A
        self.p = A.p
        self.R = list(R)
        self.m = m
        self.I = tuple(sorted(I))
        self.J = tuple(sorted(J))
        self.n = A.n
        self.c = len(A.center)
        self.tuples = list(product(range(len(self.R)), repeat=m))
        self.map_specs = ([('E', i) for i in self.I] + [('F', j) for j in self.J])
        self.map_index = {spec: k for k, spec in enumerate(self.map_specs)}
        self.domain_tuples = {}
        self.domain_index = {}
        self.block_offset = {}
        N = 0
        for spec in self.map_specs:
            omitted = spec[1]
            positions = [k for k in range(m) if k != omitted]
            ds = list(product(range(len(self.R)), repeat=m - 1))
            self.domain_tuples[spec] = (positions, ds)
            self.domain_index[spec] = {u: k for k, u in enumerate(ds)}
            self.block_offset[spec] = N
            N += len(ds) * self.n
        self.N = N
        self.unknown_spec = []
        for spec in self.map_specs:
            positions, ds = self.domain_tuples[spec]
            for u in ds:
                for a in range(self.n):
                    self.unknown_spec.append((spec, u, a))
        assert len(self.unknown_spec) == N
        # Projection Q -> Q/C: rows are a basis of C^perp.
        self.projection = nullspace([list(v) for v in A.center], self.p, self.n) if self.c else [
            tuple(1 if i == k else 0 for i in range(self.n)) for k in range(self.n)]
        assert len(self.projection) == self.n - self.c

    def unknown_index(self, spec, u, a):
        return self.block_offset[spec] + self.domain_index[spec][u] * self.n + a

    def term_rows(self, xindices, spec, central=False):
        """Rows for one term, before adding to the full identity rows."""
        typ, omitted = spec
        positions, ds = self.domain_tuples[spec]
        u = tuple(xindices[k] for k in positions)
        x = self.R[xindices[omitted]]
        rows = [dict() for _ in range(self.n)]
        for a in range(self.n):
            idx = self.unknown_index(spec, u, a)
            if typ == 'E':
                # E(value) * x_omitted: basis_a * x.
                for b, xb in enumerate(x):
                    if not xb:
                        continue
                    w = self.A.mult[a][b]
                    for k, v in enumerate(w):
                        if v:
                            rows[k][idx] = (rows[k].get(idx, 0) + xb * v) % self.p
            else:
                # x_omitted * F(value): x * basis_a.
                for b, xb in enumerate(x):
                    if not xb:
                        continue
                    w = self.A.mult[b][a]
                    for k, v in enumerate(w):
                        if v:
                            rows[k][idx] = (rows[k].get(idx, 0) + xb * v) % self.p
        return [trim(r, self.p) for r in rows]

    def identity_rows(self, xindices, central=False):
        rows = [dict() for _ in range(self.n)]
        for spec in self.map_specs:
            term = self.term_rows(xindices, spec)
            for k in range(self.n):
                for i, v in term[k].items():
                    rows[k][i] = (rows[k].get(i, 0) + v) % self.p
        rows = [trim(r, self.p) for r in rows]
        if not central:
            return [r for r in rows if r]
        out = []
        for proj in self.projection:
            r = {}
            for k, coeff in enumerate(proj):
                if not coeff:
                    continue
                for i, v in rows[k].items():
                    r[i] = (r.get(i, 0) + coeff * v) % self.p
            r = trim(r, self.p)
            if r:
                out.append(r)
        return out

    def all_identity_rows(self, central=False):
        for x in self.tuples:
            yield from self.identity_rows(x, central)

    def zero_rowspace(self, central=False):
        rs = RowSpace(self.p, self.N)
        rs.add_many(self.all_identity_rows(central))
        return rs

    def standard_columns(self):
        """Sparse columns B: standard parameter values -> E/F map values."""
        cols = []
        labels = []
        R = self.R
        rsize = len(R)
        # p_ij, i in I, j in J, i != j. Domain omits i,j.
        for i in self.I:
            for j in self.J:
                if i == j:
                    continue
                specE = ('E', i)
                specF = ('F', j)
                posE = [k for k in range(self.m) if k != i]
                posF = [k for k in range(self.m) if k != j]
                posP = [k for k in range(self.m) if k != i and k != j]
                pds = list(product(range(rsize), repeat=self.m - 2))
                for u in pds:
                    for a in range(self.n):
                        col = {}
                        # E_i(v) += x_j * p_ij(u), where v inserts x_j at j.
                        if specE in self.map_index:
                            for xj_index, xj in enumerate(R):
                                vlist = []
                                ui = 0
                                for k in posE:
                                    if k == j:
                                        vlist.append(xj_index)
                                    else:
                                        vlist.append(u[ui])
                                        ui += 1
                                v = tuple(vlist)
                                # x_j * basis_a
                                for b, xb in enumerate(xj):
                                    if not xb:
                                        continue
                                    w = self.A.mult[b][a]
                                    for k, coeff in enumerate(w):
                                        if coeff:
                                            idx = self.unknown_index(specE, v, k)
                                            col[idx] = (col.get(idx, 0) + xb * coeff) % self.p
                        # F_j(v) -= p_ij(u) * x_i, where v inserts x_i at i.
                        if specF in self.map_index:
                            for xi_index, xi in enumerate(R):
                                vlist = []
                                ui = 0
                                for k in posF:
                                    if k == i:
                                        vlist.append(xi_index)
                                    else:
                                        vlist.append(u[ui])
                                        ui += 1
                                v = tuple(vlist)
                                # basis_a * x_i, with a minus sign.
                                for b, xb in enumerate(xi):
                                    if not xb:
                                        continue
                                    w = self.A.mult[a][b]
                                    for k, coeff in enumerate(w):
                                        if coeff:
                                            idx = self.unknown_index(specF, v, k)
                                            col[idx] = (col.get(idx, 0) - xb * coeff) % self.p
                        col = trim(col, self.p)
                        if col:
                            cols.append(col)
                            labels.append(('p', i, j, u, a))
        # lambda_k, k in I cap J, central-valued on the domain omitting k.
        for k in sorted(set(self.I) & set(self.J)):
            positions = [q for q in range(self.m) if q != k]
            ds = list(product(range(rsize), repeat=self.m - 1))
            for u in ds:
                for a, central_vec in enumerate(self.A.center):
                    col = {}
                    if ('E', k) in self.map_index:
                        for q, coeff in enumerate(central_vec):
                            if coeff:
                                idx = self.unknown_index(('E', k), u, q)
                                col[idx] = (col.get(idx, 0) + coeff) % self.p
                    if ('F', k) in self.map_index:
                        for q, coeff in enumerate(central_vec):
                            if coeff:
                                idx = self.unknown_index(('F', k), u, q)
                                col[idx] = (col.get(idx, 0) - coeff) % self.p
                    col = trim(col, self.p)
                    if col:
                        cols.append(col)
                        labels.append(('lambda', k, u, a))
        return cols, labels

    def standard_rowspace(self):
        cols, labels = self.standard_columns()
        rs = RowSpace(self.p, self.N)
        rs.add_many(cols)
        return rs, cols, labels

    def check_a(self, witness=False):
        Z = self.zero_rowspace(False)
        T, cols, labels = self.standard_rowspace()
        dimS = self.N - Z.rank
        dimT = T.rank
        ok = dimS == dimT
        result = {'ok': ok, 'N': self.N, 'rankA': Z.rank, 'dimS': dimS,
                  'rankB': dimT, 'standard_parameters_nonzero_columns': len(cols)}
        if not ok and dimS < dimT:
            raise AssertionError('standard solutions not contained in zero solutions')
        if witness and not ok:
            # Find an explicit zero-identity solution outside the standard image.
            for s in Z.nullspace():
                rem = T.membership_remainder(s)
                if rem:
                    result['witness'] = s
                    result['witness_nonstandard_remainder'] = rem
                    break
        return result, Z, T

    def check_b(self, witness=False):
        Zc = self.zero_rowspace(True)
        Z0 = self.zero_rowspace(False)
        dimSc = self.N - Zc.rank
        dimS0 = self.N - Z0.rank
        ok = dimSc == dimS0
        result = {'ok': ok, 'N': self.N, 'rankCentral': Zc.rank, 'rankZero': Z0.rank,
                  'dimCentral': dimSc, 'dimZero': dimS0}
        if not ok and dimSc < dimS0:
            raise AssertionError('zero solutions not contained in central solutions')
        if witness and not ok:
            zero_rows = list(self.all_identity_rows(False))
            for s in Zc.nullspace():
                vals = matvec(zero_rows, s, self.p, self.N)
                if any(vals):
                    result['witness'] = s
                    result['witness_nonzero_lhs_coordinates'] = [i for i, v in enumerate(vals) if v]
                    break
        return result, Zc, Z0


def subsets(m):
    return [tuple(i for i in range(m) if mask >> i & 1) for mask in range(1 << m)]


def check_m(A, R, m, max_card_a=3, max_card_b=2, witness=False, verbose=True):
    """Check all core cases with m=|I union J|; return failures."""
    failures = []
    count = 0
    for I in subsets(m):
        for J in subsets(m):
            if set(I) | set(J) != set(range(m)):
                continue  # inactive variables are handled by the core reduction
            a_relevant = max(len(I), len(J), 0) <= max_card_a
            b_relevant = max(len(I), len(J), 0) <= max_card_b
            if not a_relevant and not b_relevant:
                continue
            case = FICase(A, R, m, I, J)
            count += 1
            if verbose:
                print('case', A.name, 'Rdim?', 'm', m, 'I', I, 'J', J, 'N', case.N, flush=True)
            if a_relevant:
                ra, _, _ = case.check_a(witness=witness)
                if verbose:
                    print('  a', {k: v for k, v in ra.items() if k != 'witness'}, flush=True)
                if not ra['ok']:
                    failures.append(('a', m, I, J, ra))
                    if witness:
                        return failures
            if b_relevant:
                rb, _, _ = case.check_b(witness=witness)
                if verbose:
                    print('  b', {k: v for k, v in rb.items() if k != 'witness'}, flush=True)
                if not rb['ok']:
                    failures.append(('b', m, I, J, rb))
                    if witness:
                        return failures
    print('checked', count, 'core cases at m =', m, 'failures', len(failures), flush=True)
    return failures


def get_survivors(p, n, triangular):
    """Recompute the exact Lie-subspace census and necessary-condition survivors."""
    from m2t2_enum import all_subspaces, is_lie, min_degree
    A = matrix_algebra(p, n, triangular)
    by_dim = all_subspaces(A)
    survivors = []
    lie_count = 0
    for d in range(1, A.n + 1):
        for b in by_dim[d]:
            if not is_lie(A, b):
                continue
            lie_count += 1
            cent = A.centralizer(b)
            centralizer_ok = rref(cent, p) == rref(A.center, p)
            degrees = sorted(set(min_degree(A, u) for u in span(b, p)))
            if centralizer_ok and (p == 2 or max(degrees) >= 3):
                survivors.append(b)
    return A, survivors, lie_count


if __name__ == '__main__':
    p = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    triangular = bool(int(sys.argv[3])) if len(sys.argv) > 3 else False
    mmax = int(sys.argv[4]) if len(sys.argv) > 4 else 2
    only_full = bool(int(sys.argv[5])) if len(sys.argv) > 5 else False
    A, survivors, lie_count = get_survivors(p, n, triangular)
    print('ALGEBRA', A.name, 'Lie count', lie_count, 'survivors', len(survivors))
    if only_full:
        survivors = [tuple(A.basis)]
    for num, b in enumerate(survivors):
        R = span(b, p)
        print('\nSURVIVOR', num, describe(A, b), 'Rsize', len(R), flush=True)
        for m in range(1, mmax + 1):
            t0 = time.time()
            failures = check_m(A, R, m, witness=True, verbose=False)
            print('m', m, 'seconds', round(time.time() - t0, 3), 'failures', len(failures), flush=True)
            for failure in failures:
                kind, mm, I, J, data = failure
                print('FAIL', kind, 'm', mm, 'I', I, 'J', J,
                      {k: v for k, v in data.items() if k not in ('witness', 'witness_nonstandard_remainder', 'witness_nonzero_lhs_coordinates')})
                if 'witness' in data:
                    print('witness nonzeros', len(data['witness']))
            if failures:
                break
