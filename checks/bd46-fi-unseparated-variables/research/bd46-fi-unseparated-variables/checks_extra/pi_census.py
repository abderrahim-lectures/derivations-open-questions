#!/usr/bin/env python3
"""Exact deterministic multilinear polynomial-identity / central-polynomial census
for matrix algebras M_k(F_p), p prime.

A multilinear polynomial of degree d is
    P(Y_1,...,Y_d) = sum_{pi in S_d} c_pi Y_{pi(1)} ... Y_{pi(d)}.
Since P is multilinear, P vanishes (or is central) on all d-tuples in M_k(F_p)
iff it does so on all d-tuples of matrix units E_ab (an F_p-basis of M_k(F_p)).
The script builds the exact linear system for the coefficients c_pi and performs
Gaussian elimination over F_p.  No randomness, no floating point.

Usage: python3 pi_census.py k p d pi|central [summary]
"""
from itertools import permutations, product
import sys

def mat_unit_prod(seq, k):
    """Product of matrix units encoded a*k+b; return product encoding or -1."""
    r, c = divmod(seq[0], k)
    for x in seq[1:]:
        r2, c2 = divmod(x, k)
        if c != r2:
            return -1
        c = c2
    return r * k + c

class RowBasisF2:
    def __init__(self, ncols):
        self.ncols = ncols
        self.piv = {}
    def add(self, row):
        while row:
            p = row.bit_length() - 1
            if p in self.piv:
                row ^= self.piv[p]
            else:
                self.piv[p] = row
                return True
        return False
    def rank(self):
        return len(self.piv)
    def rref_rows(self):
        piv = dict(self.piv)
        ps = sorted(piv)
        for i, p in enumerate(ps):
            for q in ps[i+1:]:
                if (piv[q] >> p) & 1:
                    piv[q] ^= piv[p]
        return [(p, piv[p]) for p in ps]
    def nullspace(self):
        rows = self.rref_rows()
        pivots = {p for p, _ in rows}
        free = [c for c in range(self.ncols) if c not in pivots]
        out = []
        for f in free:
            v = 1 << f
            for p, row in rows:
                if (row >> f) & 1:
                    v |= 1 << p
            assert all(((row & v).bit_count() & 1) == 0 for _, row in rows)
            out.append(v)
        return out

class RowBasisModP:
    def __init__(self, ncols, p):
        self.ncols = ncols
        self.p = p
        self.piv = {}
    def add(self, row):
        pmod = self.p
        while True:
            nz = None
            for j in range(self.ncols-1, -1, -1):
                if row[j] % pmod:
                    nz = j
                    break
            if nz is None:
                return False
            if nz in self.piv:
                fac = (row[nz] * pow(self.piv[nz][nz], -1, pmod)) % pmod
                pr = self.piv[nz]
                row = [(row[j] - fac * pr[j]) % pmod for j in range(self.ncols)]
            else:
                inv = pow(row[nz] % pmod, -1, pmod)
                self.piv[nz] = [(x * inv) % pmod for x in row]
                return True
    def rank(self):
        return len(self.piv)
    def rref_rows(self):
        piv = {p: r[:] for p, r in self.piv.items()}
        ps = sorted(piv)
        pmod = self.p
        for i, p in enumerate(ps):
            for q in ps[i+1:]:
                fac = piv[q][p] % pmod
                if fac:
                    piv[q] = [(piv[q][j] - fac * piv[p][j]) % pmod
                              for j in range(self.ncols)]
        return [(p, piv[p]) for p in ps]
    def nullspace(self):
        rows = self.rref_rows()
        pivots = {p for p, _ in rows}
        free = [c for c in range(self.ncols) if c not in pivots]
        pmod = self.p
        out = []
        for f in free:
            v = [0]*self.ncols
            v[f] = 1
            for p, row in rows:
                v[p] = (-row[f]) % pmod
            assert all(sum(row[j]*v[j] for j in range(self.ncols)) % pmod == 0
                       for _, row in rows)
            out.append(v)
        return out

def enumerate_constraints(k, p, d, kind):
    perms = list(permutations(range(d)))
    ncols = len(perms)
    basis = RowBasisF2(ncols) if p == 2 else RowBasisModP(ncols, p)
    for tup in product(range(k*k), repeat=d):
        if p == 2:
            comp = [0]*(k*k)
        else:
            comp = [[0]*ncols for _ in range(k*k)]
        for pi_idx, pi in enumerate(perms):
            prodcell = mat_unit_prod([tup[j] for j in pi], k)
            if prodcell >= 0:
                if p == 2:
                    comp[prodcell] ^= (1 << pi_idx)
                else:
                    comp[prodcell][pi_idx] = (comp[prodcell][pi_idx] + 1) % p
        def add_row(row):
            if p == 2:
                if row:
                    basis.add(row)
            else:
                if any(row):
                    basis.add(row[:])
        if kind == 'pi':
            for cell in range(k*k):
                add_row(comp[cell])
        elif kind == 'central':
            for r in range(k):
                for c in range(k):
                    if r != c:
                        add_row(comp[r*k+c])
            for r in range(1, k):
                if p == 2:
                    add_row(comp[r*k+r] ^ comp[0])
                else:
                    add_row([(comp[r*k+r][j] - comp[0][j]) % p
                             for j in range(ncols)])
        else:
            raise ValueError(kind)
    return basis, perms

def describe_vector(vec, perms, p):
    terms = []
    for c, perm in zip(vec, perms):
        c %= p
        if c:
            mon = ''.join(f'Y{j+1}' for j in perm)
            if c == 1:
                terms.append('+' + mon)
            elif c == p-1:
                terms.append('-' + mon)
            else:
                terms.append(f'+{c}*' + mon)
    return ''.join(terms) if terms else '0'

def main():
    if len(sys.argv) not in (5, 6) or sys.argv[4] not in ('pi', 'central'):
        print('usage: pi_census.py k p d pi|central [summary]')
        return 2
    k, p, d = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    kind = sys.argv[4]
    summary = len(sys.argv) == 6 and sys.argv[5] == 'summary'
    basis, perms = enumerate_constraints(k, p, d, kind)
    null = basis.nullspace()
    print(f'# M_{k}(F_{p}), kind={kind}, degree={d}')
    print(f'ncols={len(perms)} rank={basis.rank()} nullity={len(null)}')
    if not summary:
        for i, v in enumerate(null):
            if p == 2:
                vv = [(v >> j) & 1 for j in range(len(perms))]
            else:
                vv = v
            print(f'basis[{i}] = {describe_vector(vv, perms, p)}')
    return 0

if __name__ == '__main__':
    sys.exit(main())
