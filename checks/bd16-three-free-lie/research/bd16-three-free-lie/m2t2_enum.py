#!/usr/bin/env python3
"""Exact enumeration of Lie subspaces of small matrix algebras over prime fields."""
from itertools import combinations, product


def add(u, v, p):
    return tuple((a + b) % p for a, b in zip(u, v))


def neg(u, p):
    return tuple((-a) % p for a in u)


def sub(u, v, p):
    return tuple((a - b) % p for a, b in zip(u, v))


def mul(a, u, p):
    return tuple((a * b) % p for b in u)


def rref(rows, p, ncols=None):
    """Reduced row-echelon basis; rows are coordinate vectors."""
    if ncols is None:
        ncols = len(rows[0]) if rows else 0
    a = [list(r) for r in rows if any(x % p for x in r)]
    basis = []
    col = 0
    while col < ncols and a:
        pivot = next((i for i, r in enumerate(a) if r[col] % p), None)
        if pivot is None:
            col += 1
            continue
        r = a.pop(pivot)
        inv = pow(r[col] % p, -1, p)
        r = [(x * inv) % p for x in r]
        for i, s in enumerate(a):
            c = s[col] % p
            if c:
                a[i] = [(x - c * y) % p for x, y in zip(s, r)]
        # Reduce earlier basis rows by this pivot too.
        for i, s in enumerate(basis):
            c = s[col] % p
            if c:
                basis[i] = [(x - c * y) % p for x, y in zip(s, r)]
        basis.append(r)
        basis.sort(key=lambda s: next(i for i, x in enumerate(s) if x))
        col += 1
    # Full reduction and canonical ordering by pivot columns.
    pivots = [next(i for i, x in enumerate(r) if x) for r in basis]
    for i in range(len(basis)):
        for j in range(len(basis)):
            if i != j:
                c = basis[i][pivots[j]]
                if c:
                    basis[i] = [(x - c * y) % p for x, y in zip(basis[i], basis[j])]
    return tuple(sorted((tuple(r) for r in basis), key=lambda r: next(i for i, x in enumerate(r) if x)))


def span(basis, p):
    n = len(basis[0]) if basis else 0
    out = {tuple([0] * n)}
    for b in basis:
        out |= {add(u, mul(c, b, p), p) for u in list(out) for c in range(p)}
    return sorted(out)


def in_span(u, basis, p):
    return rref(list(basis) + [u], p) == rref(basis, p)


def nullspace(rows, p, ncols):
    """One exact basis of {x : rows*x=0}."""
    a = [list(r) for r in rows]
    pivots = []
    r = 0
    for c in range(ncols):
        pivot = next((i for i in range(r, len(a)) if a[i][c] % p), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        inv = pow(a[r][c] % p, -1, p)
        a[r] = [(x * inv) % p for x in a[r]]
        for i in range(len(a)):
            if i != r and a[i][c] % p:
                z = a[i][c] % p
                a[i] = [(x - z * y) % p for x, y in zip(a[i], a[r])]
        pivots.append(c)
        r += 1
        if r == len(a):
            break
    free = [c for c in range(ncols) if c not in pivots]
    out = []
    for f in free:
        x = [0] * ncols
        x[f] = 1
        for i, c in enumerate(pivots):
            x[c] = (-a[i][f]) % p
        out.append(tuple(x))
    return out


class Algebra:
    def __init__(self, name, p, basis, mult):
        self.name = name
        self.p = p
        self.basis = basis
        self.n = len(basis)
        self.mult = mult  # mult[i][j] = coordinate vector of basis[i]*basis[j]
        self.elements = list(product(range(p), repeat=self.n))
        self.center = self.compute_center()

    def product(self, u, v):
        out = [0] * self.n
        for i, a in enumerate(u):
            if a:
                for j, b in enumerate(v):
                    if b:
                        w = self.mult[i][j]
                        for k in range(self.n):
                            out[k] = (out[k] + a * b * w[k]) % self.p
        return tuple(out)

    def comm(self, u, v):
        return sub(self.product(u, v), self.product(v, u), self.p)

    def compute_center(self):
        rows = []
        for j in range(self.n):
            e = tuple(1 if k == j else 0 for k in range(self.n))
            for i in range(self.n):
                b = self.basis[i]
                rows.append(self.comm(e, b))
        # rows above are indexed by (j,i), each a coordinate row; transpose action:
        # unknown q=sum q_j e_j, equation coordinate k: sum_j q_j comm(e_j,b_i)_k.
        mat = []
        for i in range(self.n):
            b = self.basis[i]
            for k in range(self.n):
                mat.append([self.comm(tuple(1 if j == jj else 0 for j in range(self.n)), b)[k]
                            for jj in range(self.n)])
        return nullspace(mat, self.p, self.n)

    def centralizer(self, lie_basis):
        mat = []
        for b in lie_basis:
            for k in range(self.n):
                row = []
                for j in range(self.n):
                    e = tuple(1 if jj == j else 0 for jj in range(self.n))
                    row.append(self.comm(e, b)[k])
                mat.append(row)
        return nullspace(mat, self.p, self.n)

    def min_degree(self, u):
        # Degree over the prime field; central scalar matrices have degree 1.
        powers = [tuple(1 if i == 0 else 0 for i in range(self.n))]
        # Caller replaces the identity below when basis order differs.
        raise NotImplementedError


def matrix_algebra(p, n, triangular=False):
    pairs = [(i, j) for i in range(n) for j in range(n) if not triangular or i <= j]
    basis = []
    for i, j in pairs:
        basis.append(tuple(1 if (a, b) == (i, j) else 0 for a, b in pairs))
    index = {ij: k for k, ij in enumerate(pairs)}
    mult = []
    for i, j in pairs:
        row = []
        for k, l in pairs:
            if j == k:
                v = [0] * len(pairs)
                v[index[(i, l)]] = 1
                row.append(tuple(v))
            else:
                row.append(tuple([0] * len(pairs)))
        mult.append(row)
    A = Algebra(('T' if triangular else 'M') + str(n) + '(F' + str(p) + ')', p, basis, mult)
    A.pairs = pairs
    A.identity = tuple(1 if i == j else 0 for i, j in pairs)
    return A


def min_degree(A, u):
    powers = [A.identity, u]
    if in_span(u, [A.identity], A.p):
        return 1
    # Find the first linear dependence among I,u,...,u^d.
    for d in range(2, A.n + 1):
        powers.append(A.product(powers[-1], u))
        if len(rref(powers, A.p)) < len(powers):
            return d
    return None


def all_subspaces(A):
    """All subspaces, canonical RREF bases, by enumerating generator sets."""
    n, p = A.n, A.p
    zero = tuple([0] * n)
    nonzero = [u for u in A.elements if any(u)]
    by_dim = {0: [tuple()]}
    for k in range(1, n + 1):
        seen = set()
        if k == n:
            seen.add(tuple(A.basis))
        else:
            for gens in combinations(nonzero, k):
                b = rref(gens, p, n)
                if len(b) == k:
                    seen.add(b)
        by_dim[k] = sorted(seen)
        print(A.name, 'subspaces dim', k, len(seen), flush=True)
    return by_dim


def is_lie(A, basis):
    return all(in_span(A.comm(u, v), basis, A.p) for u in basis for v in basis)


def describe(A, basis):
    return [' + '.join(f'{c}*e{i+1}' for i, c in enumerate(u) if c) or '0' for u in basis]


def run(p, n, triangular=False):
    A = matrix_algebra(p, n, triangular)
    print('\nALGEBRA', A.name, 'center basis', describe(A, A.center))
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
            # BCM Lemma 3.3(vii), char != 2; centralizer Lemma 3.3(iii), all chars.
            necessary_ok = centralizer_ok and (p == 2 or max(degrees) >= 3)
            print('Lie', describe(A, b), 'centdim', len(cent), 'degrees', degrees,
                  'necessary_ok', necessary_ok)
            if necessary_ok:
                survivors.append((b, cent, degrees))
    print('SUMMARY', A.name, 'Lie subspaces', lie_count, 'necessary survivors', len(survivors))
    for b, cent, degrees in survivors:
        print('SURVIVOR', describe(A, b), 'degrees', degrees)
    return A, survivors


if __name__ == '__main__':
    import sys
    p = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    triangular = bool(int(sys.argv[3])) if len(sys.argv) > 3 else False
    run(p, n, triangular)
