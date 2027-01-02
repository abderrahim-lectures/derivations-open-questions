"""Exact finite-field linear algebra for incidence algebras (BD-96).
All arithmetic is modulo the prime p; no floating point or randomness.
"""
from itertools import product


def rref(rows, p, ncols):
    """Canonical RREF basis of the row span."""
    a = [[int(x) % p for x in row] for row in rows
         if any(int(x) % p for x in row)]
    r = 0
    for c in range(ncols):
        pivot = next((i for i in range(r, len(a)) if a[i][c] % p), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        inv = pow(a[r][c], -1, p)
        a[r] = [(x * inv) % p for x in a[r]]
        for i in range(len(a)):
            if i != r and a[i][c] % p:
                f = a[i][c] % p
                a[i] = [(x - f * y) % p for x, y in zip(a[i], a[r])]
        r += 1
        if r == len(a):
            break
    return tuple(tuple(row) for row in a[:r])


def nullspace(rows, p, ncols):
    """Basis of the right nullspace."""
    a = [[int(x) % p for x in row] for row in rows]
    m = len(a)
    pivots = []
    r = 0
    for c in range(ncols):
        pivot = next((i for i in range(r, m) if a[i][c] % p), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        inv = pow(a[r][c], -1, p)
        a[r] = [(x * inv) % p for x in a[r]]
        for i in range(m):
            if i != r and a[i][c] % p:
                f = a[i][c] % p
                a[i] = [(x - f * y) % p for x, y in zip(a[i], a[r])]
        pivots.append(c)
        r += 1
        if r == m:
            break
    free = [c for c in range(ncols) if c not in pivots]
    out = []
    for f in free:
        v = [0] * ncols
        v[f] = 1
        for i, c in enumerate(pivots):
            v[c] = (-a[i][f]) % p
        out.append(tuple(v))
    return out


def solve(rows, rhs, p, ncols):
    """One exact solution of rows*x=rhs, or None."""
    a = [[int(x) % p for x in row] + [int(b) % p]
         for row, b in zip(rows, rhs)]
    m = len(a)
    pivots = []
    r = 0
    for c in range(ncols):
        pivot = next((i for i in range(r, m) if a[i][c] % p), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        inv = pow(a[r][c], -1, p)
        a[r] = [(x * inv) % p for x in a[r]]
        for i in range(m):
            if i != r and a[i][c] % p:
                f = a[i][c] % p
                a[i] = [(x - f * y) % p for x, y in zip(a[i], a[r])]
        pivots.append(c)
        r += 1
        if r == m:
            break
    for row in a[r:]:
        if all(x % p == 0 for x in row[:ncols]) and row[ncols] % p:
            return None
    x = [0] * ncols
    for i, c in enumerate(pivots):
        x[c] = a[i][ncols] % p
    return tuple(x)


def elements(basis, p, ncols):
    """All elements of a finite-coordinate subspace."""
    basis = list(basis)
    for coeff in product(range(p), repeat=len(basis)):
        yield tuple(sum(c * b[j] for c, b in zip(coeff, basis)) % p
                    for j in range(ncols))


def all_subspaces(p, n, k):
    """All k-subspaces of F_p^n, directly enumerated in RREF form."""
    from itertools import combinations
    if k == 0:
        return [()]
    out = []
    for pivots in combinations(range(n), k):
        pivot_set = set(pivots)
        free_positions = [(i, c) for i in range(k) for c in range(n)
                          if c not in pivot_set and c > pivots[i]]
        for values in product(range(p), repeat=len(free_positions)):
            rows = [[0] * n for _ in range(k)]
            for i, c in enumerate(pivots):
                rows[i][c] = 1
            for (i, c), value in zip(free_positions, values):
                rows[i][c] = value
            out.append(tuple(tuple(row) for row in rows))
    print(f"  subspaces rank {k}: {len(out)}", flush=True)
    return out


def all_abelian_subspaces(A, k):
    """All k-dimensional abelian subspaces of a small incidence algebra.

    Span insertion is deduplicated by canonical RREF.  At each stage only
    vectors in the centralizer of the existing basis need to be considered.
    """
    spaces = {()}
    for rank in range(k):
        new = set()
        for basis in spaces:
            centralizer = A.centralizer(basis) if basis else list(A.basis)
            for v in elements(centralizer, A.p, A.N):
                if not any(v):
                    continue
                if any(any(A.comm(v, b)) for b in basis):
                    continue
                candidate = rref(list(basis) + [v], A.p, A.N)
                if len(candidate) == rank + 1:
                    new.add(candidate)
        spaces = new
        print(f"  abelian subspaces rank {rank + 1}: {len(spaces)}", flush=True)
    return sorted(spaces)


class Incidence:
    def __init__(self, p, n, relations):
        """relations contains strict pairs; transitive closure is taken."""
        self.p = p
        self.n = n
        strict = set(relations)
        changed = True
        while changed:
            changed = False
            for i, j in list(strict):
                for k, l in list(strict):
                    if j == k and (i, l) not in strict:
                        if i == l:
                            raise ValueError("relation cycle")
                        strict.add((i, l))
                        changed = True
        self.strict = sorted(strict)
        self.rel = sorted([(i, i) for i in range(n)] + self.strict)
        self.idx = {ij: k for k, ij in enumerate(self.rel)}
        self.N = len(self.rel)
        self.diag = tuple(self.idx[(i, i)] for i in range(n))
        self.rad = tuple(self.idx[ij] for ij in self.strict)
        self.unit = tuple(1 if ij[0] == ij[1] else 0 for ij in self.rel)
        self.basis = []
        for k in range(self.N):
            v = [0] * self.N
            v[k] = 1
            self.basis.append(tuple(v))
        self.D = rref([self.basis[k] for k in self.diag], p, self.N)
        self.J = rref([self.basis[k] for k in self.rad], p, self.N)
        self._diag_comm = {}
        for z in range(n):
            d = self.diagonal([1 if zz == z else 0 for zz in range(n)])
            for target in range(self.N):
                self._diag_comm[z, target] = self.comm(d, self.basis[target])

    def mul(self, a, b):
        out = [0] * self.N
        for i, (x, y) in enumerate(self.rel):
            if a[i] % self.p == 0:
                continue
            for j, (u, v) in enumerate(self.rel):
                if y == u and b[j] % self.p:
                    k = self.idx[(x, v)]
                    out[k] = (out[k] + a[i] * b[j]) % self.p
        return tuple(out)

    def comm(self, a, b):
        ab = self.mul(a, b)
        ba = self.mul(b, a)
        return tuple((x - y) % self.p for x, y in zip(ab, ba))

    def diagonal(self, values):
        out = [0] * self.N
        for i, value in enumerate(values):
            out[self.diag[i]] = value % self.p
        return tuple(out)

    def diagonal_values(self, a):
        return tuple(a[k] % self.p for k in self.diag)

    def centralizer_rows(self, gens):
        rows = []
        for a in gens:
            images = [self.comm(a, b) for b in self.basis]
            for k in range(self.N):
                rows.append([image[k] for image in images])
        return rows

    def centralizer(self, gens):
        return nullspace(self.centralizer_rows(gens), self.p, self.N)

    def centralizer_dim(self, a):
        return self.N - len(rref(self.centralizer_rows([a]), self.p, self.N))

    def interval_length(self, x, y):
        between = [z for z in range(self.n)
                   if (x == z or (x, z) in self.strict) and
                      (z == y or (z, y) in self.strict)]
        memo = {x: 0}

        def depth(z):
            if z in memo:
                return memo[z]
            preds = [w for w in between if w != z and (w, z) in self.strict]
            # The strict relation is acyclic, so this recursion is well-founded
            # even when numeric labels are not in topological order.
            value = 1 + max(depth(w) for w in preds)
            memo[z] = value
            return value

        return depth(y)

    def is_cover(self, pair):
        x, y = pair
        return not any(z not in (x, y) and
                       (x == z or (x, z) in self.strict) and
                       (z == y or (z, y) in self.strict)
                       for z in range(self.n))

    def shift_space(self):
        """Nullspace of equations (5)-(7), variables alpha(e_r)(z,z)."""
        p, n, N = self.p, self.n, self.N
        rows = []

        def add_equation(terms, target):
            for k in range(N):
                row = [0] * (N * n)
                for r, coeff in terms:
                    for z in range(n):
                        value = self._diag_comm[z, target][k]
                        row[r * n + z] = (row[r * n + z] + coeff * value) % p
                if any(row):
                    rows.append(row)

        for b in self.rad:
            for c in self.rad:
                if b != c:
                    add_equation([(b, 1)], c)
        for z in range(n):
            ez = self.diag[z]
            for b in self.rad:
                x, y = self.rel[b]
                if z not in (x, y) or self.interval_length(x, y) > 1:
                    add_equation([(ez, 1)], b)
        for b in self.rad:
            x, y = self.rel[b]
            if self.is_cover((x, y)):
                # [alpha(e_x),b]=[b,alpha(e_y)]
                # iff [alpha(e_x)+alpha(e_y),b]=0.
                add_equation([(self.diag[x], 1), (self.diag[y], 1)], b)
        return nullspace(rows, p, N * n), N * n

    def alpha_from_coordinates(self, coord, basis):
        values = [0] * (self.N * self.n)
        for c, b in zip(coord, basis):
            for j in range(len(values)):
                values[j] = (values[j] + c * b[j]) % self.p
        return [self.diagonal(values[r * self.n:(r + 1) * self.n])
                for r in range(self.N)]

    def shift_is_bijective_strong(self, alpha):
        for b in self.rad:
            x, y = self.rel[b]
            if self.is_cover((x, y)):
                bracket = self.comm(alpha[self.diag[x]], self.basis[b])
                if all((bracket[k] + self.basis[b][k]) % self.p == 0
                       for k in range(self.N)):
                    return False
        alpha_delta = [0] * self.N
        for x in range(self.n):
            a = alpha[self.diag[x]]
            for k in range(self.N):
                alpha_delta[k] = (alpha_delta[k] + a[k]) % self.p
        return any((alpha_delta[k] + self.unit[k]) % self.p
                   for k in range(self.N))

    def apply_shift(self, alpha, a):
        out = list(a)
        for r, coeff in enumerate(a):
            if coeff % self.p:
                for k in range(self.N):
                    out[k] = (out[k] + coeff * alpha[r][k]) % self.p
        return tuple(out)

    def units(self):
        for values in product(range(self.p), repeat=self.N):
            if all(values[k] % self.p for k in self.diag):
                yield tuple(values)

    def inverse(self, u):
        images = [self.mul(u, b) for b in self.basis]
        rows = [[image[k] for image in images] for k in range(self.N)]
        ans = solve(rows, self.unit, self.p, self.N)
        if ans is None:
            raise ValueError("nonunit passed to inverse")
        return ans

    def inner_images(self, u):
        inv = self.inverse(u)
        return [self.mul(self.mul(u, b), inv) for b in self.basis]

    def apply_linear_images(self, images, a):
        out = [0] * self.N
        for coeff, image in zip(a, images):
            if coeff % self.p:
                for k in range(self.N):
                    out[k] = (out[k] + coeff * image[k]) % self.p
        return tuple(out)
