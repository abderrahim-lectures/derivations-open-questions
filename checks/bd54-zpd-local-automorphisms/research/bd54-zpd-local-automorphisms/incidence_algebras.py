"""Exact finite-field algebra routines for local automorphism checks.

Only prime fields F_p; vectors are tuples of ints mod p, elements are indexed
by base-p integers.  No floating point and no randomness.
"""


class Algebra:
    def __init__(self, p, n, struct):
        """struct[i][j][k] is coefficient of e_k in e_i*e_j."""
        self.p = p
        self.n = n
        self.qn = p ** n
        self.struct = struct
        # vector table and index table
        self.vec = []
        for idx in range(self.qn):
            x = idx
            v = []
            for _ in range(n):
                v.append(x % p)
                x //= p
            self.vec.append(tuple(v))
        self.index = {v: i for i, v in enumerate(self.vec)}
        self.add = [[0] * self.qn for _ in range(self.qn)]
        for a in range(self.qn):
            va = self.vec[a]
            for b in range(self.qn):
                vb = self.vec[b]
                self.add[a][b] = self.index[tuple((va[k] + vb[k]) % p for k in range(n))]
        self.scalar = [[0] * self.qn for _ in range(p)]
        for c in range(p):
            for a in range(self.qn):
                self.scalar[c][a] = self.index[tuple((c * x) % p for x in self.vec[a])]
        self.mul = [[0] * self.qn for _ in range(self.qn)]
        for a in range(self.qn):
            va = self.vec[a]
            for b in range(self.qn):
                vb = self.vec[b]
                out = [0] * n
                for i, ai in enumerate(va):
                    if ai == 0:
                        continue
                    for j, bj in enumerate(vb):
                        if bj == 0:
                            continue
                        cij = (ai * bj) % p
                        row = struct[i][j]
                        for k, ck in enumerate(row):
                            if ck:
                                out[k] = (out[k] + cij * ck) % p
                self.mul[a][b] = self.index[tuple(out)]
        self.zero = self.index[tuple([0] * n)]
        self.one = self.zero  # set by caller

    def vadd(self, a, b):
        return self.add[a][b]

    def vscale(self, c, a):
        return self.scalar[c][a]

    def vmul(self, a, b):
        return self.mul[a][b]

    def lincomb(self, coeffs, elems):
        out = self.zero
        for c, e in zip(coeffs, elems):
            out = self.add[out][self.scalar[c % self.p][e]]
        return out

    def span_dim(self, elems):
        p, n = self.p, self.n
        pivots = []
        for e in elems:
            row = list(self.vec[e])
            for pivot, prow in pivots:
                if row[pivot]:
                    f = row[pivot]
                    row = [(row[k] - f * prow[k]) % p for k in range(n)]
            piv = None
            for k in range(n):
                if row[k] % p:
                    piv = k
                    break
            if piv is not None:
                inv = pow(row[piv], p - 2, p)
                row = [(x * inv) % p for x in row]
                pivots.append((piv, row))
        return len(pivots)


def incidence_struct(n_vertices, leq):
    """Incidence algebra of finite poset.

    leq(a,b) bool, reflexive-transitive.  Basis pairs (i,j) with i <= j.
    """
    pairs = [(i, j) for i in range(n_vertices) for j in range(n_vertices) if leq(i, j)]
    n = len(pairs)
    pos = {pair: k for k, pair in enumerate(pairs)}
    struct = [[[0] * n for _ in range(n)] for _ in range(n)]
    for i, (a, b) in enumerate(pairs):
        for j, (c, d) in enumerate(pairs):
            if b == c:
                struct[i][j][pos[(a, d)]] = 1
    return struct, pairs, pos


def linear_map_from_columns(A, cols):
    """Evaluate linear map whose image of basis e_i is cols[i]."""
    out = [A.zero] * A.qn
    for idx, v in enumerate(A.vec):
        val = A.zero
        for i, c in enumerate(v):
            if c:
                val = A.add[val][A.scalar[c][cols[i]]]
        out[idx] = val
    return out


def is_algebra_aut(A, f):
    if f[0] != 0:
        return False
    if len(set(f)) != A.qn:
        return False
    for a in range(A.qn):
        fa = f[a]
        for b in range(A.qn):
            if f[A.mul[a][b]] != A.mul[fa][f[b]]:
                return False
    return True


def primitive_idempotents(A):
    res = []
    for e in range(A.qn):
        if A.mul[e][e] != e:
            continue
        if e == 0:
            continue
        basis_products = [A.mul[A.mul[e][A.p ** b]][e] for b in range(A.n)]
        if A.span_dim(basis_products) == 1:
            res.append(e)
    return res


def automorphisms_incidence(A, n_vertices, pairs, pos, covers, leq_mat):
    """Enumerate all F-algebra automorphisms of an incidence algebra.

    Uses images of diagonal primitive idempotents and cover arrows.
    """
    N = n_vertices
    one = A.zero
    for i in range(N):
        one = A.add[one][A.scalar[1][A.p ** pos[(i, i)]]]
    A.one = one
    prims = primitive_idempotents(A)
    tuples = []

    def rec(i, chosen, s):
        if i == N:
            if s == one:
                tuples.append(tuple(chosen))
            return
        for e in prims:
            ok = True
            for c in chosen:
                if A.mul[e][c] != 0 or A.mul[c][e] != 0:
                    ok = False
                    break
            if not ok:
                continue
            rec(i + 1, chosen + [e], A.add[s][e])

    rec(0, [], A.zero)

    covers_set = set(covers)
    autos = []
    for ptup in tuples:
        cand = []
        for (i, j) in covers:
            pi, pj = ptup[i], ptup[j]
            ys = []
            for y in range(A.qn):
                if y != 0 and A.mul[A.mul[pi][y]][pj] == y:
                    ys.append(y)
            cand.append(ys)

        def rec2(k, ys_chosen):
            if k == len(covers):
                cols = [None] * A.n
                for i in range(N):
                    cols[pos[(i, i)]] = ptup[i]
                for idx, (i, j) in enumerate(covers):
                    cols[pos[(i, j)]] = ys_chosen[idx]

                def path_prod(x, y):
                    if x == y:
                        return ptup[x]
                    for idx, (u, v) in enumerate(covers):
                        if u == x and leq_mat[v][y]:
                            rest = path_prod(v, y)
                            if rest is not None:
                                return A.mul[ys_chosen[idx]][rest]
                    return None

                ok = True
                for pair in pairs:
                    x, y = pair
                    if x == y or (x, y) in covers_set:
                        continue
                    val = path_prod(x, y)
                    if val is None or val == 0:
                        ok = False
                        break
                    cols[pos[(x, y)]] = val
                if not ok or any(c is None for c in cols):
                    return
                f = linear_map_from_columns(A, cols)
                if f[one] != one:
                    return
                if is_algebra_aut(A, f):
                    autos.append((tuple(cols), f))
                return
            for y in cand[k]:
                rec2(k + 1, ys_chosen + [y])

        rec2(0, [])
    return autos


def local_automorphisms(A, autos):
    """Enumerate all F-linear maps T with T(x) in Aut(A)*x for every x."""
    qn = A.qn
    aut_maps = [f for _, f in autos]
    if not aut_maps:
        return [], [], []
    orbits = [frozenset(f[x] for f in aut_maps) for x in range(qn)]
    # Standard coordinate basis; cols[i] is image of e_i = p**i.
    basis = [A.p ** i for i in range(A.n)]

    chosen_cols = []
    sols = []
    states = [((), A.zero, A.zero)]

    def dfs(k, states):
        if k == len(basis):
            sols.append(tuple(chosen_cols))
            return
        b = basis[k]
        # precompute multiples of b
        bmults = [A.scalar[c][b] for c in range(A.p)]
        cands = sorted(orbits[b])
        for y in cands:
            ymults = [A.scalar[c][y] for c in range(A.p)]
            new_states = []
            ok = True
            for coeffs, x, im in states:
                for c in range(A.p):
                    xnew = A.add[x][bmults[c]]
                    imnew = A.add[im][ymults[c]]
                    if imnew not in orbits[xnew]:
                        ok = False
                        break
                    new_states.append((coeffs + (c,), xnew, imnew))
                if not ok:
                    break
            if ok:
                chosen_cols.append(y)
                dfs(k + 1, new_states)
                chosen_cols.pop()

    dfs(0, states)
    maps = []
    seen = set()
    for cols in sols:
        f = tuple(linear_map_from_columns(A, list(cols)))
        if f not in seen:
            seen.add(f)
            maps.append(f)
    return maps, basis, orbits
