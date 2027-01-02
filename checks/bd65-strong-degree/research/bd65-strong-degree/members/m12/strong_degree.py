"""Exact strong-degree computations for finite-dimensional algebras.

Definitions are those of Beidar-Bresar-Chebotar (2002), Section 4:
  M(B) is the span of operators x |-> a x b with a,b in B.
  s-deg(t) > n iff for every 0 <= i <= n there is E_i in M(B) with
  E_i(t^j) = delta_{ij} * 1 for all 0 <= j <= n (t^0 = 1).
By convention s-deg(0) = 1.  All arithmetic in this module is exact:
bitmask linear algebra over F_2, or explicit Gaussian elimination over F_p.
"""


class AlgF2:
    """Finite-dimensional unital associative algebra over F_2.

    Basis elements are indexed 0..d-1 and represented by bitmasks.
    mult[i][j] is the bitmask of e_i * e_j.  By default the identity is the
    basis vector of index ``unit``; pass ``unit_mask`` if 1 is a sum of basis
    vectors (as in a direct product).
    """

    def __init__(self, d, mult_masks, unit=0, unit_mask=None):
        self.p = 2
        self.d = d
        self.mult = mult_masks
        if unit_mask is None:
            self.unit = unit
            self.one = 1 << unit
        else:
            self.unit = None
            self.one = unit_mask

    def mul(self, a, b):
        out = 0
        aa = a
        while aa:
            lb = aa & -aa
            i = lb.bit_length() - 1
            aa ^= lb
            bb = b
            row = self.mult[i]
            while bb:
                lb2 = bb & -bb
                j = lb2.bit_length() - 1
                bb ^= lb2
                out ^= row[j]
        return out

    def basis(self):
        return [1 << i for i in range(self.d)]


def ops_f2(A):
    """Return a basis of M(A) over F_2.

    Each operator is stored as the tuple of images of the standard basis
    vectors.  The spanning list is obtained from all L_{e_i} R_{e_j}.
    """
    d = A.d
    basis = A.basis()
    flat_vecs = []
    for ei in basis:
        for ej in basis:
            images = tuple(A.mul(A.mul(ei, ek), ej) for ek in basis)
            flat = 0
            for k, img in enumerate(images):
                flat |= img << (k * d)
            flat_vecs.append(flat)
    piv = {}
    for v in flat_vecs:
        while v:
            b = v.bit_length() - 1
            if b in piv:
                v ^= piv[b]
            else:
                piv[b] = v
                break
    out = []
    for v in piv.values():
        out.append(tuple((v >> (k * d)) & ((1 << d) - 1) for k in range(d)))
    return out


def apply_op_f2(op, v):
    out = 0
    vv = v
    while vv:
        lb = vv & -vv
        i = lb.bit_length() - 1
        vv ^= lb
        out ^= op[i]
    return out


def independent_f2(vecs):
    piv = {}
    for v in vecs:
        while v:
            b = v.bit_length() - 1
            if b in piv:
                v ^= piv[b]
            else:
                piv[b] = v
                break
        if not v:
            return False
    return True


def powers_until_dep_f2(A, t, maxlen=None):
    """Return the powers 1,t,...,t^m up to and including the first dependent one."""
    d = A.d
    if maxlen is None:
        maxlen = d + 1
    pows = [A.one]
    cur = A.one
    for _ in range(1, maxlen):
        cur = A.mul(cur, t)
        pows.append(cur)
        if not independent_f2(pows):
            break
    return pows


def image_test_f2(A, ops, powers):
    """For each n check whether every coordinate unit vector e_i (0<=i<=n) lies
    in the image of M(A) -> A^{n+1}, E |-> (E(1),...,E(t^n))."""
    d = A.d
    full_cols = []
    for op in ops:
        col = 0
        for j, pw in enumerate(powers):
            col |= apply_op_f2(op, pw) << (j * d)
        full_cols.append(col)
    res = []
    onebit = A.one
    for n in range(len(powers)):
        mask = (1 << (d * (n + 1))) - 1
        piv = {}
        for col in full_cols:
            v = col & mask
            while v:
                b = v.bit_length() - 1
                if b in piv:
                    v ^= piv[b]
                else:
                    piv[b] = v
                    break
        ok = True
        for i in range(n + 1):
            v = onebit << (i * d)
            while v:
                b = v.bit_length() - 1
                if b in piv:
                    v ^= piv[b]
                else:
                    ok = False
                    break
            if not ok:
                break
        res.append(ok)
    return res


def strong_degree_f2(A, t, ops=None):
    """Exact strong degree of t in a finite-dimensional F_2-algebra A."""
    if ops is None:
        ops = ops_f2(A)
    pows = powers_until_dep_f2(A, t, A.d + 1)
    while len(pows) > 1 and not independent_f2(pows):
        pows = pows[:-1]
    res = image_test_f2(A, ops, pows)
    best = -1
    for n, ok in enumerate(res):
        if ok:
            best = n
        else:
            break
    return best + 1


def commutator_subspace_f2(A):
    """Return an F_2-basis (list of bitmasks) of [A,A]."""
    d = A.d
    basis = A.basis()
    vecs = []
    for i in range(d):
        for j in range(d):
            vecs.append(A.mul(basis[i], basis[j]) ^ A.mul(basis[j], basis[i]))
    piv = {}
    for v in vecs:
        while v:
            b = v.bit_length() - 1
            if b in piv:
                v ^= piv[b]
            else:
                piv[b] = v
                break
    return list(piv.values())


def enumerate_subspace_f2(basis):
    elems = [0]
    for b in basis:
        elems += [x ^ b for x in elems]
    return elems


def tensor_matrix_algebra_f2(A, n):
    """Construct M_n(A) over F_2.  Basis index: ((i*n+j)*d+k) for E_{ij}*e_k."""
    d = A.d
    D = n * n * d

    def idx(i, j, k):
        return (i * n + j) * d + k

    mult = [[0] * D for _ in range(D)]
    Ab = A.basis()
    for i1 in range(n):
        for j1 in range(n):
            for k1 in range(d):
                a_index = idx(i1, j1, k1)
                for i2 in range(n):
                    for j2 in range(n):
                        for k2 in range(d):
                            b_index = idx(i2, j2, k2)
                            if j1 != i2:
                                continue
                            prod = A.mul(Ab[k1], Ab[k2])
                            mask = 0
                            pp = prod
                            while pp:
                                lb = pp & -pp
                                k = lb.bit_length() - 1
                                pp ^= lb
                                mask ^= 1 << idx(i1, j2, k)
                            mult[a_index][b_index] = mask
    unit_mask = 0
    for i in range(n):
        unit_mask |= A.one << idx(i, i, 0)
    return AlgF2(D, mult, unit_mask=unit_mask)


def direct_product_f2(A, B):
    """Direct product A x B over F_2, with identity a sum of two basis vectors."""
    da, db = A.d, B.d
    d = da + db
    mult = [[0] * d for _ in range(d)]
    for i in range(da):
        for j in range(da):
            mult[i][j] = A.mult[i][j]
    for i in range(db):
        for j in range(db):
            mult[da + i][da + j] = B.mult[i][j] << da
    unit_mask = A.one | (B.one << da)
    return AlgF2(d, mult, unit_mask=unit_mask)


def algebra_from_mult_table_f2(table):
    """Build AlgF2 from a list-of-lists of F_2 structure constants; unit is e_0."""
    d = len(table)
    masks = [[0] * d for _ in range(d)]
    for i in range(d):
        for j in range(d):
            mask = 0
            for k, c in enumerate(table[i][j]):
                if c % 2:
                    mask |= 1 << k
            masks[i][j] = mask
    return AlgF2(d, masks, 0)


class GenericAlg:
    """Finite-dimensional unital algebra over F_p for p prime, p >= 2."""

    def __init__(self, p, table, unit=0):
        self.p = p
        self.d = len(table)
        self.table = [[tuple(c % p for c in table[i][j]) for j in range(self.d)]
                      for i in range(self.d)]
        self.unit = unit
        self.one = tuple(1 if k == unit else 0 for k in range(self.d))

    def mul(self, a, b):
        p, d = self.p, self.d
        out = [0] * d
        for i, ai in enumerate(a):
            if ai:
                ti = self.table[i]
                for j, bj in enumerate(b):
                    if bj:
                        c = ai * bj % p
                        for k, t in enumerate(ti[j]):
                            if t:
                                out[k] = (out[k] + c * t) % p
        return tuple(out)

    def basis(self):
        return [tuple(1 if k == i else 0 for k in range(self.d)) for i in range(self.d)]


def rref_fp(vectors, p):
    basis = []
    for vec in vectors:
        v = [x % p for x in vec]
        for piv, b in basis:
            c = v[piv]
            if c:
                v = [(x - c * y) % p for x, y in zip(v, b)]
        nz = next((t for t, x in enumerate(v) if x), None)
        if nz is not None:
            inv = pow(v[nz], p - 2, p)
            v = [(x * inv) % p for x in v]
            basis.append((nz, v))
    for idx in range(len(basis) - 1, -1, -1):
        piv, b = basis[idx]
        for j in range(idx):
            pj, bj = basis[j]
            c = bj[piv]
            if c:
                basis[j] = (pj, [(x - c * y) % p for x, y in zip(bj, b)])
    basis.sort()
    return basis


def in_span_fp(vec, basis, p):
    v = [x % p for x in vec]
    for piv, b in basis:
        c = v[piv]
        if c:
            v = [(x - c * y) % p for x, y in zip(v, b)]
    return all(x % p == 0 for x in v)


def ops_generic(A):
    p, d = A.p, A.d
    basis = A.basis()
    flat_ops = []
    for ei in basis:
        for ej in basis:
            images = [A.mul(A.mul(ei, ek), ej) for ek in basis]
            flat_ops.append([x for img in images for x in img])
    rb = rref_fp(flat_ops, p)
    return [[tuple(vec[k * d:(k + 1) * d]) for k in range(d)] for _, vec in rb]


def apply_op_generic(op, v, p):
    d = len(v)
    out = [0] * d
    for i, c in enumerate(v):
        if c:
            img = op[i]
            for k in range(d):
                out[k] = (out[k] + c * img[k]) % p
    return tuple(out)


def powers_until_dep_generic(A, t):
    p, d = A.p, A.d
    pows = [A.one]
    cur = A.one
    while len(pows) <= d:
        cur = A.mul(cur, t)
        test = pows + [cur]
        rb = rref_fp([list(x) for x in test], p)
        if len(rb) < len(test):
            break
        pows.append(cur)
    return pows


def strong_degree_generic(A, t, ops=None):
    p, d = A.p, A.d
    if ops is None:
        ops = ops_generic(A)
    pows = powers_until_dep_generic(A, t)
    n = len(pows) - 1
    full_cols = []
    for op in ops:
        col = []
        for pw in pows:
            col.extend(apply_op_generic(op, pw, p))
        full_cols.append(col)
    best = -1
    for ntest in range(n + 1):
        L = d * (ntest + 1)
        srb = rref_fp([col[:L] for col in full_cols], p)
        ok = True
        for i in range(ntest + 1):
            target = [0] * L
            target[i * d + A.unit] = 1
            if not in_span_fp(target, srb, p):
                ok = False
                break
        if ok:
            best = ntest
        else:
            break
    return best + 1
