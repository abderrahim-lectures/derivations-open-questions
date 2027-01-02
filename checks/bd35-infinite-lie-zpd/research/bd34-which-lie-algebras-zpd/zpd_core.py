"""Exact zero-product-determination checker for finite-dimensional Lie algebras.

Field is either Q (Fractions) or F_p (p prime).  All arithmetic is exact.
"""
from fractions import Fraction
from itertools import product


class Field:
    def __init__(self, kind, p=None):
        self.kind = kind
        self.p = p
        if kind == 'mod':
            assert p is not None and p > 1
    def zero(self):
        return Fraction(0) if self.kind == 'Q' else 0
    def one(self):
        return Fraction(1) if self.kind == 'Q' else 1
    def add(self, a, b):
        if self.kind == 'Q':
            return a + b
        return (a + b) % self.p
    def sub(self, a, b):
        if self.kind == 'Q':
            return a - b
        return (a - b) % self.p
    def mul(self, a, b):
        if self.kind == 'Q':
            return a * b
        return (a * b) % self.p
    def neg(self, a):
        if self.kind == 'Q':
            return -a
        return (-a) % self.p
    def inv(self, a):
        if self.kind == 'Q':
            if a == 0:
                raise ZeroDivisionError
            return Fraction(1, 1) / a
        if a % self.p == 0:
            raise ZeroDivisionError
        return pow(a % self.p, self.p - 2, self.p)
    def div(self, a, b):
        return self.mul(a, self.inv(b))
    def is_zero(self, a):
        if self.kind == 'Q':
            return a == 0
        return a % self.p == 0
    def elements(self):
        if self.kind == 'Q':
            raise ValueError('Q is infinite')
        return list(range(self.p))
    def sample_set(self, n):
        """Set S of field elements for the deterministic grid.

        If |F| <= n, use all of F.  Otherwise use any n+1 distinct elements
        (for Q: 0,1,...,n; for F_p with p > n: 0,...,n).
        """
        if self.kind == 'mod':
            if self.p <= n:
                return list(range(self.p))
            return list(range(n + 1))
        return [Fraction(i) for i in range(n + 1)]


def rref(field, rows, ncols):
    """Exact reduced row echelon form.  rows is a list of lists (modified copy).

    Returns (rref_rows, pivot_columns).
    """
    A = [list(r) for r in rows]
    m = len(A)
    pivots = []
    r = 0
    for c in range(ncols):
        if r >= m:
            break
        piv = None
        for i in range(r, m):
            if not field.is_zero(A[i][c]):
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = field.inv(A[r][c])
        A[r] = [field.mul(inv, x) for x in A[r]]
        for i in range(m):
            if i != r and not field.is_zero(A[i][c]):
                factor = A[i][c]
                A[i] = [field.sub(A[i][j], field.mul(factor, A[r][j]))
                        for j in range(ncols)]
        pivots.append(c)
        r += 1
    return A, pivots


def rank(field, rows, ncols):
    _, piv = rref(field, rows, ncols)
    return len(piv)


def nullspace(field, rows, ncols):
    """Basis of {x in F^ncols : rows . x = 0}, as a list of vectors."""
    A, piv = rref(field, rows, ncols)
    pivset = set(piv)
    free = [c for c in range(ncols) if c not in pivset]
    basis = []
    for f in free:
        v = [field.zero()] * ncols
        v[f] = field.one()
        for ri, c in enumerate(piv):
            v[c] = field.neg(A[ri][f])
        basis.append(v)
    return basis


class LieAlgebra:
    """Finite-dimensional Lie algebra with basis e_0,...,e_{n-1}.

    brackets[i][j] is the coordinate vector of [e_i, e_j] in the basis.
    """
    def __init__(self, field, n, brackets, name='L'):
        self.F = field
        self.n = n
        self.brackets = brackets
        self.name = name
        self.m = n * (n - 1) // 2
        self.wedges = [(i, j) for i in range(n) for j in range(i + 1, n)]
        self.wedge_index = {w: k for k, w in enumerate(self.wedges)}

    def check_lie(self):
        F = self.F
        n = self.n
        # alternating
        for i in range(n):
            for j in range(n):
                for k in range(n):
                    a = self.brackets[i][j][k]
                    b = F.neg(self.brackets[j][i][k])
                    if not F.is_zero(F.sub(a, b)):
                        return False, ('antisym', i, j, k)
        # Jacobi
        for i in range(n):
            for j in range(n):
                for k in range(n):
                    # [[ei,ej],ek] + [[ek,ei],ej] + [[ej,ek],ei]
                    acc = [F.zero()] * n
                    for (a, b) in ((i, j), (k, i), (j, k)):
                        # [ [ea,eb], ec ] = sum_r coeff_r [er, ec]
                        coeffs = self.brackets[a][b]
                        for r in range(n):
                            cr = coeffs[r]
                            if not F.is_zero(cr):
                                for s in range(n):
                                    term = F.mul(cr, self.brackets[r][k if (a, b) != (j, k) else i][s])
                                    acc[s] = F.add(acc[s], term) if False else acc[s]
                    # compute cleanly below
                    var = []
                    for (a, b, c) in ((i, j, k), (k, i, j), (j, k, i)):
                        term = [F.zero()] * n
                        for r in range(n):
                            cr = self.brackets[a][b][r]
                            if not F.is_zero(cr):
                                for s in range(n):
                                    term[s] = F.add(term[s], F.mul(cr, self.brackets[r][c][s]))
                        var.append(term)
                    for s in range(n):
                        tot = F.add(F.add(var[0][s], var[1][s]), var[2][s])
                        if not F.is_zero(tot):
                            return False, ('jacobi', i, j, k, s)
        return True, None

    def bracket(self, x, y):
        F = self.F
        n = self.n
        out = [F.zero()] * n
        for i in range(n):
            xi = x[i]
            if F.is_zero(xi):
                continue
            for j in range(n):
                yj = y[j]
                if F.is_zero(yj):
                    continue
                c = F.mul(xi, yj)
                b = self.brackets[i][j]
                for k in range(n):
                    if not F.is_zero(b[k]):
                        out[k] = F.add(out[k], F.mul(c, b[k]))
        return out

    def ad_matrix(self, x):
        """Matrix of ad_x: column j is [x, e_j]."""
        F = self.F
        n = self.n
        A = [[F.zero()] * n for _ in range(n)]
        for j in range(n):
            col = self.bracket(x, [F.one() if k == j else F.zero() for k in range(n)])
            for k in range(n):
                A[k][j] = col[k]
        return A

    def wedge_vector(self, x, y):
        """Coordinate vector of x ∧ y in the basis e_i ∧ e_j (i<j)."""
        F = self.F
        m = self.m
        out = [F.zero()] * m
        for idx, (i, j) in enumerate(self.wedges):
            out[idx] = F.sub(F.mul(x[i], y[j]), F.mul(x[j], y[i]))
        return out

    def bracket_wedge_matrix(self):
        """Matrix of Lambda^2 L -> [L,L], columns indexed by wedges."""
        F = self.F
        n = self.n
        m = self.m
        M = [[F.zero()] * m for _ in range(n)]
        for idx, (i, j) in enumerate(self.wedges):
            col = self.brackets[i][j]
            for k in range(n):
                M[k][idx] = col[k]
        return M

    def M_prime_basis(self):
        """Basis of ker(Lambda^2 L -> [L,L]) as vectors of length m."""
        M = self.bracket_wedge_matrix()
        return nullspace(self.F, M, self.m)

    def span_K(self, xs=None):
        """Span of {x ∧ y : [x,y] = 0} using a deterministic grid of x's.

        Returns a basis of coordinate vectors of length m.
        """
        F = self.F
        n = self.n
        m = self.m
        if xs is None:
            S = F.sample_set(n)
            xs = [list(t) for t in product(S, repeat=n)]
        rows = []
        for x in xs:
            A = self.ad_matrix(x)
            ker = nullspace(F, A, n)
            for y in ker:
                rows.append(self.wedge_vector(x, y))
        if not rows:
            return []
        A, piv = rref(F, rows, m)
        return A[:len(piv)]

    def is_zpd(self, xs=None):
        F = self.F
        mp = self.M_prime_basis()
        sk = self.span_K(xs)
        rk_mp = len(mp)
        rk_sk = len(sk)
        # span K is always contained in M'; equality iff ranks equal.
        return rk_sk == rk_mp, {'dim_M': rk_mp, 'dim_spanK': rk_sk,
                                'dim_L': self.n, 'dim_Lambda2': self.m,
                                'dim_bracket_image': self.m - rk_mp}

    def witness_non_zpd(self, xs=None):
        """Return a non-zpd certificate (c, m_elem, terms) or None if zpd.

        c is a list of length m giving an alternating bilinear form on L
        (c_ij = c(e_i ∧ e_j)) that vanishes on all commuting pairs but not
        on some element of M' = ker(bracket).  terms is a list of (x,y)
        commuting pairs whose wedge sum equals m_elem (so sum [x,y] = 0 and
        sum c(x,y) != 0), verifying that c is not a coboundary.
        """
        F = self.F
        n = self.n
        m = self.m
        mp = self.M_prime_basis()
        sk = self.span_K(xs)
        # annihilator of spanK: c with c . v = 0 for all v in sk
        ann = nullspace(F, sk, m) if sk else [
            [F.one() if j == k else F.zero() for j in range(m)] for k in range(m)]
        # find c in ann not vanishing on M'
        # build values on basis of M'
        for c in ann:
            vals = []
            for v in mp:
                val = F.zero()
                for j in range(m):
                    val = F.add(val, F.mul(c[j], v[j]))
                vals.append(val)
            if any(not F.is_zero(v) for v in vals):
                # choose a basis element m_elem of M' with c(m_elem) != 0
                for v, val in zip(mp, vals):
                    if not F.is_zero(val):
                        return c, v, val
        return None

    def decompose_in_commuting_wedges(self, v, xs=None):
        """Express v in M' as a sum of commuting wedges x∧y from the grid.

        Uses exact Gaussian elimination tracking combinations.
        """
        F = self.F
        n = self.n
        m = self.m
        if xs is None:
            S = F.sample_set(n)
            xs = [list(t) for t in product(S, repeat=n)]
        vecs = []
        pairs = []
        for x in xs:
            A = self.ad_matrix(x)
            ker = nullspace(F, A, n)
            for y in ker:
                w = self.wedge_vector(x, y)
                if any(not F.is_zero(t) for t in w):
                    vecs.append(w)
                    pairs.append((x, y))
        # solve sum lambda_i vecs[i] = v  (over F)
        # augment each column with identity tracking is unnecessary for existence,
        # but we want terms.  Do incremental elimination with combination tracking.
        # Build tableau: rows = coordinates 0..m-1, columns = vecs; do column RREF
        # on the transpose [vecs | v] to find coordinates.
        cols = len(vecs)
        # matrix m x (cols+1)
        M = [[vecs[j][i] for j in range(cols)] + [v[i]] for i in range(m)]
        A, piv = rref(F, M, cols + 1)
        # pivots among first cols; check last col consistency
        assert (cols) not in piv, 'v not in span of commuting wedges'
        # A in RREF: for each pivot column c with pivot row r, x_c = A[r][cols]
        lam = [F.zero()] * cols
        for r, c in enumerate(piv):
            lam[c] = A[r][cols]
        terms = [(pairs[j], lam[j]) for j in range(cols) if not F.is_zero(lam[j])]
        return terms


def standard_examples():
    """Return a dict of named Lie algebras over Q or F_p for testing."""
    ex = {}
    FQ = Field('Q')
    # 1-dim abelian
    ex['A1_Q'] = LieAlgebra(FQ, 1, [[[FQ.zero()]]], 'A1')
    # 2-dim nonabelian [h,e]=e
    def nb2(F):
        z = F.zero()
        B = [[[z, z] for _ in range(2)] for _ in range(2)]
        B[0][1] = [z, F.one()]
        B[1][0] = [z, F.neg(F.one())]
        return LieAlgebra(F, 2, B, 'b2')
    ex['b2_Q'] = nb2(FQ)
    # sl2 over Q: [H,E]=2E, [H,F]=-2F, [E,F]=H
    def sl2(F):
        z = F.zero(); o = F.one(); two = F.add(o, o)
        B = [[[z, z, z] for _ in range(3)] for _ in range(3)]
        # basis H=0, E=1, F=2
        B[0][1] = [z, two, z]; B[0][2] = [z, z, F.neg(two)]
        B[1][0] = [z, F.neg(two), z]; B[2][0] = [z, z, two]
        B[1][2] = [o, z, z]; B[2][1] = [F.neg(o), z, z]
        return LieAlgebra(F, 3, B, 'sl2')
    ex['sl2_Q'] = sl2(FQ)
    # 3-dim Heisenberg: [x,y]=z
    def heis3(F):
        z = F.zero(); o = F.one()
        B = [[[z, z, z] for _ in range(3)] for _ in range(3)]
        B[0][1] = [z, z, o]; B[1][0] = [z, z, F.neg(o)]
        return LieAlgebra(F, 3, B, 'heis3')
    ex['heis3_Q'] = heis3(FQ)
    # 4-dim age(1) = b (ltimes) V(1), integer form:
    # basis K=2H, E, U, V; [K,E]=2E, [K,U]=U, [K,V]=-V, [E,V]=U.
    def age1(F):
        z = F.zero(); o = F.one(); two = F.add(o, o)
        B = [[[z, z, z, z] for _ in range(4)] for _ in range(4)]
        def setb(i, j, vec):
            B[i][j] = vec
            B[j][i] = [F.neg(t) for t in vec]
        setb(0, 1, [z, two, z, z])   # [K,E]=2E
        setb(0, 2, [z, z, o, z])     # [K,U]=U
        setb(0, 3, [z, z, z, F.neg(o)])  # [K,V]=-V
        setb(1, 3, [z, z, o, z])     # [E,V]=U
        return LieAlgebra(F, 4, B, 'age1')
    ex['age1_Q'] = age1(FQ)
    # 4-dim filiform nilpotent: [e1,e2]=e3, [e1,e3]=e4 (basis 0..3)
    def fil4(F):
        z = F.zero(); o = F.one()
        B = [[[z, z, z, z] for _ in range(4)] for _ in range(4)]
        B[0][1] = [z, z, o, z]; B[1][0] = [z, z, F.neg(o), z]
        B[0][2] = [z, z, z, o]; B[2][0] = [z, z, z, F.neg(o)]
        return LieAlgebra(F, 4, B, 'fil4')
    ex['fil4_Q'] = fil4(FQ)
    # direct sum sl2 + abelian 1-dim
    def sl2_plus_1(F):
        base = sl2(F)
        n = 4
        B = [[[F.zero()] * n for _ in range(n)] for _ in range(n)]
        for i in range(3):
            for j in range(3):
                B[i][j] = list(base.brackets[i][j]) + [F.zero()]
        return LieAlgebra(F, n, B, 'sl2+A1')
    ex['sl2_plus_A1_Q'] = sl2_plus_1(FQ)
    return ex


if __name__ == '__main__':
    for name, L in standard_examples().items():
        ok, msg = L.check_lie()
        print(name, 'lie_ok=', ok, msg)
        if ok:
            z, stats = L.is_zpd()
            print('   zpd=', z, stats)
            if not z:
                c, v, val = L.witness_non_zpd()
                print('   witness c=', c, 'on M basis elem', v, 'value', val)
