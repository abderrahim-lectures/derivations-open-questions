#!/usr/bin/env python3
"""Exact linear algebra for BD-74 (Larson reflexivity question).

Fields: Q (fractions.Fraction), prime fields F_p, and finite extensions
F_{p^d} == F_p[t]/(m(t)) with a monic irreducible m.

All arithmetic is exact (integer / Fraction / finite-field tuple arithmetic).
No floating point and no randomized decisions are used.

Definitions implemented:
  A finite-dimensional associative F-algebra A with basis e_0,...,e_{n-1}.
  Der(A) = {F-linear d : d(xy)=d(x)y+x d(y)} (a subspace of End_F(A)).
  Ref(Der(A)) = {T in End_F(A) : for all x in A there exists d in Der(A)
                 with T(x)=d(x)}.
Over F_p or F_{p^d} the closure is computed by ENUMERATING ALL x in A.
Over Q the checker only uses finite grids to obtain the SOUND upper bound
  Der(A) subset Ref(Der(A)) subset {T : T(x) in Der(A)(x) for all grid x}.
If that upper bound has the same dimension as Der(A), then Der(A)=Ref(Der(A))
is proved (no unproved claim about the grid). Non-reflexivity over Q is
certified separately by explicit symbolic witness formulas, never by a grid.
"""

from fractions import Fraction
from itertools import product


class Field:
    pass


class QQ(Field):
    zero = staticmethod(lambda: Fraction(0))
    one = staticmethod(lambda: Fraction(1))
    add = staticmethod(lambda a, b: a + b)
    sub = staticmethod(lambda a, b: a - b)
    mul = staticmethod(lambda a, b: a * b)
    neg = staticmethod(lambda a: -a)
    @staticmethod
    def inv(a):
        if a == 0:
            raise ZeroDivisionError("0 in Q")
        return Fraction(1, 1) / a
    iszero = staticmethod(lambda a: a == 0)
    norm = staticmethod(lambda a: a if isinstance(a, Fraction) else Fraction(a))
    elt = staticmethod(lambda a: Fraction(a))
    name = "Q"
    char = 0
    size = None
    def elements(self):
        raise ValueError("Q is infinite")


class Fp(Field):
    def __init__(self, p):
        assert p >= 2
        self.p = p
    def zero(self): return 0
    def one(self): return 1
    def add(self, a, b): return (a + b) % self.p
    def sub(self, a, b): return (a - b) % self.p
    def mul(self, a, b): return (a * b) % self.p
    def neg(self, a): return (-a) % self.p
    def inv(self, a):
        a = a % self.p
        if a == 0:
            raise ZeroDivisionError("0 in F_p")
        return pow(a, self.p - 2, self.p)
    def iszero(self, a): return a % self.p == 0
    def norm(self, a): return a % self.p
    def elt(self, a): return a % self.p
    @property
    def name(self): return f"F_{self.p}"
    @property
    def char(self): return self.p
    @property
    def size(self): return self.p
    def elements(self): return list(range(self.p))


class FiniteExtension(Field):
    """F_{p^d} = F_p[t]/(modpoly), modpoly monic irreducible of degree d.
    Elements are tuples of length d (coefficients of 1,t,...,t^{d-1})."""
    def __init__(self, p, modpoly):
        self.p = p
        self.modpoly = tuple(modpoly)
        self.d = len(modpoly) - 1
        assert modpoly[-1] == 1
    def _trim(self, a):
        a = [x % self.p for x in a]
        while len(a) > 1 and a[-1] == 0:
            a.pop()
        return a
    def _divmod(self, a, b):
        a = self._trim(a); b = self._trim(b)
        assert any(b)
        p = self.p
        invlead = pow(b[-1], p - 2, p)
        q = [0] * max(1, len(a) - len(b) + 1)
        r = a[:]
        while len(r) >= len(b) and any(r):
            shift = len(r) - len(b)
            coef = (r[-1] * invlead) % p
            q[shift] = coef
            if coef:
                for i, bi in enumerate(b):
                    r[shift + i] = (r[shift + i] - coef * bi) % p
            r = self._trim(r)
        return self._trim(q), self._trim(r)
    def _reduce(self, a):
        a = self._trim(a)
        _, r = self._divmod(a, list(self.modpoly))
        r = [x % self.p for x in r] + [0] * self.d
        return tuple(r[:self.d])
    def zero(self): return tuple([0] * self.d)
    def one(self): return tuple([1] + [0] * (self.d - 1))
    def add(self, a, b): return tuple((a[i] + b[i]) % self.p for i in range(self.d))
    def sub(self, a, b): return tuple((a[i] - b[i]) % self.p for i in range(self.d))
    def neg(self, a): return tuple((-a[i]) % self.p for i in range(self.d))
    def mul(self, a, b):
        prod = [0] * (2 * self.d - 1)
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    if bj:
                        prod[i + j] = (prod[i + j] + ai * bj) % self.p
        return self._reduce(prod)
    def inv(self, a):
        if all(x == 0 for x in a):
            raise ZeroDivisionError("0 in finite field")
        p = self.p
        r0, r1 = list(self.modpoly), self._trim(list(a))
        s0, s1 = [1], [0]
        while any(r1):
            q, r2 = self._divmod(r0, r1)
            prod = [0] * (len(q) + len(s1) - 1)
            for i, qi in enumerate(q):
                for j, sj in enumerate(s1):
                    prod[i + j] = (prod[i + j] + qi * sj) % p
            L = max(len(s0), len(prod))
            s2 = [((s0[i] if i < len(s0) else 0) - (prod[i] if i < len(prod) else 0)) % p
                  for i in range(L)]
            r0, r1 = r1, r2
            s0, s1 = s1, self._trim(s2)
        r0 = self._trim(r0)
        assert len(r0) == 1 and r0[0] != 0, r0
        invc = pow(r0[0], p - 2, p)
        s = [(x * invc) % p for x in s0]
        return self._reduce(s)
    def iszero(self, a): return all(x == 0 for x in a)
    def norm(self, a): return tuple(x % self.p for x in a)
    def elt(self, a):
        if isinstance(a, int):
            return (a % self.p,) + tuple([0] * (self.d - 1))
        return tuple(x % self.p for x in a)
    @property
    def name(self): return f"F_{self.p}^{self.d}"
    @property
    def char(self): return self.p
    @property
    def size(self): return self.p ** self.d
    def elements(self):
        return [tuple(x) for x in product(range(self.p), repeat=self.d)]


# ---------------- linear algebra ----------------
def rref(F, rows, ncols=None):
    if ncols is None:
        ncols = len(rows[0]) if rows else 0
    rows = [list(r) + [F.zero()] * (ncols - len(r)) for r in rows]
    m = len(rows)
    piv = []
    r = 0
    for c in range(ncols):
        if r >= m:
            break
        pivrow = None
        for i in range(r, m):
            if not F.iszero(rows[i][c]):
                pivrow = i
                break
        if pivrow is None:
            continue
        rows[r], rows[pivrow] = rows[pivrow], rows[r]
        inv = F.inv(rows[r][c])
        rows[r] = [F.mul(inv, x) for x in rows[r]]
        for i in range(m):
            if i != r and not F.iszero(rows[i][c]):
                fac = rows[i][c]
                rows[i] = [F.sub(rows[i][j], F.mul(fac, rows[r][j])) for j in range(ncols)]
        piv.append(c)
        r += 1
    return rows[:r], piv


def nullspace(F, rows, ncols):
    rows = [list(r) + [F.zero()] * (ncols - len(r)) for r in rows]
    rr, piv = rref(F, rows, ncols)
    pivset = set(piv)
    free = [c for c in range(ncols) if c not in pivset]
    basis = []
    for fc in free:
        v = [F.zero()] * ncols
        v[fc] = F.one()
        for i, pc in enumerate(piv):
            v[pc] = F.neg(rr[i][fc])
        basis.append(v)
    return basis


def rank(F, rows, ncols=None):
    if not rows:
        return 0
    if ncols is None:
        ncols = len(rows[0])
    _, piv = rref(F, rows, ncols)
    return len(piv)


class Algebra:
    def __init__(self, F, n, mult, name, unit=None, check_associative=True):
        self.F = F
        self.n = n
        self.name = name
        self.unit = unit
        self.mult = [[[F.norm(c) for c in mult[i][j]] for j in range(n)] for i in range(n)]
        if check_associative:
            self.check_assoc()
        if unit is not None:
            for j in range(n):
                assert self.mult[unit][j][j] == F.one()
                assert self.mult[j][unit][j] == F.one()
                for k in range(n):
                    if k != j:
                        assert F.iszero(self.mult[unit][j][k])
                        assert F.iszero(self.mult[j][unit][k])
    def check_assoc(self):
        F = self.F; n = self.n
        for i in range(n):
            for j in range(n):
                for k in range(n):
                    left = [F.zero()] * n
                    for a in range(n):
                        c = self.mult[i][j][a]
                        if not F.iszero(c):
                            for t in range(n):
                                left[t] = F.add(left[t], F.mul(c, self.mult[a][k][t]))
                    right = [F.zero()] * n
                    for b in range(n):
                        c = self.mult[j][k][b]
                        if not F.iszero(c):
                            for t in range(n):
                                right[t] = F.add(right[t], F.mul(self.mult[i][b][t], c))
                    assert left == right, (self.name, i, j, k)
    def mul(self, x, y):
        F = self.F; n = self.n
        out = [F.zero()] * n
        for i in range(n):
            if F.iszero(x[i]):
                continue
            for j in range(n):
                if F.iszero(y[j]):
                    continue
                c = F.mul(x[i], y[j])
                for k in range(n):
                    if not F.iszero(self.mult[i][j][k]):
                        out[k] = F.add(out[k], F.mul(c, self.mult[i][j][k]))
        return out
    def apply(self, M, x):
        F = self.F; n = self.n
        out = [F.zero()] * n
        for k in range(n):
            s = F.zero()
            for i in range(n):
                if not F.iszero(M[k][i]) and not F.iszero(x[i]):
                    s = F.add(s, F.mul(M[k][i], x[i]))
            out[k] = s
        return out


def derivation_basis(A):
    F = A.F; n = A.n
    rows = []
    for i in range(n):
        for j in range(n):
            for t in range(n):
                row = [F.zero()] * (n * n)
                for s in range(n):
                    c = A.mult[i][j][s]
                    if not F.iszero(c):
                        row[t * n + s] = F.add(row[t * n + s], c)
                for a in range(n):
                    c = A.mult[a][j][t]
                    if not F.iszero(c):
                        row[a * n + i] = F.sub(row[a * n + i], c)
                for b in range(n):
                    c = A.mult[i][b][t]
                    if not F.iszero(c):
                        row[b * n + j] = F.sub(row[b * n + j], c)
                if any(not F.iszero(x) for x in row):
                    rows.append(row)
    vecs = nullspace(F, rows, n * n)
    return [[[v[k * n + i] for i in range(n)] for k in range(n)] for v in vecs]


def is_derivation(A, M):
    F = A.F; n = A.n
    for i in range(n):
        ei = [F.one() if k == i else F.zero() for k in range(n)]
        for j in range(n):
            ej = [F.one() if k == j else F.zero() for k in range(n)]
            lhs = A.apply(M, A.mult[i][j])
            r1 = A.mul(A.apply(M, ei), ej)
            r2 = A.mul(ei, A.apply(M, ej))
            rhs = [F.add(r1[k], r2[k]) for k in range(n)]
            if lhs != rhs:
                return False
    return True


class IncrementalRowSpace:
    """Maintains an RREF basis of a row space, one row at a time."""
    def __init__(self, F, ncols):
        self.F = F; self.ncols = ncols
        self.rows = []; self.piv = []
    def add(self, row):
        F = self.F; n = self.ncols
        v = list(row) + [F.zero()] * (n - len(row))
        for r, p in zip(self.rows, self.piv):
            if not F.iszero(v[p]):
                fac = v[p]
                v = [F.sub(v[j], F.mul(fac, r[j])) for j in range(n)]
        p = None
        for j in range(n):
            if not F.iszero(v[j]):
                p = j; break
        if p is None:
            return False
        inv = F.inv(v[p])
        v = [F.mul(inv, x) for x in v]
        for i, r in enumerate(self.rows):
            if not F.iszero(r[p]):
                fac = r[p]
                self.rows[i] = [F.sub(r[j], F.mul(fac, v[j])) for j in range(n)]
        pos = 0
        while pos < len(self.piv) and self.piv[pos] < p:
            pos += 1
        self.piv.insert(pos, p); self.rows.insert(pos, v)
        return True
    def rank(self):
        return len(self.rows)
    def nullspace(self):
        F = self.F; n = self.ncols
        pivset = set(self.piv)
        free = [c for c in range(n) if c not in pivset]
        basis = []
        for fc in free:
            v = [F.zero()] * n
            v[fc] = F.one()
            for r, p in zip(self.rows, self.piv):
                v[p] = F.neg(r[fc])
            basis.append(v)
        return basis


def closure_finite_field(A, D, verbose=False):
    F = A.F; n = A.n
    assert F.size is not None
    elems = F.elements()
    ncols = n * n
    target = ncols - len(D)
    rs = IncrementalRowSpace(F, ncols)
    for xt in product(elems, repeat=n):
        x = list(xt)
        cols = [A.apply(M, x) for M in D]
        if cols:
            ann = nullspace(F, [[col[i] for i in range(n)] for col in cols], n)
        else:
            ann = [[F.one() if i == j else F.zero() for j in range(n)] for i in range(n)]
        for lam in ann:
            row = [F.zero()] * ncols
            nz = False
            for k in range(n):
                if F.iszero(lam[k]):
                    continue
                for i in range(n):
                    if not F.iszero(x[i]):
                        row[k * n + i] = F.add(row[k * n + i], F.mul(lam[k], x[i]))
                        nz = True
            if nz:
                rs.add(row)
        if rs.rank() >= target:
            break
    vecs = rs.nullspace()
    mats = [[[v[k * n + i] for i in range(n)] for k in range(n)] for v in vecs]
    if verbose:
        print(f"  [finite-field closure {A.name}: dimDer={len(D)} dimRef={len(mats)}]")
    return mats


def upper_enclosure_grid_Q(A, D, values=None):
    """SOUND upper bound Der(A) subset Ref(Der(A)) subset returned subspace."""
    F = A.F; n = A.n
    if values is None:
        values = list(range(n + 1))
    ncols = n * n
    target = ncols - len(D)
    rs = IncrementalRowSpace(F, ncols)
    for xt in product(values, repeat=n):
        x = [F.elt(v) for v in xt]
        cols = [A.apply(M, x) for M in D]
        if cols:
            ann = nullspace(F, [[col[i] for i in range(n)] for col in cols], n)
        else:
            ann = [[F.one() if i == j else F.zero() for j in range(n)] for i in range(n)]
        for lam in ann:
            row = [F.zero()] * ncols
            nz = False
            for k in range(n):
                if F.iszero(lam[k]):
                    continue
                for i in range(n):
                    if not F.iszero(x[i]):
                        row[k * n + i] = F.add(row[k * n + i], F.mul(lam[k], x[i]))
                        nz = True
            if nz:
                rs.add(row)
        if rs.rank() >= target:
            # equality Der = upper enclosure already certified
            break
    vecs = rs.nullspace()
    return [[[v[k * n + i] for i in range(n)] for k in range(n)] for v in vecs]


def in_span(F, vec, basis):
    if not basis:
        return all(F.iszero(x) for x in vec)
    return rank(F, [list(b) for b in basis] + [list(vec)], len(vec)) == rank(F, basis, len(vec))


def T_is_local_finite_field(A, D, T):
    F = A.F; n = A.n
    for xt in product(F.elements(), repeat=n):
        x = list(xt)
        tx = A.apply(T, x)
        cols = [A.apply(M, x) for M in D]
        if not in_span(F, tx, cols):
            return False, x
    return True, None


# ---------------- constructors ----------------
def zero_mult(F, n):
    return [[[F.zero()] * n for _ in range(n)] for _ in range(n)]


def trunc_poly(F, n):
    M = zero_mult(F, n)
    for i in range(n):
        for j in range(n):
            if i + j < n:
                M[i][j][i + j] = F.one()
    return Algebra(F, n, M, f"{F.name}[x]/(x^{n})", unit=0)


def matrix_algebra(F, n):
    N = n * n; M = zero_mult(F, N)
    def idx(i, j): return i * n + j
    for i in range(n):
        for j in range(n):
            for k in range(n):
                for l in range(n):
                    if j == k:
                        M[idx(i, j)][idx(k, l)][idx(i, l)] = F.one()
    # unit is not a single basis vector unless n=1; store sum implicitly
    return Algebra(F, N, M, f"M_{n}({F.name})", unit=None)


def triangular(F, n):
    pairs = [(i, j) for i in range(n) for j in range(i, n)]
    ind = {p: k for k, p in enumerate(pairs)}
    N = len(pairs); M = zero_mult(F, N)
    for (i, j) in pairs:
        for (k, l) in pairs:
            if j == k:
                out = (i, l)
                if out in ind:
                    M[ind[(i, j)]][ind[(k, l)]][ind[out]] = F.one()
    return Algebra(F, N, M, f"T_{n}({F.name})", unit=None)


def radical_square_zero_unital(F, d):
    n = d + 1; M = zero_mult(F, n); u = 0
    for j in range(n):
        M[u][j][j] = F.one(); M[j][u][j] = F.one()
    return Algebra(F, n, M, f"{F.name} + R^{d}_0 (R^2=0)", unit=u)


def commutative_sqzero_free(F):
    n = 4; M = zero_mult(F, n); u = 0
    for j in range(n):
        M[u][j][j] = F.one(); M[j][u][j] = F.one()
    M[1][2][3] = F.one(); M[2][1][3] = F.one()
    return Algebra(F, n, M, f"{F.name}[x,y]/(x^2,y^2)", unit=u)


def direct_product(F, A, B):
    nA, nB = A.n, B.n
    n = nA + nB; M = zero_mult(F, n)
    for i in range(nA):
        for j in range(nA):
            for k in range(nA):
                M[i][j][k] = A.mult[i][j][k]
    for i in range(nB):
        for j in range(nB):
            for k in range(nB):
                M[nA + i][nA + j][nA + k] = B.mult[i][j][k]
    return Algebra(F, n, M, f"({A.name}) x ({B.name})", unit=None)


def field_extension_algebra(Fp_field, modpoly):
    # Field extension K = F_p[t]/(modpoly) viewed as a d-dimensional F_p-algebra.
    K = FiniteExtension(Fp_field.p, modpoly)
    d = K.d
    M = zero_mult(Fp_field, d)
    basis = [tuple(1 if j == i else 0 for j in range(d)) for i in range(d)]
    for i in range(d):
        for j in range(d):
            coords = K.mul(basis[i], basis[j])  # K element = coordinate tuple over F_p
            for k in range(d):
                M[i][j][k] = Fp_field.elt(coords[k])
    return Algebra(Fp_field, d, M, f"F_{Fp_field.p}^{d}=F_{Fp_field.p}[t]/({modpoly})", unit=0)


def quiver_radical_square_zero(F, nverts, arrows, name):
    N = nverts + len(arrows); M = zero_mult(F, N)
    for i in range(nverts):
        M[i][i][i] = F.one()
    for ai, (s, t) in enumerate(arrows):
        k = nverts + ai
        M[s][k][k] = F.one(); M[k][t][k] = F.one()
    return Algebra(F, N, M, name, unit=None)


def group_algebra(F, table, name):
    n = len(table)
    M = zero_mult(F, n)
    for i in range(n):
        for j in range(n):
            M[i][j][table[i][j]] = F.one()
    return Algebra(F, n, M, name, unit=table[0][0] if table[0][0] == 0 else None)


# ---------------- rational function field F_p(u) and inseparable cubic ----------------s
def _ptrim(a, p):
    a = [x % p for x in a]
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a

def _padd(a, b, p):
    n = max(len(a), len(b))
    return _ptrim([((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p for i in range(n)], p)

def _psub(a, b, p):
    n = max(len(a), len(b))
    return _ptrim([((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % p for i in range(n)], p)

def _pmul(a, b, p):
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    out[i + j] = (out[i + j] + ai * bj) % p
    return _ptrim(out, p)

def _pdivmod(a, b, p):
    a = _ptrim(a, p); b = _ptrim(b, p)
    if b == [0]:
        raise ZeroDivisionError("polynomial division by zero")
    if len(a) < len(b):
        return [0], a
    invlead = pow(b[-1], p - 2, p)
    q = [0] * (len(a) - len(b) + 1)
    r = a[:]
    while len(r) >= len(b) and r != [0]:
        sh = len(r) - len(b)
        coef = (r[-1] * invlead) % p
        q[sh] = coef
        if coef:
            for i, bi in enumerate(b):
                r[sh + i] = (r[sh + i] - coef * bi) % p
        r = _ptrim(r, p)
    return _ptrim(q, p), r

def _pmonic(a, p):
    a = _ptrim(a, p)
    if a == [0]:
        return a
    inv = pow(a[-1], p - 2, p)
    return [(x * inv) % p for x in a]

def _pgcd(a, b, p):
    a = _ptrim(a, p); b = _ptrim(b, p)
    while b != [0]:
        _, r = _pdivmod(a, b, p)
        a, b = b, r
    return _pmonic(a, p)


class RatFuncFp(Field):
    """The rational function field F_p(u). Elements are canonical pairs
    (numerator tuple, denominator tuple) of polynomials over F_p."""
    def __init__(self, p):
        self.p = p
        self._zero = ((0,), (1,))
        self._one = ((1,), (1,))
        self._u = ((0, 1), (1,))
    def _normalize(self, num, den):
        p = self.p
        num = _ptrim(list(num), p); den = _ptrim(list(den), p)
        if den == [0]:
            raise ZeroDivisionError("zero denominator")
        if num == [0]:
            return ((0,), (1,))
        g = _pgcd(num, den, p)
        num, _ = _pdivmod(num, g, p)
        den, _ = _pdivmod(den, g, p)
        inv = pow(den[-1], p - 2, p)
        num = tuple((x * inv) % p for x in num)
        den = tuple((x * inv) % p for x in den)
        return (num, den)
    def zero(self): return self._zero
    def one(self): return self._one
    def u(self): return self._u
    def add(self, a, b):
        an, ad = a; bn, bd = b; p = self.p
        return self._normalize(_padd(_pmul(an, bd, p), _pmul(bn, ad, p), p), _pmul(ad, bd, p))
    def sub(self, a, b):
        an, ad = a; bn, bd = b; p = self.p
        return self._normalize(_psub(_pmul(an, bd, p), _pmul(bn, ad, p), p), _pmul(ad, bd, p))
    def neg(self, a):
        p = self.p
        return self._normalize([(-x) % p for x in a[0]], a[1])
    def mul(self, a, b):
        an, ad = a; bn, bd = b; p = self.p
        return self._normalize(_pmul(an, bn, p), _pmul(ad, bd, p))
    def inv(self, a):
        if self.iszero(a):
            raise ZeroDivisionError("0 in F_p(u)")
        return self._normalize(a[1], a[0])
    def iszero(self, a): return a[0] == (0,)
    def norm(self, a): return a
    def elt(self, c):
        if isinstance(c, int):
            return self._normalize([c % self.p], [1])
        return a if False else c
    @property
    def name(self): return f"F_{self.p}(u)"
    @property
    def char(self): return self.p
    @property
    def size(self): return None
    def elements(self): raise ValueError("F_p(u) is infinite")


def inseparable_cubic_algebra(p=3):
    """K = F_p(u)[b]/(b^3-u) in char p=3, viewed as a 3-dimensional algebra
    over K0=F_p(u) with basis 1,b,b^2."""
    K0 = RatFuncFp(p)
    u = K0.u()
    M = zero_mult(K0, 3)
    one = K0.one()
    # 1 = e0, b = e1, b^2 = e2
    M[0][0][0] = one; M[0][1][1] = one; M[0][2][2] = one
    M[1][0][1] = one; M[1][1][2] = one; M[1][2][0] = u
    M[2][0][2] = one; M[2][1][0] = u; M[2][2][1] = u
    return Algebra(K0, 3, M, f"F_{p}(u)[b]/(b^3-u)", unit=0)
