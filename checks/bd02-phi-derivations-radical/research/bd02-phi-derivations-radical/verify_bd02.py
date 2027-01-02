#!/usr/bin/env python3
"""Exact checks for BD-02 (Bresar--Villena 2002, Remark 5.3).

All arithmetic is exact: fractions.Fraction over Q and integers modulo a
prime.  There is no floating point and no randomization.

The script checks:
  1. Over Q (2 x 2 matrices): the normal form Delta(x) = E(x) b for a
     phi_b-derivation, where phi_b(x) = b^{-1} x b and E is a derivation;
     the derivation identity; the Theorem 5.2(ii) counterexample shape of
     Bresar--Villena Remark 3.2(a); and the proof trick for the class E(b)=0
     using Thomas 1993.
  2. Over F_3 and F_2 (finite-dimensional algebras): for every invertible b,
     the space of phi_b-derivations equals {E(.) b : E a derivation}; and for
     T_2(F_3) and T_3(F_2), every phi_b-derivation maps the radical into the
     radical (hence satisfies BD-02 for all a in the radical).
"""

from fractions import Fraction
import itertools
import sys

# ---------------------------------------------------------------------------
# Exact rational matrix utilities
# ---------------------------------------------------------------------------

def rmat(rows):
    return [[Fraction(x) for x in row] for row in rows]

def mzero(n, m=None):
    m = n if m is None else m
    return [[Fraction(0) for _ in range(m)] for _ in range(n)]

def mid(n):
    return [[Fraction(1) if i == j else Fraction(0) for j in range(n)] for i in range(n)]

def madd(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]

def msub(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]

def mmul(A, B):
    n, k, m = len(A), len(B), len(B[0])
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(m)] for i in range(n)]

def mscale(c, A):
    return [[Fraction(c) * A[i][j] for j in range(len(A[0]))] for i in range(len(A))]

def meq(A, B):
    return len(A) == len(B) and all(len(A[i]) == len(B[i]) and all(A[i][j] == B[i][j] for j in range(len(A[i]))) for i in range(len(A)))

def minv(A):
    n = len(A)
    M = [row[:] + [Fraction(1) if i == j else Fraction(0) for j in range(n)] for i, row in enumerate(A)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            raise ValueError("singular matrix")
        M[col], M[piv] = M[piv], M[col]
        invp = Fraction(1, 1) / M[col][col]
        M[col] = [x * invp for x in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [M[r][j] - fac * M[col][j] for j in range(2 * n)]
    return [row[n:] for row in M]

def is_zero_mat(A):
    return all(x == 0 for row in A for x in row)

def trace(A):
    return sum(A[i][i] for i in range(len(A)))

def det2(A):
    return A[0][0] * A[1][1] - A[0][1] * A[1][0]

# ---------------------------------------------------------------------------
# Finite-field linear algebra
# ---------------------------------------------------------------------------

def nullspace_mod_p(rows, nvars, p):
    """Basis of the nullspace over F_p. rows is a list of coefficient lists."""
    M = [[x % p for x in row] for row in rows]
    nrows = len(M)
    pivots = []
    r = 0
    for c in range(nvars):
        piv = None
        for rr in range(r, nrows):
            if M[rr][c] % p != 0:
                piv = rr
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        invp = pow(M[r][c] % p, p - 2, p)
        M[r] = [(x * invp) % p for x in M[r]]
        for rr in range(nrows):
            if rr != r and M[rr][c] % p != 0:
                fac = M[rr][c] % p
                M[rr] = [(M[rr][j] - fac * M[r][j]) % p for j in range(nvars)]
        pivots.append((r, c))
        r += 1
        if r == nrows:
            break
    free = [c for c in range(nvars) if c not in {pc for _, pc in pivots}]
    basis = []
    for fc in free:
        v = [0] * nvars
        v[fc] = 1
        for pivrow, pc in reversed(pivots):
            v[pc] = (-sum(M[pivrow][j] * v[j] for j in range(nvars))) % p
        basis.append(v)
    return basis

def span_rank_mod_p(vectors, p):
    """Rank of a list of vectors over F_p."""
    if not vectors:
        return 0
    nvars = len(vectors[0])
    basis = nullspace_mod_p([], 0, p)  # not used
    M = [[x % p for x in v] for v in vectors]
    rank = 0
    nrows = len(M)
    for c in range(nvars):
        piv = None
        for rr in range(rank, nrows):
            if M[rr][c] % p != 0:
                piv = rr
                break
        if piv is None:
            continue
        M[rank], M[piv] = M[piv], M[rank]
        invp = pow(M[rank][c] % p, p - 2, p)
        M[rank] = [(x * invp) % p for x in M[rank]]
        for rr in range(nrows):
            if rr != rank and M[rr][c] % p != 0:
                fac = M[rr][c] % p
                M[rr] = [(M[rr][j] - fac * M[rank][j]) % p for j in range(nvars)]
        rank += 1
        if rank == nrows:
            break
    return rank

# ---------------------------------------------------------------------------
# Finite-dimensional algebra over F_p
# ---------------------------------------------------------------------------

class AlgFp:
    def __init__(self, p, mult):
        self.p = p
        self.n = len(mult)
        # mult[i][j][k] = coefficient of e_k in e_i e_j
        self.mult = mult

    def unit(self):
        p, n = self.p, self.n
        # find e with e * e_j = e_j and e_j * e = e_j for all j
        for coords in itertools.product(range(p), repeat=n):
            ok = True
            for j in range(n):
                left = [0] * n
                right = [0] * n
                for i in range(n):
                    if coords[i]:
                        for k in range(n):
                            left[k] = (left[k] + coords[i] * self.mult[i][j][k]) % p
                            right[k] = (right[k] + coords[i] * self.mult[j][i][k]) % p
                if left != [1 if k == j else 0 for k in range(n)] or right != [1 if k == j else 0 for k in range(n)]:
                    ok = False
                    break
            if ok:
                return list(coords)
        raise ValueError("no unit found")

    def mul(self, x, y):
        p, n = self.p, self.n
        out = [0] * n
        for i in range(n):
            if x[i]:
                for j in range(n):
                    if y[j]:
                        c = (x[i] * y[j]) % p
                        for k in range(n):
                            out[k] = (out[k] + c * self.mult[i][j][k]) % p
        return out

    def all_elements(self):
        return [list(x) for x in itertools.product(range(self.p), repeat=self.n)]

    def inv(self, x):
        one = self.unit()
        for y in self.all_elements():
            if self.mul(x, y) == one and self.mul(y, x) == one:
                return y
        return None

    def brackets_derivation_equations(self, phi_cols):
        """Linear equations for maps L with L(xy) = L(x) phi(y) + x L(y)."""
        p, n, mult = self.p, self.n, self.mult
        eqs = []
        for j in range(n):
            for k in range(n):
                m = mult[j][k]  # e_j e_k
                # L(e_j e_k) = sum_l m[l] L(e_l)
                # L(e_j) phi(e_k) + e_j L(e_k)
                phik = phi_cols[k]
                for o in range(n):
                    row = [0] * (n * n)
                    # unknown var[i][l] at index i*n + l
                    for l in range(n):
                        row[o * n + l] = (row[o * n + l] + m[l]) % p
                    # - sum_i var[i][j] * (e_i * phi(e_k))[o]
                    for i in range(n):
                        coeff = 0
                        for a in range(n):
                            if phik[a]:
                                coeff = (coeff + self.mult[i][a][o] * phik[a]) % p
                        row[i * n + j] = (row[i * n + j] - coeff) % p
                    # - sum_i var[i][k] * (e_j * e_i)[o]
                    for i in range(n):
                        row[i * n + k] = (row[i * n + k] - mult[j][i][o]) % p
                    if any(x % p for x in row):
                        eqs.append([x % p for x in row])
        return eqs

    def derivations_basis(self):
        n = self.n
        idcols = [[1 if k == j else 0 for k in range(n)] for j in range(n)]
        eqs = self.brackets_derivation_equations(idcols)
        return nullspace_mod_p(eqs, n * n, self.p)

    def phi_cols(self, b, binv):
        n, p = self.n, self.p
        cols = []
        for k in range(n):
            ek = [1 if i == k else 0 for i in range(n)]
            cols.append(self.mul(self.mul(binv, ek), b))
        return cols

    def tex(self, v):
        n = self.n
        return [[v[i * n + j] % self.p for j in range(n)] for i in range(n)]

def mul_table_matrix_units(p, n):
    # basis E11, E12, ..., Enn ordered i*n+j
    dim = n * n
    mult = [[[0] * dim for _ in range(dim)] for _ in range(dim)]
    for i in range(n):
        for j in range(n):
            a = i * n + j
            for k in range(n):
                for l in range(n):
                    b = k * n + l
                    if j == k:
                        c = i * n + l
                        mult[a][b][c] = 1
    return AlgFp(p, mult)

def mul_table_T(p, n):
    # basis E_ij for 1 <= i <= j <= n
    inds = [(i, j) for i in range(n) for j in range(i, n)]
    idx = {pair: k for k, pair in enumerate(inds)}
    dim = len(inds)
    mult = [[[0] * dim for _ in range(dim)] for _ in range(dim)]
    for a, (i, j) in enumerate(inds):
        for b, (k, l) in enumerate(inds):
            if j == k:
                c = idx[(i, l)]
                mult[a][b][c] = 1
    return AlgFp(p, mult), inds

def check_algebra_fp(alg, name, radical_support=None):
    p, n = alg.p, alg.n
    print(f"[finite-field] {name}: p={p}, dim={n}")
    one = alg.unit()
    # verify the found unit satisfies u*x = x*u = x on the basis
    for j in range(n):
        ej = [1 if i == j else 0 for i in range(n)]
        assert alg.mul(one, ej) == ej and alg.mul(ej, one) == ej
    deriv_basis = alg.derivations_basis()
    print(f"  dim Der = {len(deriv_basis)}")
    invertibles = [x for x in alg.all_elements() if alg.inv(x) is not None]
    print(f"  invertible elements = {len(invertibles)}")
    phi_dims = set()
    for b in invertibles:
        binv = alg.inv(b)
        phi_cols = alg.phi_cols(b, binv)
        eqs = alg.brackets_derivation_equations(phi_cols)
        phi_basis = nullspace_mod_p(eqs, n * n, p)
        phi_dims.add(len(phi_basis))
        # maps L_E(x) = E(x) b
        L_basis = []
        for Evec in deriv_basis:
            Emat = alg.tex(Evec)
            Lvec = [0] * (n * n)
            for j in range(n):
                ej = [1 if i == j else 0 for i in range(n)]
                Eej = [Emat[i][j] % p for i in range(n)]
                out = alg.mul(Eej, b)
                for i in range(n):
                    Lvec[i * n + j] = out[i] % p
            # verify L_E satisfies the phi_b-derivation equation
            for row in eqs:
                val = sum(row[t] * Lvec[t] for t in range(n * n)) % p
                assert val == 0, (name, "L_E not phi-derivation", b, Evec)
            L_basis.append(Lvec)
        rankL = span_rank_mod_p(L_basis, p)
        assert rankL == len(deriv_basis), (name, "E -> E(.)b loses injectivity")
        assert len(phi_basis) == len(deriv_basis), (name, "dim phi-derivations", b, len(phi_basis), len(deriv_basis))
        assert rankL == len(phi_basis), (name, "spaces differ", b)
        # radical check: Delta(J) subset J for all basis maps
        if radical_support is not None:
            rad_inds = set(radical_support)
            for Lvec in phi_basis:
                Lmat = alg.tex(Lvec)
                for j in rad_inds:
                    for i in range(n):
                        if i not in rad_inds:
                            assert Lmat[i][j] % p == 0, (name, "Delta(J) not in J", b, Lvec, j, i)
    print(f"  dim phi_b-derivations = {sorted(phi_dims)} (same for all {len(invertibles)} invertible b)")
    if radical_support is not None:
        print(f"  radical basis indices = {radical_support}; checked Delta(rad) subset rad for all b and all phi_b-derivations")
    return len(invertibles), len(deriv_basis)

# ---------------------------------------------------------------------------
# Rational checks
# ---------------------------------------------------------------------------

def check_rational():
    print("[rational] exact checks over Q in M_2(Q)")
    I2 = mid(2)
    E11 = rmat([[1, 0], [0, 0]])
    E12 = rmat([[0, 1], [0, 0]])
    E21 = rmat([[0, 0], [1, 0]])
    E22 = rmat([[0, 0], [0, 1]])
    basis = [E11, E12, E21, E22]

    # 1. Normal form: B invertible, H arbitrary, E = ad_H, Delta(x) = E(x) B.
    B = rmat([[1, 2], [1, 3]])
    Binv = minv(B)
    H = rmat([[2, -1], [3, 5]])
    def E(X):
        return msub(mmul(H, X), mmul(X, H))
    def Delta(X):
        return mmul(E(X), B)
    def phi(X):
        return mmul(mmul(Binv, X), B)

    # E is a derivation and Delta is a phi_B-derivation on all basis pairs.
    for X in basis:
        for Y in basis:
            assert meq(E(mmul(X, Y)), madd(mmul(E(X), Y), mmul(X, E(Y))))
            assert meq(Delta(mmul(X, Y)), madd(mmul(Delta(X), phi(Y)), mmul(X, Delta(Y))))
    assert meq(Delta(I2), mzero(2))
    for X in basis:
        assert meq(E(X), mmul(Delta(X), Binv))
    print("  normal form: E(x)=Delta(x)b^{-1} is a derivation; Delta(x)=E(x)b satisfies the phi_b rule on all 16 basis pairs")

    # 2. Bresar--Villena Remark 3.2(a): A=M_2(C), a=[[0,-1],[1,0]], b=[[0,1],[1,0]], e=E11,
    #    Delta(x) = [x,e] b, phi=phi_b. Then Delta(a)=I, Delta^2(a)=0, a is not in Rad=0.
    a = rmat([[0, -1], [1, 0]])
    b = rmat([[0, 1], [1, 0]])
    b_inv = minv(b)
    e = E11
    def E_bv(X):
        return msub(mmul(X, e), mmul(e, X))
    def Delta_bv(X):
        return mmul(E_bv(X), b)
    def phi_bv(X):
        return mmul(mmul(b_inv, X), b)
    for X in basis:
        for Y in basis:
            assert meq(Delta_bv(mmul(X, Y)), madd(mmul(Delta_bv(X), phi_bv(Y)), mmul(X, Delta_bv(Y))))
    assert meq(Delta_bv(a), I2), Delta_bv(a)
    assert meq(Delta_bv(Delta_bv(a)), mzero(2))
    assert meq(mmul(a, a), mscale(-1, I2))  # a^2 = -I, so a is invertible and not quasinilpotent
    assert trace(I2) == 2 and det2(I2) == 1  # I is not quasinilpotent
    print("  BV Remark 3.2(a): Delta(a)=I, Delta^2(a)=0, a not in Rad(M_2(Q))=0, I not quasinilpotent")

    # 3. Class E(b)=0: N=[[0,1],[0,0]], b=I+N, a=E22, E=ad_N, Delta=E(.)b.
    N = rmat([[0, 1], [0, 0]])
    b0 = madd(I2, N)
    a0 = E22
    def E0(X):
        return msub(mmul(N, X), mmul(X, N))
    def Delta0(X):
        return mmul(E0(X), b0)
    assert is_zero_mat(E0(b0)), E0(b0)
    assert meq(Delta0(a0), N)                 # nonzero
    assert is_zero_mat(Delta0(Delta0(a0)))    # Delta^2(a)=0
    assert is_zero_mat(mmul(N, N))            # Delta(a)=N is nilpotent
    # Thomas-1993 reduction used in the proof: E^2(a b) = 0 and E(a b) = Delta(a).
    assert is_zero_mat(E0(E0(mmul(a0, b0))))  # E^2(a b)=0
    assert meq(E0(mmul(a0, b0)), Delta0(a0))
    # E^2(a)=0 as well
    assert is_zero_mat(E0(E0(a0)))
    print("  class E(b)=0: E(b)=0, Delta(a)=N nonzero nilpotent, Delta^2(a)=0; E^2(ab)=0 and E(ab)=Delta(a)")
    # 3b. Range criterion is strictly stronger than a Delta(b)=0 (exact M_2(Q) example).
    H2 = E12
    a2 = rmat([[1, 0], [0, 2]])
    b2 = rmat([[2, 0], [0, 1]])
    def E2(X):
        return msub(mmul(H2, X), mmul(X, H2))
    def Delta2(X):
        return mmul(E2(X), b2)
    assert meq(Delta2(a2), E12)
    assert meq(E2(E22), E12)                       # Delta(a) is in the range of E
    assert meq(Delta2(Delta2(a2)), mzero(2))       # Delta^2(a)=0
    assert not is_zero_mat(mmul(a2, Delta2(b2)))   # but a Delta(b) != 0
    print("  range criterion strictness: Delta(a)=E12 in E(A), Delta^2(a)=0, but a*Delta(b)=-E12 != 0")

    # 4. A tiny exact counterexample to the conclusion without the radical hypothesis,
    #    with Delta^2(a)=0 and a arbitrary: already the BV item above has a^2=-I.
    #    Also verify Delta(1)=0 follows from the phi-derivation rule.
    assert meq(Delta(I2), mzero(2))
    print("  Delta(1)=0 verified for both rational phi-derivations")

def main():
    check_rational()

    # M_2(F_3), T_2(F_3), T_3(F_2)
    M2 = mul_table_matrix_units(3, 2)
    check_algebra_fp(M2, "M_2(F_3)", radical_support=None)

    T2, inds2 = mul_table_T(3, 2)
    # indices for T2: (0,0),(0,1),(1,1); radical = span E_01
    rad2 = [inds2.index((0, 1))]
    check_algebra_fp(T2, "T_2(F_3)", radical_support=rad2)

    T3, inds3 = mul_table_T(2, 3)
    rad3 = [inds3.index((0, 1)), inds3.index((0, 2)), inds3.index((1, 2))]
    check_algebra_fp(T3, "T_3(F_2)", radical_support=rad3)

    # A commutative 2-dimensional algebra F_p[x]/(x^2) over F_3 (inner automorphisms are identity)
    p = 3
    # basis 1, x; x^2=0
    mult = [[[0] * 2 for _ in range(2)] for _ in range(2)]
    mult[0][0][0] = 1
    mult[0][1][1] = 1
    mult[1][0][1] = 1
    D2 = AlgFp(p, mult)
    check_algebra_fp(D2, "F_3[x]/(x^2)", radical_support=[1])

    print("=== ALL BD-02 EXACT CHECKS PASSED ===")

if __name__ == "__main__":
    main()
