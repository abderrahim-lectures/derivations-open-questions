#!/usr/bin/env python3
"""Exact certificates for the BD-53 commutative/direct-product counterexamples.

Run from this directory:
    python3 check.py

Only Fraction and integer-mod-p arithmetic is used.  No randomness or floats.
"""
from fractions import Fraction
from itertools import product


class Field:
    def __init__(self, p=None):
        self.p = p  # None means Q; otherwise F_p

    def c(self, a):
        return Fraction(a) if self.p is None else int(a) % self.p

    def add(self, a, b):
        return a + b if self.p is None else (a + b) % self.p

    def neg(self, a):
        return -a if self.p is None else (-a) % self.p

    def sub(self, a, b):
        return a - b if self.p is None else (a - b) % self.p

    def mul(self, a, b):
        return a * b if self.p is None else (a * b) % self.p

    def inv(self, a):
        assert a != 0
        return 1 / a if self.p is None else pow(a, -1, self.p)

    def div(self, a, b):
        return self.mul(a, self.inv(b))

    def name(self):
        return "Q" if self.p is None else f"F{self.p}"


def vadd(f, u, v):
    return [f.add(a, b) for a, b in zip(u, v)]


def vsub(f, u, v):
    return [f.sub(a, b) for a, b in zip(u, v)]


def vscale(f, a, u):
    return [f.mul(a, b) for b in u]


def zero(f, n):
    return [f.c(0) for _ in range(n)]


def basis(f, n):
    ans = []
    for i in range(n):
        u = zero(f, n)
        u[i] = f.c(1)
        ans.append(u)
    return ans


def all_vectors(f, n):
    if f.p is None:
        raise ValueError("exhaustive vectors only over a finite field")
    return [list(map(f.c, xs)) for xs in product(range(f.p), repeat=n)]


def rank(f, rows):
    """Exact reduced-row-elimination rank over Q or F_p."""
    if not rows:
        return 0
    a = [list(row) for row in rows]
    nr, nc = len(a), len(a[0])
    assert all(len(row) == nc for row in a)
    r = 0
    for c in range(nc):
        pivot = next((i for i in range(r, nr) if a[i][c] != 0), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        scale = f.inv(a[r][c])
        for j in range(c, nc):
            a[r][j] = f.mul(a[r][j], scale)
        for i in range(nr):
            if i == r or a[i][c] == 0:
                continue
            scale = a[i][c]
            for j in range(c, nc):
                a[i][j] = f.sub(a[i][j], f.mul(scale, a[r][j]))
        r += 1
        if r == nr:
            break
    return r


def system_ranks(f, rows, rhs):
    """Return rank(coefficients), rank(coefficients|rhs)."""
    assert len(rows) == len(rhs)
    augmented = [list(row) + [b] for row, b in zip(rows, rhs)]
    return rank(f, rows), rank(f, augmented)


def unit_c2(f):
    u = zero(f, 10)
    for i in (0, 4, 8, 9):
        u[i] = f.c(1)
    return u


# ---------------------------------------------------------------------------
# Example C1: A = F e + F f, coordinatewise associative product, unit e+f.
# x*y = (coefficient of e in x)(coefficient of e in y)e.
# ---------------------------------------------------------------------------

def c1_mul(f, x, y):
    return [f.mul(x[0], y[0]), f.mul(x[1], y[1])]


def c1_star(f, x, y):
    return [f.mul(x[0], y[0]), f.c(0)]


def c1_comm(f, x, y):
    return vsub(f, c1_mul(f, x, y), c1_mul(f, y, x))


def c1_brace(f, x, y):
    return vsub(f, c1_star(f, x, y), c1_star(f, y, x))


def check_c1(f):
    B = basis(f, 2)
    z = zero(f, 2)
    e, one = B[0], vadd(f, B[0], B[1])

    # Structure-constant checks imply the corresponding multilinear identities.
    for x, y in product(B, repeat=2):
        assert c1_comm(f, x, y) == z
        assert c1_brace(f, x, y) == z
        assert c1_star(f, x, y) == c1_star(f, y, x)
    for x, y, w in product(B, repeat=3):
        assert c1_mul(f, c1_mul(f, x, y), w) == c1_mul(f, x, c1_mul(f, y, w))
        assert c1_star(f, c1_star(f, x, y), w) == c1_star(f, x, c1_star(f, y, w))

    # The key obstruction: 1*1=e is not a scalar multiple of 1=e+f.
    assert c1_star(f, one, one) == e
    assert e[0] == f.c(1) and e[1] == f.c(0)
    assert one[0] == f.c(1) and one[1] == f.c(1)
    # If e=c*1, the second coordinate gives c=0 and the first gives c=1.
    assert f.c(0) != f.c(1)

    # Full exact linear-system certificate for the represented-product family.
    # Unknowns are k=2*alpha (or alpha1+alpha2 in Corollary 9.20), u=tau(e),
    # v=tau(f), p=sigma(e,e), q=sigma(e,f), r=sigma(f,f).  S disappears
    # because A is commutative.  Inconsistency is rank(augmented)>rank(coeff).
    rows, rhs = [], []
    for i, j in ((0, 0), (0, 1), (1, 1)):
        x, y = B[i], B[j]
        original = c1_mul(f, x, y)
        target = c1_star(f, x, y)
        for k in range(2):
            row = [original[k], f.c(0), f.c(0), f.c(0), f.c(0), f.c(0)]
            if i == 0:
                row[1] = f.add(row[1], y[k])
            if j == 0:
                row[1] = f.add(row[1], x[k])
            if i == 1:
                row[2] = f.add(row[2], y[k])
            if j == 1:
                row[2] = f.add(row[2], x[k])
            if (i, j) == (0, 0):
                row[3] = one[k]
            elif (i, j) == (0, 1):
                row[4] = one[k]
            else:
                row[5] = one[k]
            rows.append(row)
            rhs.append(target[k])
    ranks = system_ranks(f, rows, rhs)
    assert ranks[1] > ranks[0]
    print(f"C1 {f.name()}: represented-product system ranks {ranks} (inconsistent)")

    if f.p is not None:
        # Exhaustive finite-field verification of Q, PA3 and Lie admissibility.
        E = all_vectors(f, 2)
        for x in E:
            xx = c1_star(f, x, x)
            assert c1_star(f, xx, x) == c1_star(f, x, xx)
        for x, y in product(E, repeat=2):
            assert (c1_comm(f, x, y) == z) == (c1_brace(f, x, y) == z)
        for x, y, w in product(E, repeat=3):
            bxy = c1_brace(f, x, y)
            bzx = c1_brace(f, w, x)
            byz = c1_brace(f, y, w)
            jac = vadd(f, vadd(f, c1_brace(f, bxy, w),
                               c1_brace(f, bzx, y)), c1_brace(f, byz, x))
            assert jac == z
        print(f"C1 {f.name()}: basis structure constants and {len(E)} elements checked exhaustively")
    else:
        print("C1 Q: basis structure constants checked; 1*1=e not in span(1)")


# ---------------------------------------------------------------------------
# Example C3: commutative A=F^3 and a skew B satisfying FI(b)'s premise but
# not its conclusion.  B(e1,e2)=e1 and all other unordered basis values vanish.
# ---------------------------------------------------------------------------

def c3_B(f, x, y):
    out = zero(f, 3)
    for i, j in ((0, 1), (1, 0)):
        a = f.mul(x[i], y[j])
        if (i, j) == (0, 1):
            out[0] = f.add(out[0], a)
        else:
            out[0] = f.sub(out[0], a)
    return out


def check_c3(f):
    B = basis(f, 3)
    z = zero(f, 3)
    one = [f.c(1), f.c(1), f.c(1)]
    for x, y in product(B, repeat=2):
        # The original coordinatewise product is commutative, so FI(b)'s
        # premise is automatic; B is skew-symmetric.
        xy = [f.mul(x[i], y[i]) for i in range(3)]
        yx = [f.mul(y[i], x[i]) for i in range(3)]
        assert xy == yx
        assert c3_B(f, x, y) == vscale(f, f.c(-1), c3_B(f, y, x))

    # Unknowns mu_1,mu_2,mu_3,nu_12,nu_13,nu_23.  On basis pairs the
    # proposed FI(b) conclusion is mu(e_i)e_j-mu(e_j)e_i+nu_ij*1.
    rows, rhs = [], []
    for i, j in ((0, 1), (0, 2), (1, 2)):
        target = c3_B(f, B[i], B[j])
        nu_index = {(0, 1): 3, (0, 2): 4, (1, 2): 5}[(i, j)]
        for k in range(3):
            row = [f.c(0) for _ in range(6)]
            row[i] = f.add(row[i], B[j][k])
            row[j] = f.sub(row[j], B[i][k])
            row[nu_index] = one[k]
            rows.append(row)
            rhs.append(target[k])
    ranks = system_ranks(f, rows, rhs)
    assert ranks[1] > ranks[0]

    # Hand certificate corresponding to the rank computation:
    # (e1,e2) gives nu12=0, mu1=0, mu2=-1; (e1,e3) gives nu13=mu3=0;
    # (e2,e3) then gives nu23=0 and mu2=0, contradicting mu2=-1.
    assert f.c(-1) != f.c(0)
    print(f"C3 {f.name()}: FI(b) conclusion system ranks {ranks} (inconsistent)")


# ---------------------------------------------------------------------------
# Example C2: A = M_3(F) × F, vectors are nine row-major matrix entries
# followed by the scalar component.  T(X,a)=(X+X_12 I,a), and
# x*y=(1/2)T([x,y]).
# ---------------------------------------------------------------------------

def c2_mul(f, x, y):
    out = zero(f, 10)
    for i in range(3):
        for j in range(3):
            a = f.c(0)
            for k in range(3):
                a = f.add(a, f.mul(x[3*i+k], y[3*k+j]))
            out[3*i+j] = a
    out[9] = f.mul(x[9], y[9])
    return out


def c2_comm(f, x, y):
    return vsub(f, c2_mul(f, x, y), c2_mul(f, y, x))


def c2_T(f, x):
    out = x.copy()
    x12 = x[1]
    for i in (0, 4, 8):
        out[i] = f.add(out[i], x12)
    return out


def c2_Tinv(f, y):
    out = y.copy()
    y12 = y[1]
    for i in (0, 4, 8):
        out[i] = f.sub(out[i], y12)
    return out


def c2_star(f, x, y):
    return vscale(f, f.div(f.c(1), f.c(2)), c2_T(f, c2_comm(f, x, y)))


def c2_brace(f, x, y):
    return vsub(f, c2_star(f, x, y), c2_star(f, y, x))


def check_c2(f):
    B = basis(f, 10)
    z = zero(f, 10)
    half = f.div(f.c(1), f.c(2))
    two = f.c(2)

    # T is an exact shear with the displayed inverse; S=T/2 is bijective.
    for x in B:
        assert c2_Tinv(f, c2_T(f, x)) == x
        assert c2_T(f, c2_Tinv(f, x)) == x
        Sinv_S = vscale(f, two, c2_Tinv(f, vscale(f, half, c2_T(f, x))))
        assert Sinv_S == x

    for x, y in product(B, repeat=2):
        # Lemma 9.15 and the Theorem 9.16 representation (S=T/2).
        assert c2_brace(f, x, y) == c2_T(f, c2_comm(f, x, y))
        assert c2_star(f, x, y) == vscale(f, half, c2_T(f, c2_comm(f, x, y)))
        assert c2_comm(f, x, y) == vscale(f, f.c(-1), c2_comm(f, y, x))

    for x, y, w in product(B, repeat=3):
        # Associativity of the original product.
        assert c2_mul(f, c2_mul(f, x, y), w) == c2_mul(f, x, c2_mul(f, y, w))
        # Jacobi for the brace (trilinear, so basis triples suffice).
        bxy = c2_brace(f, x, y)
        bwx = c2_brace(f, w, x)
        byw = c2_brace(f, y, w)
        jac = vadd(f, vadd(f, c2_brace(f, bxy, w),
                           c2_brace(f, bwx, y)), c2_brace(f, byw, x))
        assert jac == z
        # Functional identity (b)'s premise for B=brace.
        fi = vadd(f, vadd(f,
                   c2_comm(f, bxy, w),
                   c2_comm(f, c2_brace(f, w, x), y)),
                   c2_comm(f, c2_brace(f, y, w), x))
        assert fi == z

    # Exact obstruction to Theorem 9.17 and to the brace part of Corollary 9.20.
    E11, E12, E22, E33 = B[0], B[1], B[4], B[8]
    x, y = E12, E22
    comm = c2_comm(f, x, y)
    brace = c2_brace(f, x, y)
    assert comm == E12
    assert brace == vadd(f, E12, vadd(f, E11, vadd(f, E22, E33)))
    assert comm[9] == f.c(0) and brace[9] == f.c(0)
    # A full-identity term has second component gamma (respectively 2 delta),
    # so it must vanish.  Then the (1,1) entry reads 1=lambda*0, impossible.
    assert brace[0] == f.c(1) and comm[0] == f.c(0)

    # Exact obstruction to FI(b)'s conclusion.  On M_3 x 0, comparison of
    # second components forces nu=0.  These two commuting pairs force the
    # only mu-values occurring in the final evaluation to vanish.
    assert c2_comm(f, E12, E33) == z
    assert c2_comm(f, E22, E11) == z
    # m(E12)E33-m(E33)E12=0 and m(E22)E11-m(E11)E22=0;
    # the displayed matrix units are independent, so m(E12)=m(E22)=0.
    assert E12[1] == f.c(1) and E33[1] == f.c(0)
    assert E33[8] == f.c(1) and E12[8] == f.c(0)
    assert E22[4] == f.c(1) and E11[4] == f.c(0)
    assert E11[0] == f.c(1) and E22[0] == f.c(0)
    # Final FI(b) evaluation would be E12+I=lambda E12, whose (1,1) entry
    # is the contradiction 1=0.
    assert brace[0] == f.c(1) and comm[0] == f.c(0)

    # Full exact linear-system certificate for Theorem 9.17's proposed form.
    # We allow gamma to be a linear functional on all of A, which is more
    # general than a functional on the commutator span.  Absorbing the factor
    # 2 into gamma also covers the brace of Corollary 9.20 (char != 2).
    one = unit_c2(f)
    rows, rhs = [], []
    for i in range(10):
        for j in range(i + 1, 10):
            comm = c2_comm(f, B[i], B[j])
            target = c2_brace(f, B[i], B[j])
            for k in range(10):
                row = [comm[k]] + [f.mul(comm[l], one[k]) for l in range(10)]
                rows.append(row)
                rhs.append(target[k])
    thm_ranks = system_ranks(f, rows, rhs)
    assert thm_ranks[1] > thm_ranks[0]

    # Full exact linear-system certificate for FI(b)'s conclusion.  Unknowns:
    # lambda, ten mu coefficients, and 45 skew nu coefficients (56 total).
    pairs = [(i, j) for i in range(10) for j in range(i + 1, 10)]
    nu_index = {ij: 11 + k for k, ij in enumerate(pairs)}
    rows, rhs = [], []
    for i, j in pairs:
        comm = c2_comm(f, B[i], B[j])
        target = c2_brace(f, B[i], B[j])
        for k in range(10):
            row = [f.c(0) for _ in range(56)]
            row[0] = comm[k]
            row[1 + i] = f.add(row[1 + i], B[j][k])
            row[1 + j] = f.sub(row[1 + j], B[i][k])
            row[nu_index[(i, j)]] = one[k]
            rows.append(row)
            rhs.append(target[k])
    fi_ranks = system_ranks(f, rows, rhs)
    assert fi_ranks[1] > fi_ranks[0]
    print(f"C2 {f.name()}: Theorem 9.17/Corollary ranks {thm_ranks}; FI(b) ranks {fi_ranks} (both inconsistent)")

    if f.p == 3:
        # Deterministic exhaustive diagonal check: 3^10=59049 elements.
        count = 0
        for xs in product(range(3), repeat=10):
            x = list(xs)  # already residues modulo 3
            assert c2_star(f, x, x) == z
            xx = c2_star(f, x, x)
            assert c2_star(f, xx, x) == c2_star(f, x, xx)
            count += 1
        print(f"C2 F3: T inverse, 1000 basis triples, and all {count} diagonal PA3 checks passed")
    else:
        print(f"C2 {f.name()}: T inverse, basis pairs/triples, Jacobi, FI(b) premise and obstructions passed")


def main():
    for p in (None, 3, 5):
        f = Field(p)
        check_c1(f)
        check_c3(f)
        check_c2(f)
    check_c3(Field(2))
    print("C3 F2: characteristic-2 FI(b) obstruction also passed")
    print("ALL EXACT CHECKS PASSED")
    print("Proof coverage: basis checks imply multilinear identities; Q follows from brace=T[,] with T bijective;")
    print("C2 PA3 follows from x*x=(1/2)T([x,x])=0 (also exhaustively checked over F3).")


if __name__ == "__main__":
    main()
