#!/usr/bin/env python3
"""Exact verification for BD-49.

BD-49 (Bresar, Zero Product Determined Algebras, Springer 2021, p. 103,
Question (2) after Theorem 6.16) asks:

    Is every continuous cyclic derivation from a Banach algebra A to its
    dual Banach A-bimodule A* inner?

A linear map delta: A -> A* is a derivation if
    delta(xy) = delta(x) . y + x . delta(y)
where (x.f)(y) = f(yx) and (f.x)(y) = f(xy).  It is inner if
delta(x) = m.x - x.m for some m in A*, and cyclic if
    delta(x)(y) = -delta(y)(x)          (x, y in A).

Writing phi(x,y) = delta(x)(y), a cyclic derivation is exactly a bilinear form
phi satisfying
    (S)  phi(x,y) + phi(y,x) = 0                        [skew-symmetry]
    (D)  phi(xy,z) = phi(x,yz) + phi(y,zx)              [derivation]
for all x, y, z in A.  Inner derivations are
    phi_m(x,y) = m(yx) - m(xy) = -m([x,y]).
For a finite-dimensional algebra of dimension n, the space of cyclic
derivations is the exact solution space of a linear system in the n^2
entries phi(e_i,e_j) over the ground field, and the inner derivations form
the span of the n forms phi_{e_k}.

This script uses exact integer and rational (fractions.Fraction) arithmetic
only; no floating point and no randomized checks.  It verifies:

1. Associativity of every listed algebra over Z.
2. Exact dimensions (all derivations A -> A*, cyclic derivations, inner
   derivations, gap) over Q and over the finite fields F_p for
   p = 2, 3, 5, 7, 101, 1000003 (characteristic-2 cases included).
3. Explicit non-inner cyclic-derivation witnesses for:
     - Z2: 2-dimensional zero-multiplication algebra (every characteristic),
     - A2: 3-dimensional commutative unital F[x,y]/(x,y)^2 (every char),
     - Dual: 2-dimensional commutative unital dual numbers (char 2 only),
     - N2: 2-dimensional nilpotent algebra e^2 = z, ez = ze = z^2 = 0
       (char 2 and char 3),
     - T3 truncated polynomials (char 2 and char 3),
     - A0: 4-dimensional zpd algebra (every characteristic).
4. The zpd property of A0 by an exact finite linear certificate over Q and
   over F_p (p = 2, 3, 5, 101), matching the elementary proof in the report.
5. The dimension formulas for the commutative unital radical-square-zero
   family A_m = F[x_1,...,x_m]/(x_1,...,x_m)^2 (m = 1..5): dim cyclic
   derivations = m(m-1)/2 in char != 2 and m(m+1)/2 in char 2; inner = 0.
6. The minimal-dimension boundary cases: all 1-dimensional algebras over Q,
   the 2-dimensional unital complex algebras, and the characteristic-2
   one-dimensional cases.

The certificate is also written to
results/bd49-cyclic-derivation-inner-certificate.json.
"""

from fractions import Fraction
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
PRIMES = [2, 3, 5, 7, 101, 1000003]


# ----------------------------------------------------------------------------
# Exact linear algebra
# ----------------------------------------------------------------------------

def rank_q(rows, ncols):
    """Exact rank over Q (fractions.Fraction Gaussian elimination)."""
    work = []
    for r in rows:
        rr = [Fraction(x) for x in r]
        if any(x != 0 for x in rr):
            work.append(rr)
    m = len(work)
    rank = 0
    for c in range(ncols):
        piv = None
        for i in range(rank, m):
            if work[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        work[rank], work[piv] = work[piv], work[rank]
        pv = work[rank][c]
        work[rank] = [x / pv for x in work[rank]]
        for i in range(m):
            if i != rank and work[i][c] != 0:
                f = work[i][c]
                work[i] = [a - f * b for a, b in zip(work[i], work[rank])]
        rank += 1
        if rank == m:
            break
    return rank


def rref_q(rows, ncols):
    """RREF over Q; returns (rref rows, pivot columns)."""
    work = []
    for r in rows:
        rr = [Fraction(x) for x in r]
        if any(x != 0 for x in rr):
            work.append(rr)
    m = len(work)
    pivots = []
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, m):
            if work[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        work[r], work[piv] = work[piv], work[r]
        pv = work[r][c]
        work[r] = [x / pv for x in work[r]]
        for i in range(m):
            if i != r and work[i][c] != 0:
                f = work[i][c]
                work[i] = [a - f * b for a, b in zip(work[i], work[r])]
        pivots.append(c)
        r += 1
        if r == m:
            break
    return work[:r], pivots


def nullspace_q(rows, ncols):
    """Basis of the nullspace over Q of the given rows."""
    work, pivots = rref_q(rows, ncols)
    free = [c for c in range(ncols) if c not in pivots]
    basis = []
    for f in free:
        v = [Fraction(0)] * ncols
        v[f] = Fraction(1)
        for ri, pc in enumerate(pivots):
            v[pc] = -work[ri][f]
        basis.append(v)
    return basis


def rank_mod(rows, ncols, p):
    """Exact rank over F_p."""
    work = []
    for r in rows:
        rr = [x % p for x in r]
        if any(x != 0 for x in rr):
            work.append(rr)
    m = len(work)
    rank = 0
    for c in range(ncols):
        piv = None
        for i in range(rank, m):
            if work[i][c] % p != 0:
                piv = i
                break
        if piv is None:
            continue
        work[rank], work[piv] = work[piv], work[rank]
        inv = pow(work[rank][c] % p, -1, p)
        work[rank] = [(x * inv) % p for x in work[rank]]
        for i in range(m):
            if i != rank and work[i][c] % p != 0:
                f = work[i][c] % p
                work[i] = [(a - f * b) % p for a, b in zip(work[i], work[rank])]
        rank += 1
        if rank == m:
            break
    return rank


# ----------------------------------------------------------------------------
# Finite-dimensional algebras given by integer structure constants
# ----------------------------------------------------------------------------

def build(structure, n):
    """C[i][j][k] = coefficient of e_k in e_i * e_j."""
    C = [[[0] * n for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            C[i][j] = list(structure(i, j))
            assert len(C[i][j]) == n
    return C


def check_associativity(C, n):
    """Check (e_i e_j) e_k = e_i (e_j e_k) for all basis quadruples."""
    checked = 0
    for i in range(n):
        for j in range(n):
            for k in range(n):
                for l in range(n):
                    checked += 1
                    lhs = sum(C[i][j][a] * C[a][k][l] for a in range(n))
                    rhs = sum(C[j][k][a] * C[i][a][l] for a in range(n))
                    if lhs != rhs:
                        return checked, (i, j, k, l, lhs, rhs)
    return checked, None


def derivation_rows(C, n):
    """Rows of the derivation equations on all n^2 variables phi_ij."""
    N = n * n
    rows = []
    for i in range(n):
        for j in range(n):
            for k in range(n):
                row = [0] * N
                # phi(e_i e_j, e_k) - phi(e_i, e_j e_k) - phi(e_j, e_k e_i) = 0
                for l in range(n):
                    c = C[i][j][l]
                    if c:
                        row[l * n + k] += c
                    c = C[j][k][l]
                    if c:
                        row[i * n + l] -= c
                    c = C[k][i][l]
                    if c:
                        row[j * n + l] -= c
                rows.append(row)
    return rows


def cyclic_rows(C, n):
    """Derivation equations plus phi(e_i,e_j) + phi(e_j,e_i) = 0 (i <= j)."""
    rows = derivation_rows(C, n)
    for i in range(n):
        for j in range(i, n):
            row = [0] * (n * n)
            row[i * n + j] += 1
            row[j * n + i] += 1
            rows.append(row)
    return rows


def inner_form_rows(C, n):
    """Span of the inner forms phi_k(x,y) = coefficient of e_k in yx - xy."""
    rows = []
    for k in range(n):
        row = [0] * (n * n)
        for i in range(n):
            for j in range(n):
                row[i * n + j] = C[j][i][k] - C[i][j][k]
        rows.append(row)
    return rows


def dimensions(C, n, mod=None):
    """(dim all derivations, dim cyclic derivations, dim inner derivations)."""
    N = n * n
    d_rows = derivation_rows(C, n)
    c_rows = cyclic_rows(C, n)
    i_rows = inner_form_rows(C, n)
    if mod is None:
        all_dim = N - rank_q(d_rows, N)
        cyc_dim = N - rank_q(c_rows, N)
        inner_dim = rank_q(i_rows, N)
    else:
        all_dim = N - rank_mod(d_rows, N, mod)
        cyc_dim = N - rank_mod(c_rows, N, mod)
        inner_dim = rank_mod(i_rows, N, mod)
    return all_dim, cyc_dim, inner_dim


# ----------------------------------------------------------------------------
# Witness checking
# ----------------------------------------------------------------------------

def vec_from_matrix(phi):
    n = len(phi)
    return [phi[i][j] for i in range(n) for j in range(n)]


def check_witness(name, C, n, phi, mod=None):
    """Check skew, derivation, and non-innerness exactly over Q or F_p."""
    def is_zero(x):
        return x % mod == 0 if mod is not None else x == 0

    def reduce(x):
        return x % mod if mod is not None else x

    # skew: phi_ij + phi_ji = 0 for all i,j
    skew_fail = []
    for i in range(n):
        for j in range(n):
            if not is_zero(phi[i][j] + phi[j][i]):
                skew_fail.append((i, j, phi[i][j], phi[j][i]))
    # derivation defects on basis triples
    der_fail = []
    for i in range(n):
        for j in range(n):
            for k in range(n):
                lhs = sum(C[i][j][l] * phi[l][k] for l in range(n))
                rhs = sum(C[j][k][l] * phi[i][l] for l in range(n)) + \
                      sum(C[k][i][l] * phi[j][l] for l in range(n))
                if not is_zero(lhs - rhs):
                    der_fail.append((i, j, k, reduce(lhs - rhs)))
    # non-inner: phi is not in the span of the inner rows
    N = n * n
    i_rows = inner_form_rows(C, n)
    if any(not is_zero(phi[i][j]) for i in range(n) for j in range(n)):
        if mod is None:
            rk0 = rank_q(i_rows, N)
            rk1 = rank_q(i_rows + [vec_from_matrix(phi)], N)
        else:
            rk0 = rank_mod(i_rows, N, mod)
            rk1 = rank_mod(i_rows + [vec_from_matrix(phi)], N, mod)
        inner = (rk1 == rk0)
    else:
        inner = True
    return {
        "name": name,
        "field": "Q" if mod is None else "F_%d" % mod,
        "n": n,
        "nonzero": any(not is_zero(phi[i][j]) for i in range(n) for j in range(n)),
        "skew_checked": n * n,
        "skew_failures": skew_fail,
        "derivation_checked": n ** 3,
        "derivation_failures": der_fail[:5],
        "derivation_failure_count": len(der_fail),
        "is_inner": inner,
        "is_cyclic_derivation": (not skew_fail) and (not der_fail),
        "is_non_inner_cyclic_derivation": (not skew_fail) and (not der_fail) and (not inner),
    }


# ----------------------------------------------------------------------------
# Algebra definitions (integer structure constants)
# ----------------------------------------------------------------------------

def z_zero(n):
    return build(lambda i, j: [0] * n, n)


def dual_numbers():
    # basis 1 = idx 0, eps = idx 1; 1*x = x, eps^2 = 0
    def f(i, j):
        if i == 0:
            v = [0, 0]
            v[j] = 1
            return v
        if j == 0:
            v = [0, 0]
            v[i] = 1
            return v
        return [0, 0]
    return build(f, 2)


def cx_c():
    return build(lambda i, j: [1, 0] if (i, j) == (0, 0) else ([0, 1] if (i, j) == (1, 1) else [0, 0]), 2)


def n2_nilpotent():
    # basis e = idx 0, z = idx 1; e^2 = z, all other products 0
    return build(lambda i, j: [0, 1] if (i, j) == (0, 0) else [0, 0], 2)


def c_plus_zero():
    # basis e = idx 0, u = idx 1; e^2 = e, all other products 0
    return build(lambda i, j: [1, 0] if (i, j) == (0, 0) else [0, 0], 2)


def a_rad_square_zero(m):
    """A_m = F[x_1,...,x_m]/(x_1,...,x_m)^2, basis 1, x_1,...,x_m."""
    n = m + 1

    def f(i, j):
        v = [0] * n
        if i == 0 and j == 0:
            v[0] = 1
            return v
        if i == 0:
            v[j] = 1
            return v
        if j == 0:
            v[i] = 1
            return v
        return v  # all products in the radical are zero

    return build(f, n)


def upper_triangular(n):
    idx = [(a, b) for a in range(n) for b in range(a, n)]
    d = len(idx)

    def f(i, j):
        a, b = idx[i]
        c, e = idx[j]
        v = [0] * d
        if b == c:
            v[idx.index((a, e))] = 1
        return v

    return build(f, d)


def matrix_algebra(n):
    idx = [(a, b) for a in range(n) for b in range(n)]
    d = n * n

    def f(i, j):
        a, b = idx[i]
        c, e = idx[j]
        v = [0] * d
        if b == c:
            v[idx.index((a, e))] = 1
        return v

    return build(f, d)


def truncated_poly(n):
    return build(lambda i, j: (lambda v: v)([0] * n) if i + j >= n else
                 [1 if k == i + j else 0 for k in range(n)], n)


def algebra_A0():
    """A0 in basis e1=0, e2=1, e3=2, z=3:
    e_i e_j = z for i<j (i,j in {0,1,2}), -z for i>j, all other products 0."""
    def f(i, j):
        if i < 3 and j < 3 and i != j:
            return [0, 0, 0, 1 if i < j else -1]
        return [0, 0, 0, 0]
    return build(f, 4)


def algebra_A1():
    """Unital unitization of A0: basis 1=0, e1=1, e2=2, e3=3, z=4."""
    def f(i, j):
        if i == 0:
            v = [0] * 5
            v[j] = 1
            return v
        if j == 0:
            v = [0] * 5
            v[i] = 1
            return v
        if 1 <= i <= 3 and 1 <= j <= 3 and i != j:
            return [0, 0, 0, 0, 1 if i < j else -1]
        return [0] * 5
    return build(f, 5)


def algebra_A0_pqkz():
    """A0 in basis p=0, q=1, k=2, z=3: p q = z, q p = -z, all else 0."""
    def f(i, j):
        if (i, j) == (0, 1):
            return [0, 0, 0, 1]
        if (i, j) == (1, 0):
            return [0, 0, 0, -1]
        return [0, 0, 0, 0]
    return build(f, 4)


def algebra_P2():
    """4-dimensional unital noncommutative algebra: path algebra of the
    two-way quiver 0 <-> 1 modulo paths of length 2, basis e0=0, e1=1,
    a=2 (arrow 0->1), b=3 (arrow 1->0)."""
    tab = {
        (0, 0): [1, 0, 0, 0],
        (1, 1): [0, 1, 0, 0],
        (0, 2): [0, 0, 1, 0],
        (2, 1): [0, 0, 1, 0],
        (1, 3): [0, 0, 0, 1],
        (3, 0): [0, 0, 0, 1],
    }
    return build(lambda i, j: tab.get((i, j), [0, 0, 0, 0]), 4)


def algebra_N3():
    """3-dimensional noncommutative nilpotent algebra: basis e1=0, e2=1, z=2,
    e1 e2 = z, e2 e1 = -z, all other products zero."""
    def f(i, j):
        if (i, j) == (0, 1):
            return [0, 0, 1]
        if (i, j) == (1, 0):
            return [0, 0, -1]
        return [0, 0, 0]
    return build(f, 3)


# ----------------------------------------------------------------------------
# Main checks
# ----------------------------------------------------------------------------

def main():
    report = {"task": "BD-49",
              "source": "Bresar 2021, p. 103, Question (2) after Theorem 6.16",
              "status": "REFUTED",
              "associativity": {},
              "dimension_table": {},
              "witnesses": [],
              "A0_zpd_certificate": {},
              "A_m_family": {},
              "minimal_dimension_boundary": {},
              "modular_checks": []}

    algebras = [
        ("Z2_zero", 2, z_zero(2)),
        ("Dual_numbers", 2, dual_numbers()),
        ("C_times_C", 2, cx_c()),
        ("N2_nilpotent", 2, n2_nilpotent()),
        ("C_plus_zero", 2, c_plus_zero()),
        ("A2_rad_square_zero_dim3", 3, a_rad_square_zero(2)),
        ("T2_upper_triangular", 3, upper_triangular(2)),
        ("C_t_t3", 3, truncated_poly(3)),
        ("C3", 3, build(lambda i, j: [1 if i == j == k else 0 for k in range(3)], 3)),
        ("C_times_Dual", 3, build(lambda i, j: (
            [1, 0, 0] if (i, j) == (0, 0) else
            [0, 1, 0] if (i, j) in [(0, 1), (1, 0), (1, 1)] else
            [0, 0, 1] if (i, j) in [(0, 2), (2, 0), (1, 2), (2, 1)] else
            [0, 0, 0]), 3)),
        ("N3_noncomm_dim3", 3, algebra_N3()),
        ("P2_path_mod_len2_dim4", 4, algebra_P2()),
        ("A0_zpd_dim4", 4, algebra_A0()),
        ("A1_unitization_dim5", 5, algebra_A1()),
        ("M2", 4, matrix_algebra(2)),
        ("T3", 6, upper_triangular(3)),
    ]

    print("=" * 78)
    print("BD-49 exact verification: continuous cyclic derivations A -> A*")
    print("Question: is every continuous cyclic derivation inner?  Answer: NO.")
    print("=" * 78)

    print("\n[1] Associativity over Z (all basis quadruples).")
    for name, n, C in algebras:
        checked, fail = check_associativity(C, n)
        ok = fail is None
        report["associativity"][name] = {"n": n, "checked": checked,
                                         "failures": [] if ok else [fail]}
        print("  %-26s n=%d  checked=%4d  failures=%s" % (name, n, checked, 0 if ok else 1))
        assert ok, "associativity failed for %s: %s" % (name, fail)

    print("\n[2] Exact dimension table over Q and F_p.")
    print("    columns: field | dim all derivations | dim cyclic derivations | dim inner | gap")
    for name, n, C in algebras:
        entry = {}
        for field in ["Q"] + ["F_%d" % p for p in PRIMES]:
            mod = None if field == "Q" else int(field[2:])
            all_d, cyc_d, inn_d = dimensions(C, n, mod)
            gap = cyc_d - inn_d
            entry[field] = {"all_derivations": all_d, "cyclic_derivations": cyc_d,
                            "inner_derivations": inn_d, "gap": gap}
        report["dimension_table"][name] = entry
        print("  %s (n=%d)" % (name, n))
        for field in ["Q", "F_2", "F_3", "F_5", "F_7", "F_101", "F_1000003"]:
            e = entry[field]
            print("    %-10s all=%2d  cyclic=%2d  inner=%2d  gap=%2d" %
                  (field, e["all_derivations"], e["cyclic_derivations"],
                   e["inner_derivations"], e["gap"]))
        # sanity: inner derivations are always cyclic derivations
        for field, e in entry.items():
            assert e["gap"] >= 0, "negative gap for %s over %s" % (name, field)

    print("\n[3] Explicit non-inner cyclic-derivation witnesses.")

    # Z2_zero: phi(e1,e2)=1
    Z2 = z_zero(2)
    phi_Z2 = [[0, 1], [-1, 0]]
    # A2_rad2: basis 1, x, y; phi(x,y)=1
    A2 = a_rad_square_zero(2)
    phi_A2 = [[0, 0, 0], [0, 0, 1], [0, -1, 0]]
    # Dual numbers in char 2: phi(eps,eps)=1
    D = dual_numbers()
    phi_D_2 = [[0, 0], [0, 1]]
    # N2: in char 3, phi(e,z)=-1, phi(z,e)=1; in char 2 the nonzero
    # cyclic derivation is the symmetric diagonal form phi(e,e)=1.
    N2 = n2_nilpotent()
    phi_N2_F2 = [[1, 0], [0, 0]]
    phi_N2_F3 = [[0, 2], [1, 0]]
    # C[t]/t^3: char 2 gives phi(t,t)=1; char 3 gives phi(t,t^2)=-1,
    # phi(t^2,t)=1.
    C3t = truncated_poly(3)
    phi_C3t_F2 = [[0, 0, 0], [0, 1, 0], [0, 0, 0]]
    phi_C3t_F3 = [[0, 0, 0], [0, 0, 2], [0, 1, 0]]
    # C + zero: char 2 gives phi(u,u)=1 on the 1-dimensional zero factor.
    Cplus0 = c_plus_zero()
    phi_Cplus0_F2 = [[0, 0], [0, 1]]
    # C x dual: char 2 gives phi(eps,eps)=1.
    CxD = build(lambda i, j: (
        [1, 0, 0] if (i, j) == (0, 0) else
        [0, 1, 0] if (i, j) in [(0, 1), (1, 0), (1, 1)] else
        [0, 0, 1] if (i, j) in [(0, 2), (2, 0), (1, 2), (2, 1)] else
        [0, 0, 0]), 3)
    phi_CxD_F2 = [[0, 0, 0], [0, 0, 0], [0, 0, 1]]
    # A0: basis e1,e2,e3,z with phi(e1,e2)=1, all other pairings zero.
    A0 = algebra_A0()
    phi_A0 = [[0, 1, 0, 0], [-1, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]
    # N3: basis e1,e2,z with phi(e1,z)=1, phi(z,e1)=-1, others zero.
    N3alg = algebra_N3()
    phi_N3 = [[0, 0, 1], [0, 0, 0], [-1, 0, 0]]
    # P2: basis e0,e1,a,b with phi(a,b)=-1, phi(b,a)=1, others zero.
    P2alg = algebra_P2()
    phi_P2 = [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]]

    witness_specs = [
        ("Z2_zero", Z2, 2, phi_Z2, [None] + PRIMES),
        ("A2_rad_square_zero", A2, 3, phi_A2, [None] + PRIMES),
        ("A0_zpd", A0, 4, phi_A0, [None] + PRIMES),
        ("Dual_numbers", D, 2, phi_D_2, [2]),
        ("N2_nilpotent", N2, 2, phi_N2_F2, [2]),
        ("N2_nilpotent", N2, 2, phi_N2_F3, [3]),
        ("C_t_t3", C3t, 3, phi_C3t_F2, [2]),
        ("C_t_t3", C3t, 3, phi_C3t_F3, [3]),
        ("C_plus_zero", Cplus0, 2, phi_Cplus0_F2, [2]),
        ("C_times_Dual", CxD, 3, phi_CxD_F2, [2]),
        ("N3_noncomm", N3alg, 3, phi_N3, [None] + PRIMES),
        ("P2_path_mod_len2", P2alg, 4, phi_P2, [None] + PRIMES),
    ]
    for wname, C, n, phi, mods in witness_specs:
        for mod in mods:
            res = check_witness(wname, C, n, phi, mod)
            report["witnesses"].append(res)
            status = "PASS" if res["is_non_inner_cyclic_derivation"] else "FAIL"
            print("  %-18s %-8s %s (skew_fail=%d der_fail=%d inner=%s)" % (
                wname, res["field"], status, len(res["skew_failures"]),
                res["derivation_failure_count"], res["is_inner"]))
            assert res["is_non_inner_cyclic_derivation"], res

    print("\n[3b] P2 is unital and generated by idempotents (hence zpd by Theorem 2.27).")
    P2 = algebra_P2()
    # basis e0=0, e1=1, a=2, b=3.  Candidates: e0, e1, e0+a, e1+b.
    gens = [
        [1, 0, 0, 0],
        [0, 1, 0, 0],
        [1, 0, 1, 0],
        [0, 1, 0, 1],
    ]
    def mul_vec(u, v, C, n):
        out = [0] * n
        for i in range(n):
            for j in range(n):
                if u[i] and v[j]:
                    for k in range(n):
                        out[k] += u[i] * v[j] * C[i][j][k]
        return out
    for gi, g in enumerate(gens):
        sq = mul_vec(g, g, P2, 4)
        assert sq == g, "generator %d is not idempotent" % gi
    # closure under multiplication by all basis vectors (left and right)
    basis_rows = gens[:]
    changed = True
    while changed:
        changed = False
        cur = [r[:] for r in basis_rows]
        for u in cur:
            for j in range(4):
                ej = [1 if k == j else 0 for k in range(4)]
                for w in (mul_vec(u, ej, P2, 4), mul_vec(ej, u, P2, 4)):
                    if any(w):
                        rk0 = rank_q(basis_rows, 4)
                        if rank_q(basis_rows + [w], 4) > rk0:
                            basis_rows.append(w)
                            changed = True
    gen_dim = rank_q(basis_rows, 4)
    zpd_gen = {"idempotent_generators": gens,
               "all_generators_idempotent": True,
               "generated_dimension": gen_dim,
               "is_unital_zpd": gen_dim == 4}
    report["P2_zpd_idempotent_certificate"] = zpd_gen
    print("  4 idempotent generators; generated dimension = %d (full algebra = 4)" % gen_dim)
    assert gen_dim == 4

    print("\n[4] A0 is zpd: exact finite linear certificate.")
    A0pq = algebra_A0_pqkz()
    # bilinear forms on A0: 16 variables phi[i][j]
    N = 16
    constraints = []
    def add_constraint(i, j):
        row = [0] * N
        row[i * 4 + j] = 1
        constraints.append(row)

    # phi(z, y) = 0 and phi(k, y) = 0, and phi(x, z) = phi(x, k) = 0
    for y in range(4):
        add_constraint(3, y)   # z * y = 0
        add_constraint(2, y)   # k * y = 0
        add_constraint(y, 3)   # y * z = 0
        add_constraint(y, 2)   # y * k = 0
    # x^2 = 0 for x = p, q, p+q gives phi(x,x) = 0
    for x in range(3):
        add_constraint(x, x)
    # x = p+q is index 2? In basis p=0,q=1,k=2,z=3, p+q is not a basis
    # vector; add its constraint phi(p+q,p+q)=0 explicitly:
    row = [0] * N
    for (i, j) in [(0, 0), (0, 1), (1, 0), (1, 1)]:
        row[i * 4 + j] += 1
    constraints.append(row)

    zpd_results = {}
    for mod in [None, 2, 3, 5, 101]:
        if mod is None:
            rk = rank_q(constraints, N)
            null = nullspace_q(constraints, N)
        else:
            rk = rank_mod(constraints, N, mod)
            # nullspace over F_p via simple Gaussian elimination
            work = [r[:] for r in constraints if any(x % mod for x in r)]
            m = len(work)
            piv = []
            r = 0
            for c in range(N):
                p_row = None
                for i in range(r, m):
                    if work[i][c] % mod != 0:
                        p_row = i
                        break
                if p_row is None:
                    continue
                work[r], work[p_row] = work[p_row], work[r]
                inv = pow(work[r][c] % mod, -1, mod)
                work[r] = [(x * inv) % mod for x in work[r]]
                for i in range(m):
                    if i != r and work[i][c] % mod != 0:
                        f = work[i][c] % mod
                        work[i] = [(a - f * b) % mod for a, b in zip(work[i], work[r])]
                piv.append(c)
                r += 1
                if r == m:
                    break
            free = [c for c in range(N) if c not in piv]
            null = []
            for fr in free:
                v = [0] * N
                v[fr] = 1
                for ri, pc in enumerate(piv):
                    v[pc] = (-work[ri][fr]) % mod
                null.append(v)
        fieldname = "Q" if mod is None else "F_%d" % mod
        # expected multiplication functional: coefficient of z in x*y
        expected = [C0 for C0 in [A0pq[i // 4][i % 4][3] for i in range(N)]]
        # check nullspace dimension is 1 and its generator is proportional to expected
        ok = (len(null) == 1)
        if ok:
            v = null[0]
            # find nonzero entry of expected
            pos = next((i for i in range(N) if (expected[i] % (mod or 1 if mod is None else mod)) != 0), None)
            if mod is None:
                pos = next((i for i in range(N) if expected[i] != 0), None)
                assert pos is not None
                lam = Fraction(v[pos], expected[pos])
                ok = all(Fraction(v[i]) == lam * expected[i] for i in range(N))
            else:
                pos = next((i for i in range(N) if expected[i] % mod != 0), None)
                assert pos is not None
                lam = (v[pos] * pow(expected[pos] % mod, -1, mod)) % mod
                ok = all(v[i] % mod == (lam * expected[i]) % mod for i in range(N))
        zpd_results[fieldname] = {"constraints": len(constraints), "rank": rk,
                                  "nullity": N - rk, "equals_product_functional": ok}
        print("  %-6s constraints=%d rank=%d nullity=%d equals_tau(xy)=%s" %
              (fieldname, len(constraints), rk, N - rk, ok))
        assert (N - rk) == 1 and ok, "A0 zpd check failed over %s" % fieldname
    report["A0_zpd_certificate"] = zpd_results

    print("\n[4b] N3 is zpd: same finite certificate (basis e1,e2,z).")
    N3z = algebra_N3()
    N3N = 9
    consN3 = []
    def addN3(i, j):
        row = [0] * N3N
        row[i * 3 + j] = 1
        consN3.append(row)
    for y in range(3):
        addN3(2, y)
        addN3(y, 2)
    addN3(0, 0)
    addN3(1, 1)
    row = [0] * N3N
    for (i, j) in [(0, 0), (0, 1), (1, 0), (1, 1)]:
        row[i * 3 + j] += 1
    consN3.append(row)
    for mod in [None, 2, 3, 5, 101]:
        rk = rank_q(consN3, N3N) if mod is None else rank_mod(consN3, N3N, mod)
        fieldname = "Q" if mod is None else "F_%d" % mod
        print("  %-6s constraints=%d rank=%d nullity=%d" %
              (fieldname, len(consN3), rk, N3N - rk))
        assert (N3N - rk) == 1
    report["N3_zpd_certificate"] = {"constraints": len(consN3),
                                    "nullity_over_Q": 1,
                                    "nullity_over_F2": 1}

    print("\n[5] Family A_m = F[x_1,...,x_m]/(x_1,...,x_m)^2, m=1..5.")
    for m in range(1, 6):
        C = a_rad_square_zero(m)
        n = m + 1
        entry = {}
        for mod in [None, 2, 3, 5]:
            all_d, cyc_d, inn_d = dimensions(C, n, mod)
            entry["Q" if mod is None else "F_%d" % mod] = {
                "all_derivations": all_d, "cyclic_derivations": cyc_d,
                "inner_derivations": inn_d, "gap": cyc_d - inn_d}
        q = entry["Q"]
        p2 = entry["F_2"]
        p3 = entry["F_3"]
        expected_q = m * (m - 1) // 2
        expected_p2 = m * (m + 1) // 2
        print("  m=%d (dim %d): Q cyclic=%d (expected %d), inner=%d | "
              "F2 cyclic=%d (expected %d), inner=%d | F3 cyclic=%d" %
              (m, n, q["cyclic_derivations"], expected_q, q["inner_derivations"],
               p2["cyclic_derivations"], expected_p2, p2["inner_derivations"],
               p3["cyclic_derivations"]))
        assert q["cyclic_derivations"] == expected_q
        assert p2["cyclic_derivations"] == expected_p2
        assert q["inner_derivations"] == 0 and p2["inner_derivations"] == 0
        assert p3["cyclic_derivations"] == expected_q
        report["A_m_family"]["m=%d" % m] = entry

    print("\n[6] Minimal-dimension boundary cases.")
    # one-dimensional algebras
    zero1 = build(lambda i, j: [0], 1)
    field1 = build(lambda i, j: [1], 1)
    for nm, C1 in [("zero_1dim_Q", zero1), ("field_1dim_Q", field1)]:
        a, c, inr = dimensions(C1, 1, None)
        report["minimal_dimension_boundary"][nm] = {"all": a, "cyclic": c, "inner": inr}
        print("  %-22s Q: cyclic=%d inner=%d" % (nm, c, inr))
    a2, c2, i2 = dimensions(zero1, 1, 2)
    a2f, c2f, i2f = dimensions(field1, 1, 2)
    report["minimal_dimension_boundary"]["zero_1dim_F2"] = {"all": a2, "cyclic": c2, "inner": i2}
    report["minimal_dimension_boundary"]["field_1dim_F2"] = {"all": a2f, "cyclic": c2f, "inner": i2f}
    print("  zero_1dim              F2: cyclic=%d inner=%d (counterexample in char 2)" % (c2, i2))
    print("  field_1dim             F2: cyclic=%d inner=%d" % (c2f, i2f))
    assert c2 == 1 and i2 == 0
    assert c2f == 0
    res1 = check_witness("zero_1dim", zero1, 1, [[1]], 2)
    report["witnesses"].append(res1)
    print("  zero_1dim              F2: witness phi(e,e)=1 PASS=%s" %
          res1["is_non_inner_cyclic_derivation"])
    assert res1["is_non_inner_cyclic_derivation"]

    # 2-dimensional unital algebras over Q: Dual and C x C
    for nm, C2 in [("Dual_unital_Q", dual_numbers()), ("CxC_unital_Q", cx_c())]:
        a, c, inr = dimensions(C2, 2, None)
        report["minimal_dimension_boundary"][nm] = {"all": a, "cyclic": c, "inner": inr}
        print("  %-22s Q: cyclic=%d inner=%d" % (nm, c, inr))
        assert c == 0 and inr == 0
    # Dual in char 2 already checked; verify witness check for Dual char2 done above.

    print("\n[7] Summary assertions.")
    # Z2 over Q: cyclic 1 inner 0
    e = report["dimension_table"]["Z2_zero"]["Q"]
    assert e == {"all_derivations": 4, "cyclic_derivations": 1,
                 "inner_derivations": 0, "gap": 1}
    # A2 over Q: cyclic 1 inner 0
    e = report["dimension_table"]["A2_rad_square_zero_dim3"]["Q"]
    assert e["cyclic_derivations"] == 1 and e["inner_derivations"] == 0
    # A0 over Q: cyclic 5 inner 1 gap 4
    e = report["dimension_table"]["A0_zpd_dim4"]["Q"]
    assert e["cyclic_derivations"] == 5 and e["inner_derivations"] == 1 and e["gap"] == 4
    # A1 over Q: cyclic 5 inner 1 gap 4
    e = report["dimension_table"]["A1_unitization_dim5"]["Q"]
    assert e["cyclic_derivations"] == 5 and e["inner_derivations"] == 1 and e["gap"] == 4
    # T2, T3, M2 are cyclically amenable over Q
    for nm in ["T2_upper_triangular", "T3", "M2"]:
        e = report["dimension_table"][nm]["Q"]
        assert e["gap"] == 0
    print("  ALL BD-49 EXACT CHECKER ASSERTIONS PASSED")

    # write JSON certificate
    out = ROOT / "results" / "bd49-cyclic-derivation-inner-certificate.json"
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print("  certificate written to", out.relative_to(ROOT))


if __name__ == "__main__":
    main()
