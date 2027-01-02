"""Exact checks for the cyclic radical-square-zero family C_n.

Run: python3 verify_cyclic.py
Outputs deterministic exact lines and ends with ALL CYCLIC FAMILY CHECKS PASSED.
"""
import itertools
from cyclic_family import *

PRIMES = [2, 3, 1009]

def is_associative(am, p):
    d = len(am)
    for i in range(d):
        for j in range(d):
            for k in range(d):
                # (e_i e_j) e_k vs e_i (e_j e_k)
                for l in range(d):
                    lhs = sum(am[i][j][t] * am[t][k][l] for t in range(d)) % p
                    rhs = sum(am[j][k][t] * am[i][t][l] for t in range(d)) % p
                    if lhs != rhs:
                        return False
    return True

def unit_vector_exists(am, p):
    d = len(am)
    # find u with u e_j = e_j and e_j u = e_j for all j
    eqs = []
    rhs = []
    for j in range(d):
        for comp in range(d):
            eqs.append([am[i][j][comp] for i in range(d)])
            rhs.append(1 if comp == j else 0)
            eqs.append([am[j][i][comp] for i in range(d)])
            rhs.append(1 if comp == j else 0)
    # solve by RREF augmented
    m = len(eqs)
    k = d
    M = [list(eqs[i]) + [rhs[i] % p] for i in range(m)]
    r = 0
    pivots = []
    for c in range(k):
        piv = next((i for i in range(r, m) if M[i][c] % p), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], -1, p)
        M[r] = [(x * inv) % p for x in M[r]]
        for i in range(m):
            if i != r and M[i][c] % p:
                f = M[i][c]
                M[i] = [(M[i][j] - f * M[r][j]) % p for j in range(k + 1)]
        pivots.append(c)
        r += 1
        if r == m:
            break
    for i in range(r, m):
        if M[i][k] % p:
            return False
    return True

def mat_vec_zero(rows, v, p):
    return all(sum(row[j] * v[j] for j in range(len(v))) % p == 0 for row in rows)

print("=== Cyclic radical-square-zero family C_n: exact checks ===")

# 1. Structural spanning-set checks from the proof for n=2..8
for n in range(2, 9):
    d = 2 * n
    for p in PRIMES:
        am = cycle_table(p, n)
        mu, muop = mu_muop_rows(am, p)
        dim_ker_mu = len(nullspace(mu, d * d, p))
        dim_K = len(nullspace(mu + muop, d * d, p))
        CZ = claimed_Z_basis(n)
        CK = claimed_K_basis(n)
        assert len(CZ) == 4 * n * n - 2 * n
        assert len(CK) == 4 * n * n - 3 * n
        assert dim_ker_mu == 4 * n * n - 2 * n
        assert dim_K == 4 * n * n - 3 * n
        for v in CZ:
            assert mat_vec_zero(mu, v, p)
        for v in CK:
            assert mat_vec_zero(mu, v, p) and mat_vec_zero(muop, v, p)
        assert rank(CZ, d * d, p) == 4 * n * n - 2 * n
        assert rank(CK, d * d, p) == 4 * n * n - 3 * n
    # integer decomposition identities g1 and g2
    amint = cycle_table(2, n)  # entries 0,1
    e = [unit(d, i) for i in range(n)]
    a = [unit(d, n + i) for i in range(n)]
    for i in range(n):
        nx = (i + 1) % n
        # g1 = e_i (x) a_i - a_i (x) e_{i+1}
        g1 = vec_add(tensor(e[i], a[i]), vec_neg(tensor(a[i], e[nx])))
        decom1 = vec_add(tensor(e[i], e[nx]),
                        vec_neg(tensor(a[i], a[i])),
                        tensor(vec_add(e[i], a[i]), vec_add(a[i], vec_neg(e[nx]))))
        assert vec_eq(g1, decom1)
        # g2 = e_{i+1} (x) a_i - a_i (x) e_i
        g2 = vec_add(tensor(e[nx], a[i]), vec_neg(tensor(a[i], e[i])))
        decom2 = vec_add(tensor(e[nx], e[i]),
                        vec_neg(tensor(a[i], a[i])),
                        tensor(vec_add(e[nx], a[i]), vec_add(a[i], vec_neg(e[i]))))
        assert vec_eq(g2, decom2)
        # all rank-one tensors in these decompositions have zero products both ways
        pairs = [
            (e[i], e[nx]),
            (a[i], a[i]),
            (vec_add(e[i], a[i]), vec_add(a[i], vec_neg(e[nx]))),
            (e[nx], e[i]),
            (vec_add(e[nx], a[i]), vec_add(a[i], vec_neg(e[i]))),
        ]
        for u, v in pairs:
            assert not any(int_prod(amint, u, v))
            assert not any(int_prod(amint, v, u))
    print("n=%2d: claimed Z rank=%d (=4n^2-2n), claimed K rank=%d (=4n^2-3n), g1/g2 identities OK for p in %s"
          % (n, 4 * n * n - 2 * n, 4 * n * n - 3 * n, PRIMES))

# 2. Brute-force independent dimension computations for small (p,n)
enum_cases = [(2, 2), (2, 3), (2, 4), (2, 5), (3, 2), (3, 3), (3, 4), (5, 2)]
for p, n in enum_cases:
    d = 2 * n
    am = cycle_table(p, n)
    assert is_associative(am, p)
    assert unit_vector_exists(am, p)
    dimZ, dimJ, dimK = enumerate_ZJK(am, p)
    assert dimZ == 4 * n * n - 2 * n, (p, n, dimZ)
    assert dimJ == 4 * n * n - 3 * n, (p, n, dimJ)
    assert dimK == 4 * n * n - 3 * n, (p, n, dimK)
    print("brute force p=%d n=%d (dim %d): dimZ=%d dimJ=%d dimK=%d Def=0 zpd=yes"
          % (p, n, d, dimZ, dimJ, dimK))

# 3. C_4 special structural checks over F_3
p = 3
n = 2
d = 4
am = cycle_table(p, n)
# space of associative forms T(xy,z)=T(x,yz), variables t[i][j]=T(e_i,e_j)
eqs = []
for i in range(d):
    for j in range(d):
        for k in range(d):
            row = [0] * (d * d)
            for t in range(d):
                if am[i][j][t]:
                    row[t * d + k] = (row[t * d + k] + am[i][j][t]) % p
                if am[j][k][t]:
                    row[i * d + t] = (row[i * d + t] - am[j][k][t]) % p
            eqs.append(row)
assoc_forms = nullspace(eqs, d * d, p)
sym_eqs = eqs[:]
for i in range(d):
    for j in range(i + 1, d):
        row = [0] * (d * d)
        row[i * d + j] = 1
        row[j * d + i] = (-1) % p
        sym_eqs.append(row)
sym_forms = nullspace(sym_eqs, d * d, p)

def det_mod(M, p):
    A = [[x % p for x in row] for row in M]
    m = len(A)
    det = 1
    for c in range(m):
        piv = next((r for r in range(c, m) if A[r][c]), None)
        if piv is None:
            return 0
        if piv != c:
            A[c], A[piv] = A[piv], A[c]
            det = (-det) % p
        det = det * A[c][c] % p
        inv = pow(A[c][c], -1, p)
        for r in range(c + 1, m):
            f = A[r][c] * inv % p
            if f:
                for j in range(c, m):
                    A[r][j] = (A[r][j] - f * A[c][j]) % p
    return det

def form_matrix(coeffs, basis):
    return [[sum(coeffs[a] * basis[a][i * d + j] for a in range(len(basis))) % p
             for j in range(d)] for i in range(d)]

frob = False
for coeffs in itertools.product(range(p), repeat=len(assoc_forms)):
    if det_mod(form_matrix(coeffs, assoc_forms), p) != 0:
        frob = True
        break
sym_nondeg = False
for coeffs in itertools.product(range(p), repeat=len(sym_forms)):
    if det_mod(form_matrix(coeffs, sym_forms), p) != 0:
        sym_nondeg = True
        break
assert frob is True
assert sym_nondeg is False
print("C_4 over F_3: Frobenius=yes (assoc form space dim %d); symmetric nondeg associative form exists=%s (sym space dim %d)"
      % (len(assoc_forms), sym_nondeg, len(sym_forms)))

# 4. C_4 derivation check: dim Der(A,A*) = 3, dim[A,A]=2, so H^1(A,A*) has dim 1
der_eqs = []
for i in range(d):
    for j in range(d):
        for k in range(d):
            row = [0] * (d * d)
            for t in range(d):
                if am[i][j][t]:
                    row[t * d + k] = (row[t * d + k] + am[i][j][t]) % p
            for u in range(d):
                if am[j][k][u]:
                    row[i * d + u] = (row[i * d + u] - am[j][k][u]) % p
                if am[k][i][u]:
                    row[j * d + u] = (row[j * d + u] - am[k][i][u]) % p
            der_eqs.append(row)
der_dim = len(nullspace(der_eqs, d * d, p))
comm_rows = []
for i in range(d):
    for j in range(d):
        comm_rows.append([(am[i][j][t] - am[j][i][t]) % p for t in range(d)])
comm_dim = rank(comm_rows, d, p)
assert der_dim == 3 and comm_dim == 2
print("C_4 over F_3: dim Der(A,A*)=%d, dim[A,A]=%d, dim H^1(A,A*)=%d"
      % (der_dim, comm_dim, der_dim - comm_dim))

print("=== ALL CYCLIC FAMILY CHECKS PASSED ===")
