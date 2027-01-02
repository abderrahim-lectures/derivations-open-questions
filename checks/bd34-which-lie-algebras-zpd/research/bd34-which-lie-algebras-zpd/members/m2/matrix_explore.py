"""Exact exploration of matrix Lie algebras over F_2 and F_3.

Uses exhaustive enumeration over all field vectors (no sampling), so the
computed span K'_L is exact over a finite field.
"""
from itertools import product
import sys, os
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '../../../research/bd34-which-lie-algebras-zpd')))
from zpd_core import Field, LieAlgebra, rref, nullspace


def matrix_basis(n, kind):
    """List of n x n matrices (as list of rows) forming a basis."""
    mats = []
    if kind in ('gl', 'sl', 'pgl'):
        for i in range(n):
            for j in range(n):
                M = [[0]*n for _ in range(n)]
                M[i][j] = 1
                mats.append(M)
        if kind == 'sl':
            # trace-zero basis: e_ii - e_nn for i<n, plus e_ij i!=j
            mats = []
            for i in range(n-1):
                M = [[0]*n for _ in range(n)]
                M[i][i] = 1; M[n-1][n-1] = -1
                mats.append(M)
            for i in range(n):
                for j in range(n):
                    if i != j:
                        M = [[0]*n for _ in range(n)]
                        M[i][j] = 1
                        mats.append(M)
    elif kind == 'strict':
        for i in range(n):
            for j in range(i+1, n):
                M = [[0]*n for _ in range(n)]
                M[i][j] = 1
                mats.append(M)
    elif kind == 'tri':
        for i in range(n):
            for j in range(i, n):
                M = [[0]*n for _ in range(n)]
                M[i][j] = 1
                mats.append(M)
    elif kind == 'symplectic':
        # Standard J = [[0,I_m],[-I_m,0]], m=n/2. Equation X^T J + J X=0.
        # Only valid when n even; produce basis by solving linear equations.
        assert n % 2 == 0
        m = n//2
        J = [[0]*n for _ in range(n)]
        for i in range(m):
            J[i][m+i] = 1
            J[m+i][i] = -1
        # unknowns x_{ij}; linear equations from X^T J + J X = 0
        rows = []
        idx = {(i,j): i*n+j for i in range(n) for j in range(n)}
        for r in range(n):
            for s in range(n):
                row = [0]*(n*n)
                # X^T J: sum_k X_{k,r} J_{k,s}
                for k in range(n):
                    if J[k][s]:
                        row[idx[(k,r)]] += J[k][s]
                # J X: sum_k J_{r,k} X_{k,s}
                for k in range(n):
                    if J[r][k]:
                        row[idx[(k,s)]] += J[r][k]
                rows.append(row)
        ns = nullspace(Field('Q'), rows, n*n)  # characteristic-free linear relations
        for v in ns:
            M = [[v[i*n+j] for j in range(n)] for i in range(n)]
            mats.append([[int(x) for x in row] for row in M])
    elif kind == 'skew':
        # transpose-skew matrices: e_ij - e_ji
        for i in range(n):
            for j in range(i+1, n):
                M = [[0]*n for _ in range(n)]
                M[i][j] = 1; M[j][i] = -1
                mats.append(M)
    else:
        raise ValueError(kind)
    return mats


def mat_mul(A, B, p):
    n = len(A)
    C = [[0]*n for _ in range(n)]
    for i in range(n):
        for k in range(n):
            if A[i][k]:
                aik = A[i][k] % p
                for j in range(n):
                    if B[k][j]:
                        C[i][j] = (C[i][j] + aik * (B[k][j] % p)) % p
    return C


def comm(A, B, p):
    AB = mat_mul(A, B, p)
    BA = mat_mul(B, A, p)
    n = len(A)
    return [[(AB[i][j] - BA[i][j]) % p for j in range(n)] for i in range(n)]


def flatten_span_basis(mats, p):
    """Return a basis (coordinate vectors) of span of matrices over F_p."""
    n = len(mats[0])
    rows = []
    for M in mats:
        rows.append([M[i][j] % p for i in range(n) for j in range(n)])
    A, piv = rref(Field('mod', p), rows, n*n)
    return A[:len(piv)], piv


def lie_from_matrices(mats, p, name):
    """Build LieAlgebra from spanning list of matrices (must be linearly independent)."""
    n = len(mats[0])
    vecs, piv = flatten_span_basis(mats, p)
    d = len(vecs)
    # Need a basis of the subspace, each vector converted to matrix.
    basis = []
    for v in vecs:
        M = [[v[i*n+j] for j in range(n)] for i in range(n)]
        basis.append(M)
    # Express commutators in this basis.  Build matrix of basis coordinates d x n^2 and invert.
    # Simpler: solve each commutator against basis using rref augmented.
    F = Field('mod', p)
    B = [[basis[k][i][j] for i in range(n) for j in range(n)] for k in range(d)]  # d x n^2
    # coordinate extraction: transpose rows? Given v in span, solve c^T B = v^T. Use rref on B rows with pivot columns.
    # Find coordinates sequentially via elimination of rows B and tracking combos.
    # Implement gauss_jordan on B with identity.
    aug = [B[k][:] + [1 if r == k else 0 for r in range(d)] for k in range(d)]
    # row operations produce pivot columns and coefficient transformation
    pivots = []
    r = 0
    for c in range(n*n):
        if r >= d: break
        piv = next((i for i in range(r, d) if aug[i][c] % p), None)
        if piv is None: continue
        aug[r], aug[piv] = aug[piv], aug[r]
        inv = pow(aug[r][c] % p, p-2, p)
        aug[r] = [(x*inv) % p for x in aug[r]]
        for i in range(d):
            if i != r and aug[i][c] % p:
                fac = aug[i][c] % p
                aug[i] = [(aug[i][j] - fac*aug[r][j]) % p for j in range(n*n + d)]
        pivots.append(c)
        r += 1
    assert len(pivots) == d
    # For vector v, coordinate k is sum over pivot rows: if v[c_r] then aug[r][n*n+k]
    def coords(v):
        out = [0]*d
        for rr, c in enumerate(pivots):
            vc = v[c] % p
            if vc:
                for k in range(d):
                    out[k] = (out[k] + vc * aug[rr][n*n+k]) % p
        return out
    brackets = [[[0]*d for _ in range(d)] for _ in range(d)]
    for i in range(d):
        for j in range(d):
            C = comm(basis[i], basis[j], p)
            cv = [C[a][b] % p for a in range(n) for b in range(n)]
            brackets[i][j] = coords(cv)
            brackets[j][i] = [(-x) % p for x in brackets[i][j]]
    L = LieAlgebra(F, d, brackets, name)
    return L, basis


def exhaustive_span_K(L):
    """Exact span K'_L by enumerating every x in L (finite field)."""
    F = L.F; n = L.n; m = L.m
    p = F.p
    # basis vectors of F^n
    vecs_all = [list(t) for t in product(range(p), repeat=n)]
    rows = []
    # incremental echelon to keep memory reasonable
    # We'll just append wedges; for n<=6, p=2/3 modest.
    for x in vecs_all:
        if all(v == 0 for v in x): continue
        A = L.ad_matrix(x)
        ker = nullspace(F, A, n)
        for y in ker:
            w = L.wedge_vector(x, y)
            if any(v % p for v in w):
                rows.append(w)
    if not rows:
        return 0, []
    R, piv = rref(F, rows, m)
    return len(piv), R[:len(piv)]


def decide(mats, p, name):
    L, basis = lie_from_matrices(mats, p, name)
    ok, info = L.check_lie()
    if not ok:
        return {'name': name, 'p': p, 'error': info}
    mp = L.M_prime_basis()
    rk_sk, sk = exhaustive_span_K(L)
    zpd = (rk_sk == len(mp))
    return {'name': name, 'p': p, 'dim': L.n, 'dim_L2': L.m,
            'dim_bracket': L.m - len(mp), 'dim_M': len(mp),
            'dim_spanK': rk_sk, 'zpd': zpd, 'L': L}


if __name__ == '__main__':
    tests = [
        ('gl', 2), ('sl', 2), ('strict', 3), ('tri', 2), ('tri', 3),
        ('strict', 4), ('symplectic', 2), ('skew', 3), ('skew', 4),
    ]
    for p in (2, 3):
        for kind, n in tests:
            mats = matrix_basis(n, kind)
            d = len(mats)
            # skip if too many vectors for exhaustive enumeration
            if p ** d > 300000:
                print('SKIP', kind, n, 'p', p, 'dim', d, 'vectors', p**d)
                continue
            res = decide(mats, p, f'{kind}_{n}')
            print(p, kind, n, {k: v for k, v in res.items() if k not in ('L',) })
