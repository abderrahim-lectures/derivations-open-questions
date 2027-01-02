#!/usr/bin/env python3
"""Exact multilinear functional-identity checks for selected Lie subalgebras.

IMPORTANT SCOPE: this script tests Definitions 3.1(a),(b) of Bresar-Chebotar-
Martindale (2007) restricted to F-multilinear functions E_i,F_j (values on basis
tuples determine the maps).  It is not a decision procedure for arbitrary maps;
the module m2t2_check.py handles arbitrary maps for finite small sets.
All field arithmetic is exact modulo the prime p (p=101 here); no randomness.
"""
import itertools, time, sys
import ml_tester as mt

def canonical_cases(max_m):
    """Representatives of (I,J,m) under simultaneous permutation of the m variables.
    The orbit is determined by (m, |I|, |J|, |I cap J|); union must be all m variables.
    We include empty I or J and all cases with max(|I|,|J|) <= 3."""
    seen = set()
    out = []
    for m in range(1, max_m + 1):
        allv = set(range(m))
        for ri in range(0, min(3, m) + 1):
            for I in itertools.combinations(range(m), ri):
                for rj in range(0, min(3, m) + 1):
                    for J in itertools.combinations(range(m), rj):
                        if ri + rj == 0:
                            continue
                        if set(I) | set(J) != allv:
                            continue
                        key = (m, len(I), len(J), len(set(I) & set(J)))
                        if key in seen:
                            continue
                        seen.add(key)
                        out.append((I, J, m))
    return out

def matvec(M, p):
    return [x % p for row in M for x in row]

def Aij(n, i, j):
    return [[1 if (a, b) == (i, j) else 0 for b in range(n)] for a in range(n)]

def skew(n, i, j):
    return [[(1 if (a, b) == (i, j) else (p-1 if (a, b) == (j, i) else 0)) % p
             for b in range(n)] for a in range(n)]

def span_basis_vecs(vecs, p):
    return mt.span_basis(vecs, p)

def center_scalars(n, p):
    v = [0] * (n*n)
    for i in range(n):
        v[i*n + i] = 1
    return [v]

def run_suite(name, n, basis, max_m, p, expect_fail=False):
    alg = mt.matrix_algebra(n, p)
    center = center_scalars(n, p)
    cases = canonical_cases(max_m)
    t0 = time.time()
    fails = []
    for (I, J, m) in cases:
        res = mt.check_case(alg, basis, center, I, J, m, p)
        if (not res['a_ok']) or ('b_ok' in res and not res['b_ok']):
            fails.append((I, J, m, res))
    dt = time.time() - t0
    print("%-18s dim=%-2d m<=%d orbits=%-3d time=%5.2fs failures=%d %s" %
          (name, len(basis), max_m, len(cases), dt, len(fails),
           "(expected failure found)" if expect_fail and fails else
           ("UNEXPECTED FAILURE" if fails else "no multilinear failure in range")))
    for (I, J, m, res) in fails[:3]:
        print("   FAIL I=%s J=%s m=%d %s" % (I, J, m, {k: res[k] for k in res}))
    if expect_fail and not fails:
        raise AssertionError("expected failure for " + name)
    return fails

if __name__ == '__main__':
    p = 101
    print("=== BD-16 exact multilinear FI checks over F_%d ===" % p)
    print("Field arithmetic: exact elimination over F_%d; canonical variable-label orbits." % p)

    # M_2(F_101), full matrix algebra: known not 3-free (CH); quick sanity m=2
    M2basis = [[1 if k == i else 0 for k in range(4)] for i in range(4)]
    run_suite("M2_full", 2, M2basis, 2, p, expect_fail=True)

    # sl_2 3-dimensional irreducible in M_3
    H = matvec([[1,0,0],[0,0,0],[0,0,-1]], p)
    E = matvec([[0,1,0],[0,0,1],[0,0,0]], p)
    F = matvec([[0,0,0],[1,0,0],[0,1,0]], p)
    sl2 = span_basis_vecs([H,E,F], p)
    run_suite("sl2_in_M3", 3, sl2, 2, p, expect_fail=True)

    # so_3 in M_3
    so3 = span_basis_vecs([matvec(skew(3,0,1),p), matvec(skew(3,0,2),p), matvec(skew(3,1,2),p)], p)
    run_suite("so3_in_M3", 3, so3, 2, p, expect_fail=True)

    # sl_3 in M_3: all multilinear cases with m <= 4 (orbits under S_m)
    sl3vecs = []
    for i in range(3):
        for j in range(3):
            if i != j:
                sl3vecs.append(matvec(Aij(3,i,j), p))
    sl3vecs.append(matvec([[1,0,0],[0,p-1,0],[0,0,0]], p))
    sl3vecs.append(matvec([[1,0,0],[0,0,0],[0,0,p-1]], p))
    sl3 = span_basis_vecs(sl3vecs, p)
    run_suite("sl3_in_M3", 3, sl3, 3, p)
    # Optional m=4 run (more expensive); controlled by FULL_ML=1
    import os
    if os.environ.get("FULL_ML", "0") == "1":
        run_suite("sl3_in_M3", 3, sl3, 4, p)

    # M_3 full: sanity m <= 2 (known 3-free by BCM Cor 2.23)
    M3basis = [[1 if k == i else 0 for k in range(9)] for i in range(9)]
    run_suite("M3_full", 3, M3basis, 2, p)

    # so_4 in M_4: expected central identity failure
    pairs4 = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
    so4 = span_basis_vecs([matvec(skew(4,i,j),p) for (i,j) in pairs4], p)
    run_suite("so4_in_M4", 4, so4, 2, p, expect_fail=True)

    # so_5 in M_5: no failure m <= 2
    pairs5 = [(i,j) for i in range(5) for j in range(i+1,5)]
    so5 = span_basis_vecs([matvec(skew(5,i,j),p) for (i,j) in pairs5], p)
    run_suite("so5_in_M5", 5, so5, 2, p)

    # sp_4 in M_4: standard symplectic form; build K = {X : X^T J + J X = 0}
    def sp_basis(n, p):
        J = [[0]*n for _ in range(n)]
        m = n//2
        for i in range(m):
            J[i][m+i] = 1
            J[m+i][i] = p-1
        rows = []
        for a in range(n):
            for b in range(n):
                row = []
                for c in range(n):
                    for d in range(n):
                        val = ((1 if a == d else 0) * J[c][b] + J[a][c] * (1 if d == b else 0)) % p
                        row.append(val)
                rows.append(row)
        # nullspace of rows (variables x_cd)
        A = [r[:] for r in rows]; piv = []; r = 0; ncols = n*n
        for c in range(ncols):
            pr = next((i for i in range(r, len(A)) if A[i][c] % p), None)
            if pr is None: continue
            A[r], A[pr] = A[pr], A[r]
            inv = pow(A[r][c], p-2, p); A[r] = [(x*inv) % p for x in A[r]]
            for i in range(len(A)):
                if i != r and A[i][c] % p:
                    fac = A[i][c] % p
                    A[i] = [(A[i][j] - fac*A[r][j]) % p for j in range(ncols)]
            piv.append(c); r += 1
        free = [c for c in range(ncols) if c not in piv]
        vecs = []
        for f in free:
            v = [0]*ncols; v[f] = 1
            for i,c in enumerate(piv):
                v[c] = (-A[i][f]) % p
            vecs.append(v)
        return span_basis_vecs(vecs, p)
    sp4 = sp_basis(4, p)
    run_suite("sp4_in_M4", 4, sp4, 2, p)

    # so_6 in M_6: no failure m <= 2
    pairs6 = [(i,j) for i in range(6) for j in range(i+1,6)]
    so6 = span_basis_vecs([matvec(skew(6,i,j),p) for (i,j) in pairs6], p)
    run_suite("so6_in_M6", 6, so6, 2, p)

    # T_3(F) scalar upper triangular: expected failure m=2
    t3vecs = [matvec(Aij(3,i,j), p) for i in range(3) for j in range(i,3)]
    t3 = span_basis_vecs(t3vecs, p)
    run_suite("T3_in_M3", 3, t3, 2, p, expect_fail=True)

    print("ALL BD-16 MULTILINEAR CHECKS COMPLETED")
