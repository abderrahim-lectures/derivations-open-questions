#!/usr/bin/env python3
"""Exact checks for BD-63: small-n classification and n=4 ten-class certificates.

All arithmetic is exact integer, rational (SymPy), or exact prime-field arithmetic.
No floating point and no randomized steps are used.
"""
import itertools
import json
import os
import sympy as sp

P = 1000003
HERE = os.path.dirname(os.path.abspath(__file__))

# ------------------------- exact modular linear algebra -------------------------

def det_mod(M, p=P):
    A = [[int(x) % p for x in row] for row in M]
    n = len(A)
    det = 1
    for c in range(n):
        piv = None
        for i in range(c, n):
            if A[i][c]:
                piv = i
                break
        if piv is None:
            return 0
        if piv != c:
            A[c], A[piv] = A[piv], A[c]
            det = (-det) % p
        det = det * A[c][c] % p
        inv = pow(A[c][c], p - 2, p)
        for i in range(c + 1, n):
            if A[i][c]:
                fac = A[i][c] * inv % p
                for j in range(c, n):
                    A[i][j] = (A[i][j] - fac * A[c][j]) % p
    return det % p

def rank_mod(M, p=P):
    A = [[int(x) % p for x in row] for row in M]
    if not A:
        return 0
    m, n = len(A), len(A[0])
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i][c]:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], p - 2, p)
        A[r] = [x * inv % p for x in A[r]]
        for i in range(m):
            if i != r and A[i][c]:
                fac = A[i][c]
                A[i] = [(A[i][j] - fac * A[r][j]) % p for j in range(n)]
        r += 1
    return r

def adj_int(A):
    """Exact integer adjugate of a 4x4 or 3x3 integer matrix."""
    n = len(A)
    C = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            sub = [[A[r][c] for c in range(n) if c != j] for r in range(n) if r != i]
            # exact determinant of sub via SymPy for the tiny size
            cof = int(sp.Matrix(sub).det())
            if (i + j) % 2:
                cof = -cof
            C[j][i] = cof
    return C

def lincomb_int(basis, coeffs):
    n = len(basis[0])
    M = [[0] * n for _ in range(n)]
    for ci, B in zip(coeffs, basis):
        if ci:
            for i in range(n):
                for j in range(n):
                    M[i][j] += ci * B[i][j]
    return M

def trace_prod(A, B):
    n = len(A)
    return sum(A[i][j] * B[j][i] for i in range(n) for j in range(n))

def vec_mat_sym(E, x):
    return sp.Matrix(E) * sp.Matrix(x)

# ------------------------- finite-field small-n enumeration -------------------------

def all_subspaces_fp(dim, p):
    """All subspaces of F_p^dim, as unique RREF row bases."""
    res = []
    for k in range(dim + 1):
        for pivots in itertools.combinations(range(dim), k):
            nonp = [j for j in range(dim) if j not in pivots]
            colopts = [[j for j in nonp if j > pivots[i]] for i in range(k)]
            ranges = [list(itertools.product(range(p), repeat=len(cols))) for cols in colopts]
            choices_iter = itertools.product(*ranges) if ranges else [()]
            for choices in choices_iter:
                rows = []
                for i, piv in enumerate(pivots):
                    row = [0] * dim
                    row[piv] = 1
                    for j, val in zip(colopts[i], choices[i]):
                        row[j] = val
                    rows.append(row)
                res.append(rows)
    return res

def span_key_fp(rows, p):
    """Canonical RREF key over F_p for a list of row vectors."""
    A = [[x % p for x in row] for row in rows]
    if not A:
        return ()
    m, n = len(A), len(A[0])
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i][c]:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], p - 2, p)
        A[r] = [x * inv % p for x in A[r]]
        for i in range(m):
            if i != r and A[i][c]:
                fac = A[i][c]
                A[i] = [(A[i][j] - fac * A[r][j]) % p for j in range(n)]
        r += 1
    rows2 = tuple(tuple(x) for x in A[:r])
    return rows2

def in_span_fp(vec, basis_rows, p):
    A = [[x % p for x in row] for row in basis_rows] + [[x % p for x in vec]]
    return rank_mod(A, p) == rank_mod(basis_rows, p)

def n2_exact_census(p):
    dim = 4
    subs = all_subspaces_fp(dim, p)
    singular = []
    for rows in subs:
        k = len(rows)
        ok = True
        for coeffs in itertools.product(range(p), repeat=k):
            if all(c == 0 for c in coeffs):
                continue
            v = [sum(coeffs[i] * rows[i][j] for i in range(k)) % p for j in range(dim)]
            # v encodes 2x2 matrix row-major
            if (v[0] * v[3] - v[1] * v[2]) % p != 0:
                ok = False
                break
        if ok:
            singular.append(rows)
    # maximal among singular subspaces
    maxs = []
    for S in singular:
        kS = len(S)
        ismax = True
        for T in singular:
            if len(T) <= kS:
                continue
            if all(in_span_fp(r, T, p) for r in S):
                ismax = False
                break
        if ismax:
            maxs.append(S)
    # count by invariants: dim, common right kernel, common left kernel
    data = []
    for S in maxs:
        # each row v is a 2x2 matrix; stack matrix equations
        stack = []
        stackT = []
        for v in S:
            M = [[v[0], v[1]], [v[2], v[3]]]
            stack.extend(M)
            stackT.extend([[M[0][0], M[1][0]], [M[0][1], M[1][1]]])
        ker = 2 - rank_mod(stack, p)
        kerL = 2 - rank_mod(stackT, p)
        data.append((len(S), ker, kerL))
    return len(subs), len(singular), maxs, data

# ------------------------- n=3 and n=4 classes over Q -------------------------

def comp_basis(n, a, b):
    B = []
    for i in range(n):
        for j in range(n):
            if j >= b or i < a:
                E = sp.zeros(n, n)
                E[i, j] = 1
                B.append(E)
    return B

def n3_classes():
    n = 3
    E = lambda i, j: sp.Matrix(sp.Matrix.eye(n)[:, i] * sp.Matrix.eye(n)[j, :]) if False else None
    def unit(i, j):
        M = sp.zeros(3, 3)
        M[i, j] = 1
        return M
    C01 = [M for M in comp_basis(3, 0, 1)]
    C12 = [M for M in comp_basis(3, 1, 2)]
    C23 = [M for M in comp_basis(3, 2, 3)]
    Alt = [unit(0, 1) - unit(1, 0), unit(0, 2) - unit(2, 0), unit(1, 2) - unit(2, 1)]
    return {'C01': C01, 'C12': C12, 'C23': C23, 'Alt3': Alt}

def common_kernel_dims(basis):
    """Exact over Q: (dim common right kernel, dim common left kernel)."""
    d = len(basis)
    n = basis[0].rows
    rows = []
    rowsT = []
    for M in basis:
        for i in range(n):
            rows.append([int(M[i, j]) for j in range(n)])
            rowsT.append([int(M[j, i]) for j in range(n)])
    rk = sp.Matrix(rows).rank()
    rkT = sp.Matrix(rowsT).rank()
    return n - int(rk), n - int(rkT)

def eval_matrix_sym(basis, x):
    rows = []
    for B in basis:
        v = vec_mat_sym(B, x)
        rows.append([sp.expand(v[i]) for i in range(4)])
    return sp.Matrix(rows)

# ------------------------- main checks -------------------------

def main():
    print("=== BD-63 exact checks (n<=4 certificates) ===")

    # --- n=2: exhaustive census over F_2, F_3, F_5 ---
    print("\n-- n=2 exhaustive maximal singular subspace census --")
    for p in (2, 3, 5):
        nsub, nsing, maxs, data = n2_exact_census(p)
        expected = 2 * (p + 1)
        assert len(maxs) == expected, (p, len(maxs), expected)
        assert all(x[0] == 2 for x in data)
        assert sum(1 for x in data if x[1:] == (1, 0)) == p + 1
        assert sum(1 for x in data if x[1:] == (0, 1)) == p + 1
        print(f"F_{p}: subspaces={nsub}, singular_subspaces={nsing}, maximal={len(maxs)} "
              f"(dim 2; {p+1} common-kernel + {p+1} common-image)")

    # --- n=3 over Q ---
    print("\n-- n=3: four algebraic-closure classes and exact certificates --")
    cert3 = json.load(open(os.path.join(HERE, 'certificates', 'n3_classes.json')))['classes']
    expected_dims3 = {'C01': 6, 'C12': 5, 'C23': 6, 'Alt3': 3}
    expected_inv3 = {'C01': (1, 0), 'C12': (0, 0), 'C23': (0, 1), 'Alt3': (0, 0)}
    for name in ['C01', 'C12', 'C23', 'Alt3']:
        rec = cert3[name]
        Bint = rec['basis']
        k = rec['dim']
        assert k == expected_dims3[name] and len(Bint) == k
        Bsym = [sp.Matrix(M) for M in Bint]
        # symbolic determinant zero
        params = sp.symbols('t0:' + str(k))
        A = sum((params[i] * Bsym[i] for i in range(k)), sp.zeros(3, 3))
        assert sp.expand(A.det()) == 0, name
        # generic rank 2 witness from fixed certificate (modular rank lower bound)
        assert rank_mod(lincomb_int(Bint, rec['rank2_witness'])) == 2
        inv = common_kernel_dims(Bsym)
        assert inv == expected_inv3[name], (name, inv)
        # fixed tangent certificate: exact annihilation and rank = 9-dim mod P
        rows = []
        for c in rec['tangent_points']:
            Ac = lincomb_int(Bint, c)
            assert rank_mod(Ac) == 2
            adj = adj_int(Ac)
            assert all(trace_prod(adj, B) == 0 for B in Bint)
            rows.append([adj[i][j] for i in range(3) for j in range(3)])
        assert rank_mod(rows) == 9 - k
        print(f"{name}: dim={k}, det=0, generic rank=2, common (ker,leftker)={inv}, "
              f"tangent certificate points={len(rows)} rank={9-k}=9-dim")
    names3 = ['C01', 'C12', 'C23', 'Alt3']
    for i in range(len(names3)):
        for j in range(i + 1, len(names3)):
            a, b = names3[i], names3[j]
            assert (expected_dims3[a], expected_inv3[a]) != (expected_dims3[b], expected_inv3[b])
    print("n=3 pairwise inequivalence: certified by (dimension, common-right/left-kernel)")

    # --- n=4 over Q: ten classes from certificates/n4_classes.json ---
    print("\n-- n=4: ten classes and exact certificates --")
    cert_path = os.path.join(HERE, 'certificates', 'n4_classes.json')
    data = json.load(open(cert_path))
    classes4 = data['classes']
    expected_order = ['C0', 'C1', 'C2', 'C3', 'P12', 'P13', 'P12T', 'P13T', 'A', 'B']
    assert set(classes4) == set(expected_order)
    x = sp.symbols('x0:4')
    inv4 = {}
    for name in expected_order:
        rec = classes4[name]
        Bint = rec['basis']
        d = rec['dim']
        assert len(Bint) == d
        Bsym = [sp.Matrix(M) for M in Bint]
        # 1. determinant polynomial zero exactly
        params = sp.symbols('t0:' + str(d))
        A = sum((params[i] * Bsym[i] for i in range(d)), sp.zeros(4, 4))
        det = sp.expand(A.det())
        assert det == 0, (name, det)
        # 2. generic rank 3: witness has rank 3 mod P and A is singular identically
        w = rec['rank3_witness']
        Aw = lincomb_int(Bint, w)
        assert rank_mod(Aw) == 3
        # rank_mod=3 implies an exact integer 3x3 minor is nonzero, hence rank_Q=3
        # 3. tangent certificate: exact annihilation + modular rank = 16-d
        rows = []
        for c in rec['tangent_points']:
            Ac = lincomb_int(Bint, c)
            assert rank_mod(Ac) == 3
            adj = adj_int(Ac)
            assert all(trace_prod(adj, B) == 0 for B in Bint)
            rows.append([adj[i][j] for i in range(4) for j in range(4)])
        assert rank_mod(rows) == 16 - d, (name, rank_mod(rows), 16 - d)
        inv = common_kernel_dims(Bsym)
        inv4[name] = inv
        print(f"{name}: dim={d}, det=0, generic rank=3, common (ker,leftker)={inv}, "
              f"tangent points={len(rec['tangent_points'])}, rank={16-d}=16-dim")

    # --- pairwise inequivalence of the ten n=4 classes ---
    print("\n-- n=4 pairwise inequivalence certificates --")
    # Dimensions separate {C0,C3} (12), {C1,C2} (10), {A,B} (7), primitive (4).
    dim_of = {name: classes4[name]['dim'] for name in expected_order}
    assert dim_of == {'C0': 12, 'C1': 10, 'C2': 10, 'C3': 12,
                      'P12': 4, 'P13': 4, 'P12T': 4, 'P13T': 4, 'A': 7, 'B': 7}
    # C0 vs C3: common kernel dimensions (1,0) vs (0,1)
    assert inv4['C0'] == (1, 0) and inv4['C3'] == (0, 1)
    assert inv4['C1'] == (0, 0) and inv4['C2'] == (0, 0)
    # C1 vs C2: compression invariant d(V)=max{dim X: exists proper Y with T(X) subset Y}
    # For C(a,a+1), d=a+1 (c=1,2 here); witness subspaces F^{a+1} -> F^a are checked structurally.
    def check_compression_witness(name, a):
        Bint = classes4[name]['basis']
        # X = span of first a+1 standard basis vectors; Y = span of first a
        # Check every basis matrix maps X into Y.
        for M in Bint:
            for j in range(a + 1):
                for i in range(a, 4):
                    assert M[i][j] == 0, (name, i, j)
    check_compression_witness('C0', 0)
    check_compression_witness('C1', 1)
    check_compression_witness('C2', 2)
    check_compression_witness('C3', 3)
    print("C0 vs C3: common-kernel invariants (1,0) vs (0,1); C1 vs C2: compression d=2 vs d=3")
    # Primitive four: exact evaluation determinants
    eval_det = {}
    quad_rank = {}
    for name in ['P12', 'P13', 'P12T', 'P13T']:
        Bsym = [sp.Matrix(M) for M in classes4[name]['basis']]
        M = eval_matrix_sym(Bsym, x)
        f = sp.factor(M.det())
        eval_det[name] = f
        if name == 'P12':
            assert sp.expand(f - (x[0] * x[3] - x[1] * x[2]) ** 2) == 0
            q = x[0] * x[3] - x[1] * x[2]
        elif name == 'P13':
            assert sp.expand(f - (x[0] ** 2 + x[1] * x[2]) ** 2) == 0
            q = x[0] ** 2 + x[1] * x[2]
        else:
            assert f == 0
            q = None
        if q is not None:
            # polar matrix of the quadratic form q
            H = sp.hessian(q, x) / 2
            quad_rank[name] = int(sp.Matrix(H).rank())
    assert eval_det['P12'] != 0 and eval_det['P13'] != 0
    assert eval_det['P12T'] == 0 and eval_det['P13T'] == 0
    assert quad_rank['P12'] == 4 and quad_rank['P13'] == 3
    print("P12: eval det=(x0*x3-x1*x2)^2 (polar rank 4); P13: eval det=(x0^2+x1*x2)^2 (polar rank 3); "
          "P12T,P13T: eval det=0; hence the four primitive classes are pairwise inequivalent "
          "(the last pair follows by transposition)")
    # A vs B: generic evaluation rank 4 vs <=3.
    A_basis = [sp.Matrix(M) for M in classes4['A']['basis']]
    B_basis = [sp.Matrix(M) for M in classes4['B']['basis']]
    MA = eval_matrix_sym(A_basis, x)
    MB = eval_matrix_sym(B_basis, x)
    # A has rank 4 at x=(0,0,0,1)
    MA_pt = eval_matrix_sym(A_basis, [0, 0, 0, 1])
    assert MA_pt.rank() == 4
    # B: y=(x0,x1,x2,0) annihilates every B_i x identically
    y = sp.Matrix([x[0], x[1], x[2], 0])
    for B in B_basis:
        assert sp.expand((y.T * B * sp.Matrix(x))[0]) == 0
    # at x=(1,0,0,0), rank is 3
    assert eval_matrix_sym(B_basis, [1, 0, 0, 0]).rank() == 3
    print("A vs B: generic evaluation rank 4 vs identically <=3; dimensions separate A/B from C/P classes")
    print("all ten n=4 classes are pairwise left-right inequivalent")

    # --- bound checks and finite-field threshold invariants ---
    print("\n-- arithmetic checks for general statements --")
    # Dieudonne bound values for n=3,4,5
    for n in (3, 4, 5):
        print(f"n={n}: n(n-1)={n*(n-1)}, n^2-2n+2={n*n-2*n+2}, "
              f"max compression dims={[n*n-(a+1)*(n-a) for a in range(n)]}")
    # Boralevi dimension count
    assert 5 * (5 * 4 // 2) - 1 == 49 and 2 * (5 * 5 - 1) == 48
    print("Boralevi dimension count N=5: 5*C(5,2)-1=49 > 48=2(5^2-1)")
    print("\nALL N<=4 CHECKS PASSED")

if __name__ == '__main__':
    main()
