#!/usr/bin/env python3
"""
Exact checkers for BD-73 (Vukman's conjecture on symmetric bi-derivations).

All arithmetic is exact: integers modulo a prime for matrix algebras, and
coefficient arithmetic over F_3 for the commutative-polynomial example.
No floating point and no randomization are used.

Run from the repository root:
    python3 research/bd73-vukman-conjecture/check_bd73.py
"""

from itertools import product

# ---------------------------------------------------------------------------
# Exact linear algebra over F_p
# ---------------------------------------------------------------------------

def rref_mod(rows, n, p):
    """Return (rank, pivot_columns, rref_rows) over F_p."""
    M = [[x % p for x in row] for row in rows]
    m = len(M)
    pivots = []
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if M[i][c]:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], -1, p)
        M[r] = [(x * inv) % p for x in M[r]]
        for i in range(m):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [(M[i][j] - f * M[r][j]) % p for j in range(n)]
        pivots.append(c)
        r += 1
        if r == m:
            break
    return r, pivots, M[:r]

def nullspace_mod(rows, n, p):
    """A basis of the nullspace of rows over F_p, as lists of length n."""
    rank, pivots, R = rref_mod(rows, n, p)
    free = [c for c in range(n) if c not in set(pivots)]
    basis = []
    for f in free:
        v = [0] * n
        v[f] = 1
        for i, pc in enumerate(pivots):
            v[pc] = (-R[i][f]) % p
        basis.append(v)
    return n - rank, basis

# ---------------------------------------------------------------------------
# 2 x 2 matrices over F_p
# ---------------------------------------------------------------------------

def m2_mul(A, B, p):
    return (
        (A[0] * B[0] + A[1] * B[2]) % p,
        (A[0] * B[1] + A[1] * B[3]) % p,
        (A[2] * B[0] + A[3] * B[2]) % p,
        (A[2] * B[1] + A[3] * B[3]) % p,
    )

def m2_add(A, B, p):
    return tuple((A[i] + B[i]) % p for i in range(4))

def m2_sub(A, B, p):
    return tuple((A[i] - B[i]) % p for i in range(4))

def m2_comm(A, B, p):
    return m2_sub(m2_mul(A, B, p), m2_mul(B, A, p), p)

def m2_scalar(c, p):
    return (c % p, 0, 0, c % p)

def m2_basis():
    return [
        (1, 0, 0, 0),  # E_11
        (0, 1, 0, 0),  # E_12
        (0, 0, 1, 0),  # E_21
        (0, 0, 0, 1),  # E_22
    ]

def basis_product_index(a, b):
    """E_a E_b = E_c or 0 for row-major matrix units E_{i,j}, a=2i+j."""
    i, j = divmod(a, 2)
    k, l = divmod(b, 2)
    if j == k:
        return 2 * i + l
    return None

def build_biderivation_system(p, symmetric):
    """
    Linear system for all biadditive D: M_2(F_p) x M_2(F_p) -> M_2(F_p)
    satisfying D(xy,z)=D(x,z)y+xD(y,z) in the first variable.
    If symmetric=True, variables are restricted to D(x,y)=D(y,x);
    equations for the second-variable Leibniz law are also included.
    """
    if symmetric:
        pairs = [(a, b) for a in range(4) for b in range(a, 4)]
        pair_index = {pair: i for i, pair in enumerate(pairs)}
        n = len(pairs) * 4
        def var(a, b, r):
            k = pair_index[(a, b)] if a <= b else pair_index[(b, a)]
            return k * 4 + r
    else:
        n = 16 * 4
        def var(a, b, r):
            return ((a * 4 + b) * 4) + r

    rows = []

    def add_derivation_equations(first_variable):
        # D(e_i e_k, e_j) = D(e_i,e_j) e_k + e_i D(e_k,e_j)   (first variable)
        # D(e_i, e_k e_j) = D(e_i,e_k) e_j + e_k D(e_i,e_j)   (second variable)
        for i in range(4):
            for k in range(4):
                prod = basis_product_index(i, k)
                for j in range(4):
                    if first_variable:
                        a, b = i, k          # product in first argument, j fixed
                        fixed = j
                        arg_left = (prod, j) if prod is not None else None
                        # right summands: D(e_i,e_j)*e_k + e_i*D(e_k,e_j)
                        terms = [('left_mul', i, j, k), ('right_mul', k, j, i)]
                    else:
                        a, b = i, k          # product in second argument, fixed first j
                        fixed = j
                        arg_left = (j, prod) if prod is not None else None
                        # D(e_j,e_i)*e_k + e_i*D(e_j,e_k)
                        terms = [('left_mul', j, i, k), ('right_mul', j, k, i)]
                    # output entry (R,C)
                    for R in range(2):
                        for C in range(2):
                            r_out = 2 * R + C
                            row = [0] * n
                            if arg_left is not None:
                                row[var(arg_left[0], arg_left[1], r_out)] += 1
                            # subtract each right summand
                            for kind, x, y, z in terms:
                                if kind == 'left_mul':
                                    # (D(x,y) * e_z)[R,C]: E_z has row rz=z//2, col cz=z%2
                                    rz, cz = divmod(z, 2)
                                    if C == cz:
                                        row[var(x, y, 2 * R + rz)] -= 1
                                else:
                                    # (e_z * D(x,y))[R,C]: E_z has row rz=z//2, col cz=z%2
                                    rz, cz = divmod(z, 2)
                                    if R == rz:
                                        row[var(x, y, 2 * cz + C)] -= 1
                            rows.append(row)

    add_derivation_equations(True)
    add_derivation_equations(False)
    return n, rows

def decode_symmetric_vector(vec, p):
    """Decode a symmetric-biderivation nullspace vector into a dict on basis pairs."""
    pairs = [(a, b) for a in range(4) for b in range(a, 4)]
    D_basis = {}
    for k, (a, b) in enumerate(pairs):
        entries = tuple(vec[k * 4 + r] % p for r in range(4))
        D_basis[(a, b)] = entries
        D_basis[(b, a)] = entries
    return D_basis

def check_m2(p):
    print(f"\n=== M_2(F_{p}) ===\n")
    # General biderivations (not assumed symmetric)
    n, rows = build_biderivation_system(p, symmetric=False)
    dim_gen, basis_gen = nullspace_mod(rows, n, p)
    print(f"general biderivations: unknowns={n}, equations={len(rows)}, dimension={dim_gen}")

    # Check the universal inner biderivation D(x,y)=[x,y] lies in the space
    E = m2_basis()
    def comm_values():
        vals = []
        for a in range(4):
            for b in range(4):
                C = m2_comm(E[a], E[b], p)
                vals.extend(C)
        return vals
    cv = [x % p for x in comm_values()]
    if dim_gen == 1:
        # Normalize basis vector by its first nonzero entry and compare.
        v = [x % p for x in basis_gen[0]]
        nz = next(i for i, x in enumerate(v) if x)
        inv = pow(v[nz], -1, p)
        v = [(x * inv) % p for x in v]
        # Compare projective spans: find scalar c with v = c*cv
        c = next((v[i] * pow(cv[i], -1, p)) % p for i in range(n) if cv[i])
        v_scaled = [(c * x) % p for x in cv]
        same_span = (v_scaled == v)
        print(f"  unique general biderivation equals scalar multiple of [x,y]: {same_span}")
    else:
        print(f"  WARNING: expected general biderivation dimension 1, got {dim_gen}")

    # Symmetric biderivations
    n_s, rows_s = build_biderivation_system(p, symmetric=True)
    dim_s, basis_s = nullspace_mod(rows_s, n_s, p)
    print(f"symmetric biderivations: unknowns={n_s}, equations={len(rows_s)}, dimension={dim_s}")

    if dim_s == 1:
        D_basis = decode_symmetric_vector(basis_s[0], p)
        # compare with commutator basis values
        ok = True
        for a in range(4):
            for b in range(4):
                if D_basis[(a, b)] != m2_comm(E[a], E[b], p):
                    # allowed scalar multiple; in dim 1 over F_2 the only scalar is 1,
                    # and p is 2 here
                    ok = False
        print(f"  basis element equals D(x,y)=[x,y] on all basis pairs: {ok}")
    return dim_gen, dim_s

# ---------------------------------------------------------------------------
# Bitset linear algebra over F_2 for M_3(F_2)
# ---------------------------------------------------------------------------

def check_m3_f2():
    print("\n=== Bonus check: biderivations on M_3(F_2) ===\n")
    n = 3
    N = n * n
    d = n * n

    def prod_index(a, b):
        i, j = divmod(a, n)
        k, l = divmod(b, n)
        return n * i + l if j == k else None

    def build(symmetric):
        if symmetric:
            pairs = [(a, b) for a in range(N) for b in range(a, N)]
            pidx = {pair: i for i, pair in enumerate(pairs)}
            nunk = len(pairs) * d
            def var(a, b, r):
                k = pidx[(a, b)] if a <= b else pidx[(b, a)]
                return k * d + r
        else:
            nunk = N * N * d
            def var(a, b, r):
                return ((a * N + b) * d) + r
        rows = []
        for first in [True, False]:
            for i in range(N):
                for k in range(N):
                    prod = prod_index(i, k)
                    for j in range(N):
                        if first:
                            left = (prod, j) if prod is not None else None
                            terms = [('L', i, j, k), ('R', k, j, i)]
                        else:
                            left = (j, prod) if prod is not None else None
                            terms = [('L', j, i, k), ('R', j, k, i)]
                        for R in range(n):
                            for C in range(n):
                                r_out = R * n + C
                                mask = 0
                                if left is not None:
                                    mask ^= 1 << var(left[0], left[1], r_out)
                                for kind, x, y, z in terms:
                                    rz, cz = divmod(z, n)
                                    if kind == 'L':
                                        if C == cz:
                                            mask ^= 1 << var(x, y, R * n + rz)
                                    else:
                                        if R == rz:
                                            mask ^= 1 << var(x, y, cz * n + C)
                                rows.append(mask)
        return nunk, rows

    def rank_f2(rows):
        piv = {}
        for r in rows:
            x = r
            while x:
                p = x.bit_length() - 1
                if p in piv:
                    x ^= piv[p]
                else:
                    piv[p] = x
                    break
        return len(piv)

    E = []
    for i in range(n):
        for j in range(n):
            M = [0] * d
            M[i * n + j] = 1
            E.append(M)

    def matmul(A, B):
        C = [0] * d
        for i in range(n):
            for j in range(n):
                v = 0
                for k in range(n):
                    v ^= A[i * n + k] & B[k * n + j]
                C[i * n + j] = v
        return C

    def comm(A, B):
        P = matmul(A, B)
        Q = matmul(B, A)
        return [P[i] ^ Q[i] for i in range(d)]

    comm_vec = 0
    bit = 0
    for a in range(N):
        for b in range(N):
            val = comm(E[a], E[b])
            for r in range(d):
                if val[r]:
                    comm_vec |= 1 << (bit * d + r)
            bit += 1

    results = {}
    for symmetric in [False, True]:
        nunk, rows = build(symmetric)
        rk = rank_f2(rows)
        dim = nunk - rk
        if not symmetric:
            # comm_vec is a bitmask over ordered pairs (a,b), matching var(a,b,r)
            in_kernel = all(((row & comm_vec).bit_count() % 2) == 0 for row in rows)
        else:
            # encode D(x,y)=[x,y] directly in the unordered-pair variables
            sym_vec = 0
            pairs = [(a, b) for a in range(N) for b in range(a, N)]
            for k, (a, b) in enumerate(pairs):
                val = comm(E[a], E[b])
                for r in range(d):
                    if val[r]:
                        sym_vec |= 1 << (k * d + r)
            in_kernel = all(((row & sym_vec).bit_count() % 2) == 0 for row in rows)
        results[symmetric] = (dim, in_kernel)
        label = "symmetric" if symmetric else "general"
        print(f"{label} biderivations: unknowns={nunk}, equations={len(rows)}, dimension={dim}")
        print(f"  D(x,y)=[x,y] is in the solution space: {in_kernel}")
    ok = (results[False] == (1, True) and results[True] == (1, True))
    print(f"M_3(F_2) agrees with the theorem (dim 1 general, dim 1 symmetric): {ok}")
    return ok

# ---------------------------------------------------------------------------
# Exhaustive check on M_2(F_2): the characteristic-2 counterexample
# ---------------------------------------------------------------------------

def check_char2_counterexample():
    print("\n=== Characteristic-2 counterexample on M_2(F_2) ===\n")
    elems = [tuple(t) for t in product(range(2), repeat=4)]

    def D(x, y):
        return m2_comm(x, y, 2)

    sym_ok = all(D(x, y) == D(y, x) for x in elems for y in elems)
    print(f"symmetry: D(x,y)=D(y,x) for all {len(elems)**2} pairs: {sym_ok}")

    leib1 = all(
        D(m2_mul(x, y, 2), z) == m2_add(m2_mul(D(x, z), y, 2), m2_mul(x, D(y, z), 2), 2)
        for x in elems for y in elems for z in elems
    )
    leib2 = all(
        D(x, m2_mul(y, z, 2)) == m2_add(m2_mul(D(x, y), z, 2), m2_mul(y, D(x, z), 2), 2)
        for x in elems for y in elems for z in elems
    )
    print(f"Leibniz law in first argument on all {len(elems)**3} triples: {leib1}")
    print(f"Leibniz law in second argument on all {len(elems)**3} triples: {leib2}")

    traces = {D(x, x) for x in elems}
    print(f"trace image f(x)=D(x,x) over all 16 elements: {sorted(traces)}")
    f = lambda x: D(x, x)
    fn_zero = True
    def fn(x, n):
        # Vukman's indexing: f_1=f, f_{k+1}=[f_k,x].
        val = f(x)
        for _ in range(n - 1):
            val = m2_comm(val, x, 2)
        return val
    for n in range(1, 7):
        if any(fn(x, n) != (0, 0, 0, 0) for x in elems):
            fn_zero = False
    print(f"f_n(x)=0 for n=1,...,6 and all x (hence central): {fn_zero}")

    center = [m for m in elems if all(m2_comm(m, x, 2) == (0, 0, 0, 0) for x in elems)]
    print(f"center Z(M_2(F_2)) = {center} (size {len(center)})")

    e11, e12 = (1, 0, 0, 0), (0, 1, 0, 0)
    print(f"D(E_11,E_12) = {D(e11, e12)} (nonzero: {D(e11,e12) != (0,0,0,0)})")

    lemma_ok = all(
        m2_mul(D(x, y), m2_comm(u, v, 2), 2) == m2_mul(m2_comm(x, y, 2), D(u, v), 2)
        for x in elems for y in elems for u in elems for v in elems
    )
    print(f"Lemma 3.1 identity D(x,y)[u,v]=[x,y]D(u,v) on all 16^4=65536 quadruples: {lemma_ok}")
    return sym_ok and leib1 and leib2 and fn_zero

# ---------------------------------------------------------------------------
# Exhaustive check on the commutative prime ring F_3[x]
# ---------------------------------------------------------------------------

def check_commutative_example():
    print("\n=== Commutative prime ring example: F_3[x], degree <= 2 ===\n")
    p = 3
    N = 5  # store coefficients of 1,x,x^2,x^3,x^4
    def padd(a, b):
        return tuple((a[i] + b[i]) % p for i in range(N))
    def psub(a, b):
        return tuple((a[i] - b[i]) % p for i in range(N))
    def pmul(a, b):
        out = [0] * N
        for i in range(N):
            if a[i]:
                for j in range(N - i):
                    if b[j]:
                        out[i + j] = (out[i + j] + a[i] * b[j]) % p
        return tuple(out)
    def pder(a):
        out = [0] * N
        for i in range(1, N):
            out[i - 1] = (i * a[i]) % p
        return tuple(out)
    def pconst(c):
        return (c % p,) + (0,) * (N - 1)

    zero = pconst(0)
    elems = [padd(pconst(c0), padd(tuple([0, c1, 0, 0, 0]), tuple([0, 0, c2, 0, 0])))
             for c0 in range(p) for c1 in range(p) for c2 in range(p)]

    def D(f, g):
        return pmul(pder(f), pder(g))

    sym_ok = all(D(f, g) == D(g, f) for f in elems for g in elems)
    print(f"symmetry on all {len(elems)**2} pairs: {sym_ok}")

    leib1 = all(
        D(pmul(f, g), h) == padd(pmul(D(f, h), g), pmul(f, D(g, h)))
        for f in elems for g in elems for h in elems
    )
    leib2 = all(
        D(f, pmul(g, h)) == padd(pmul(D(f, g), h), pmul(g, D(f, h)))
        for f in elems for g in elems for h in elems
    )
    print(f"Leibniz law in first argument on all 27^3=19683 triples: {leib1}")
    print(f"Leibniz law in second argument on all 27^3=19683 triples: {leib2}")

    x = (0, 1, 0, 0, 0)
    print(f"D(x,x) = {D(x, x)} (nonzero: {D(x,x) != zero})")
    f = lambda g: D(g, g)
    central = all(psub(pmul(f(g), h), pmul(h, f(g))) == zero
                  for g in elems for h in elems)
    print(f"f_1(x) = D(x,x) commutes with every check element (ring is commutative): {central}")
    def fn(g, n):
        val = f(g)
        for _ in range(n - 1):
            val = psub(pmul(val, g), pmul(g, val))
        return val
    fn_zero_after = all(fn(g, 2) == zero for g in elems)
    print(f"f_n(x)=0 for all n>=2 and all 27 elements: {fn_zero_after}")
    print("F_3[x] is a commutative domain, hence a prime ring; D(f,g)=f'g' is nonzero.")
    return sym_ok and leib1 and leib2 and central and fn_zero_after

# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    print("==============================================================================")
    print("BD-73 Vukman conjecture: exact checkers")
    print("==============================================================================")
    all_ok = True
    dims = {}
    for p in [2, 3, 5, 7]:
        dim_gen, dim_sym = check_m2(p)
        dims[p] = (dim_gen, dim_sym)
    expected = {2: (1, 1), 3: (1, 0), 5: (1, 0), 7: (1, 0)}
    dims_ok = all(dims[p] == expected[p] for p in expected)
    print(f"\nDimension summary (general, symmetric) on M_2(F_p): {dims}")
    print(f"Matches theorem/expectation {expected}: {dims_ok}")
    all_ok = all_ok and dims_ok

    m3_ok = check_m3_f2()
    all_ok = all_ok and m3_ok

    char2_ok = check_char2_counterexample()
    all_ok = all_ok and char2_ok

    comm_ok = check_commutative_example()
    all_ok = all_ok and comm_ok

    print("\n==============================================================================")
    print("ALL BD-73 EXACT CHECKS PASSED" if all_ok else "SOME BD-73 CHECK FAILED")
    print("==============================================================================")
    if not all_ok:
        raise SystemExit(1)

if __name__ == "__main__":
    main()
