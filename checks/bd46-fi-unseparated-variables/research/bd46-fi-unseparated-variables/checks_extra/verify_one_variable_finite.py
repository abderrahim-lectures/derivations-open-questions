#!/usr/bin/env python3
# Deterministic exact verifier for m3 results. No randomness, no floating point.
from itertools import product

# ---------- modular linear algebra over prime fields ----------
def solve_mod(rows, p):
    """Homogeneous system rows*x=0 over F_p. Returns (rank, nullspace_basis)."""
    if not rows:
        return 0, []
    A = [list(r) for r in rows]
    m, n = len(A), len(A[0])
    piv = []
    r = 0
    for c in range(n):
        pr = None
        for i in range(r, m):
            if A[i][c] % p:
                pr = i; break
        if pr is None:
            continue
        A[r], A[pr] = A[pr], A[r]
        inv = pow(A[r][c], -1, p)
        A[r] = [(v*inv) % p for v in A[r]]
        for i in range(m):
            if i != r and A[i][c] % p:
                fac = A[i][c] % p
                A[i] = [(A[i][j] - fac*A[r][j]) % p for j in range(n)]
        piv.append(c); r += 1
        if r == m:
            break
    free = [c for c in range(n) if c not in piv]
    bas = []
    for fc in free:
        v = [0]*n; v[fc] = 1
        for i, c in enumerate(piv):
            v[c] = (-A[i][fc]) % p
        bas.append(v)
    return r, bas

def rank_mod(rows, p):
    if not rows: return 0
    A = [list(r) for r in rows]
    m, n = len(A), len(A[0])
    r = 0
    for c in range(n):
        pr = None
        for i in range(r, m):
            if A[i][c] % p:
                pr = i; break
        if pr is None: continue
        A[r], A[pr] = A[pr], A[r]
        inv = pow(A[r][c], -1, p)
        A[r] = [(v*inv) % p for v in A[r]]
        for i in range(m):
            if i != r and A[i][c] % p:
                fac = A[i][c] % p
                A[i] = [(A[i][j] - fac*A[r][j]) % p for j in range(n)]
        r += 1
    return r

# ---------- small associative algebras ----------
def matrix_ring_prime(n, p):
    d = n*n
    def mul(A, B):
        C = [0]*d
        for i in range(n):
            for k in range(n):
                aik = A[i*n+k]
                if aik:
                    for j in range(n):
                        C[i*n+j] = (C[i*n+j] + aik*B[k*n+j]) % p
        return tuple(C)
    basis = [tuple(1 if j == k else 0 for j in range(d)) for k in range(d)]
    elems = list(product(range(p), repeat=d))
    return d, mul, basis, elems

def triangular_ring(n, p):
    pairs = [(i, j) for i in range(n) for j in range(i, n)]
    d = len(pairs); idx = {q:k for k,q in enumerate(pairs)}
    def mul(A, B):
        C = [0]*d
        for a_i, (i,j) in enumerate(pairs):
            ai = A[a_i]
            if not ai: continue
            for b_k, (r,s) in enumerate(pairs):
                bk = B[b_k]
                if bk and j == r:
                    pos = idx[(i,s)]
                    C[pos] = (C[pos] + ai*bk) % p
        return tuple(C)
    basis = [tuple(1 if j == k else 0 for j in range(d)) for k in range(d)]
    elems = list(product(range(p), repeat=d))
    return d, mul, basis, elems

# ---------- [f(x),x^2]=0: dense modular solver ----------
def comm_x2_prime(d, mul, basis, elems, p):
    N = d*d
    rows = []
    for x in elems:
        x2 = mul(x, x)
        eq = [[0]*N for _ in range(d)]
        for i, xi in enumerate(x):
            if xi == 0: continue
            for j, y in enumerate(basis):
                yx2 = mul(y, x2); x2y = mul(x2, y)
                comm = [(yx2[r] - x2y[r]) % p for r in range(d)]
                for r in range(d):
                    eq[r][i*d+j] = (eq[r][i*d+j] + xi*comm[r]) % p
        for row in eq:
            if any(row): rows.append(row)
    rank, bas = solve_mod(rows, p)
    return rank, len(bas), bas

def standard_x2_prime(n, d, p, diag=None):
    """Standard subspace f(x)=lambda x+mu(x)I, vectors in Hom space. Returns its rank."""
    vecs = []
    # lambda*x
    v = [0]*(d*d)
    for k in range(d): v[k*d+k] = 1 % p
    vecs.append(v)
    # mu basis: image of e_k = I
    if diag is None:
        diag = [i*n+i for i in range(n)]
    for k in range(d):
        v = [0]*(d*d)
        for pos in diag: v[k*d+pos] = 1 % p
        vecs.append(v)
    return rank_mod(vecs, p)

# ---------- GF(2^m) and matrices over it ----------
def make_gf2m(m, poly):
    q = 1 << m
    def fmul(a, b):
        res = 0
        while b:
            if b & 1: res ^= a
            b >>= 1
            a <<= 1
            if a & q:
                a ^= (q | poly)
        return res
    assert all(any(fmul(a,b)==1 for b in range(1,q)) for a in range(1,q))
    return q, fmul

def matrix_ring_gf2m(k, m, poly):
    q, fmul = make_gf2m(m, poly)
    d = k*k
    def mul(A, B):
        C = [0]*d
        for i in range(k):
            for l in range(k):
                ail = A[i*k+l]
                if ail:
                    for j in range(k):
                        C[i*k+j] ^= fmul(ail, B[l*k+j])
        return tuple(C)
    basis = []
    for pos in range(d):
        for r in range(m):
            v = [0]*d; v[pos] = 1 << r
            basis.append(tuple(v))
    D = len(basis)
    elems = list(product(range(q), repeat=d))
    return q, fmul, d, D, mul, basis, elems

def gf_coords(vals, m):
    bits = []
    for val in vals:
        for r in range(m): bits.append((val >> r) & 1)
    return bits

def gf_from_coords(coords, m):
    vals = []
    for i in range(0, len(coords), m):
        v = 0
        for r in range(m): v |= (coords[i+r] & 1) << r
        vals.append(v)
    return tuple(vals)

def nullspace_bitset(rows, N):
    piv = {}
    for row in rows:
        x = row
        while x:
            p = x.bit_length() - 1
            if p in piv: x ^= piv[p]
            else: piv[p] = x; break
    free = [i for i in range(N) if i not in piv]
    bas = []
    for f in free:
        mask = 1 << f
        for p in sorted(piv):
            row = piv[p]
            if ((row & ~(1 << p)) & mask).bit_count() & 1:
                mask |= 1 << p
        assert all((row & mask).bit_count() % 2 == 0 for row in piv.values())
        bas.append(mask)
    return len(piv), bas

def comm_x2_gf2m(k, m, poly):
    q, fmul, d, D, mul, basis, elems = matrix_ring_gf2m(k, m, poly)
    N = D*D; rows = []
    for x in elems:
        x2 = mul(x, x)
        xcoords = []
        for pos in range(d):
            val = x[pos]
            for r in range(m): xcoords.append((val >> r) & 1)
        eq = [0]*D
        for i, xi in enumerate(xcoords):
            if not xi: continue
            for j, y in enumerate(basis):
                comm = tuple(mul(y,x2)[t] ^ mul(x2,y)[t] for t in range(d))
                cbits = gf_coords(comm, m)
                var = i*D + j
                for outbit, bit in enumerate(cbits):
                    if bit: eq[outbit] |= 1 << var
        for row in eq:
            if row: rows.append(row)
    rank, bas = nullspace_bitset(rows, N)
    return q, fmul, d, D, mul, basis, elems, rank, bas

def standard_x2_gf2m(k, m, fmul, D):
    vecs = []
    # lambda in F_(2^m): x -> lambda x
    for s in range(m):
        mask = 0
        for pos in range(k*k):
            for r in range(m):
                in_idx = pos*m + r
                y = fmul(1 << s, 1 << r)
                for t in range(m):
                    if (y >> t) & 1:
                        out_idx = pos*m + t
                        mask |= 1 << (in_idx*D + out_idx)
        vecs.append(mask)
    # F2-linear mu: matrix -> F_q, multiplied by I
    for i in range(D):
        for s in range(m):
            mask = 0
            # diagonal positions pos=(r,r)
            for rr in range(k):
                pos = rr*k + rr
                out_idx = pos*m + s
                mask |= 1 << (i*D + out_idx)
            vecs.append(mask)
    # rank over F2 of bitset vectors
    piv = {}
    for x in vecs:
        while x:
            p = x.bit_length()-1
            if p in piv: x ^= piv[p]
            else: piv[p] = x; break
    return len(piv)

# ---------- enumeration for f(x)^2=x^2 ----------
def eval_linear_mod(v, d, x, p):
    out = [0]*d
    for i, xi in enumerate(x):
        if xi:
            for j in range(d): out[j] = (out[j] + xi*v[i*d+j]) % p
    return tuple(out)

def filter_square_prime(d, mul, basis, elems, p, null_bas):
    dim = len(null_bas)
    sols = []
    for coeffs in product(range(p), repeat=dim):
        v = [0]*(d*d)
        for c, bv in zip(coeffs, null_bas):
            if c:
                for j in range(d*d): v[j] = (v[j] + c*bv[j]) % p
        ok = True
        for x in elems:
            fx = eval_linear_mod(v, d, x, p)
            if mul(fx, fx) != mul(x, x):
                ok = False; break
        if ok: sols.append(v)
    return sols

def eval_mask_gf2m(vec, D, m, x):
    out = 0; idx = 0
    for val in x:
        for r in range(m):
            if (val >> r) & 1:
                out ^= (vec >> (idx*D)) & ((1 << D) - 1)
            idx += 1
    return gf_from_coords([(out >> j) & 1 for j in range(D)], m)

def filter_square_gf2m(m, D, mul, elems, bas, basis):
    null = len(bas)
    # early checks: basis ring elements plus identity and first elems
    early = []
    for b in basis:
        early.append(b)
    # identity in M_2(F_q): positions 0 and 3 hold 1
    ident = [0]*len(basis[0]); ident[0] = 1; ident[3] = 1
    early.append(tuple(ident))
    early += elems[:8]
    sols = []
    for comb in range(1 << null):
        vec = 0; c = comb; i = 0
        while c:
            if c & 1: vec ^= bas[i]
            c >>= 1; i += 1
        ok = True
        for x in early:
            fx = eval_mask_gf2m(vec, D, m, x)
            if mul(fx, fx) != mul(x, x): ok = False; break
        if ok:
            for x in elems:
                fx = eval_mask_gf2m(vec, D, m, x)
                if mul(fx, fx) != mul(x, x): ok = False; break
        if ok: sols.append(vec)
    return sols

# ---------- f(x)x = xg(x) pair system and parameter family ----------
def pair_solution_dim(d, mul, basis, elems, p):
    N = 2*d*d; rows = []
    for x in elems:
        eq = [[0]*N for _ in range(d)]
        for i, xi in enumerate(x):
            if xi == 0: continue
            for j, y in enumerate(basis):
                yx = mul(y, x)
                for r in range(d):
                    eq[r][i*d+j] = (eq[r][i*d+j] + xi*yx[r]) % p
                xy = mul(x, y)
                for r in range(d):
                    eq[r][d*d + i*d+j] = (eq[r][d*d + i*d+j] - xi*xy[r]) % p
        for row in eq:
            if any(row): rows.append(row)
    rank, bas = solve_mod(rows, p)
    return len(bas)

def pair_family_rank(n, d, mul, basis, p, identity_indices):
    """Rank of the span f=h+xa, g=h+ax, h=lambda x+mu(x)I."""
    vecs = []
    # lambda
    v = [0]*(2*d*d)
    for k in range(d):
        v[k*d+k] = (v[k*d+k]+1) % p
        v[d*d+k*d+k] = (v[d*d+k*d+k]+1) % p
    vecs.append(v)
    # mu functional
    for k in range(d):
        v = [0]*(2*d*d)
        for pos in identity_indices:
            v[k*d+pos] = (v[k*d+pos]+1) % p
            v[d*d+k*d+pos] = (v[d*d+k*d+pos]+1) % p
        vecs.append(v)
    # a in R
    for l in range(d):
        v = [0]*(2*d*d); a = basis[l]
        for k in range(d):
            left = mul(basis[k], a); right = mul(a, basis[k])
            for j in range(d):
                v[k*d+j] = (v[k*d+j]+left[j]) % p
                v[d*d+k*d+j] = (v[d*d+k*d+j]+right[j]) % p
        vecs.append(v)
    return rank_mod(vecs, p)

# ---------- explicit checks ----------
def t2_f2_extra_check():
    p = 2
    d, mul, basis, elems = triangular_ring(2, p)
    # basis order: (0,0),(0,1),(1,1) => E11,E12,E22
    images = [(0,0,0), (1,1,0), (0,0,0)]  # f(E11)=0, f(E12)=E11+E12, f(E22)=0
    v = []
    for im in images: v.extend(im)
    assert all(mul(eval_linear_mod(v,d,x,p), mul(x,x)) == mul(mul(x,x), eval_linear_mod(v,d,x,p)) for x in elems)
    E12 = basis[1]
    fE12 = (1,1,0)
    assert mul(fE12,E12) != mul(E12,fE12)
    return len(elems)

def fxg_example_check(n=2):
    out = []
    for p in [2, 3, 5]:
        d, mul, basis, elems = matrix_ring_prime(n, p)
        def fmap(X):
            # X=[[a,b],[c,d]], returns b E12
            return (0, X[1], 0, 0)
        def gmap(X):
            # returns -d E11 + c E21
            return ((-X[3]) % p, 0, X[2], 0)
        zero = (0,0,0,0)
        for X in elems:
            assert mul(mul(fmap(X), X), gmap(X)) == zero
        assert fmap(basis[1]) != zero and gmap(basis[2]) != zero
        out.append(p)
    return out


# ---------- run all ----------
def main():
    print("=== 1. [f(x),x^2]=0 on prime matrix rings ===")
    prime_cases = [(2,2),(2,3),(3,2)]
    for n, p in prime_cases:
        d, mul, basis, elems = matrix_ring_prime(n, p)
        rank, null, bas = comm_x2_prime(d, mul, basis, elems, p)
        std = standard_x2_prime(n, d, p)
        print(f"M_{n}(F_{p}): Hom dim {d*d}, constraint rank {rank}, solution dim {null}, standard dim {std}, equal={null==std}")

    for m, poly in [(1,0b1),(2,0b11),(3,0b011)]:
        q, fmul, d, D, mul, basis, elems, rank, bas = comm_x2_gf2m(2, m, poly)
        std = standard_x2_gf2m(2, m, fmul, D)
        print(f"M_2(F_{q}) [as F2-space]: Hom dim {D*D}, rank {rank}, solution dim {len(bas)}, standard dim {std}, equal={len(bas)==std}")

    for n, p in [(2,2),(2,3),(3,2),(3,3)]:
        d, mul, basis, elems = triangular_ring(n, p)
        rank, null, bas = comm_x2_prime(d, mul, basis, elems, p)
        pairs = [(i,j) for i in range(n) for j in range(i,n)]
        diag = [k for k,(i,j) in enumerate(pairs) if i == j]
        std = standard_x2_prime(n, d, p, diag)
        print(f"T_{n}(F_{p}): Hom dim {d*d}, rank {rank}, solution dim {null}, standard dim {std}, extra={null-std}")

    print("\n=== 2. f(x)^2=x^2 exact solution counts ===")
    for n, p in [(2,2),(2,3),(3,2),(3,3)]:
        d, mul, basis, elems = matrix_ring_prime(n, p)
        rank, null, bas = comm_x2_prime(d, mul, basis, elems, p)
        sols = filter_square_prime(d, mul, basis, elems, p, bas)
        print(f"M_{n}(F_{p}): {len(sols)} solution(s) among {p**null} maps satisfying [f(x),x^2]=0 (all additive maps space size {p**(d*d)})")
    # M2(F4)
    q, fmul, d, D, mul, basis, elems, rank, bas = comm_x2_gf2m(2,2,0b11)
    sols = filter_square_gf2m(2, D, mul, elems, bas, basis)
    print(f"M_2(F_4): {len(sols)} solution(s) among {2**len(bas)} additive maps satisfying [f(x),x^2]=0")
    for n, p in [(2,2),(2,3),(3,2),(3,3)]:
        d, mul, basis, elems = triangular_ring(n, p)
        rank, null, bas = comm_x2_prime(d, mul, basis, elems, p)
        sols = filter_square_prime(d, mul, basis, elems, p, bas)
        print(f"T_{n}(F_{p}): {len(sols)} solution(s) among {p**null} maps satisfying [f(x),x^2]=0")

    print("\n=== 3. f(x)x = xg(x): pair solution dimension vs parameter family ===")
    for n, p in [(2,2),(2,3),(3,2)]:
        d, mul, basis, elems = matrix_ring_prime(n, p)
        sol = pair_solution_dim(d, mul, basis, elems, p)
        diag = [i*n+i for i in range(n)]
        fam = pair_family_rank(n, d, mul, basis, p, diag)
        print(f"M_{n}(F_{p}): solution dim {sol}, family rank {fam}, equal={sol==fam}")
    for n, p in [(2,2),(2,3),(3,2),(3,3)]:
        d, mul, basis, elems = triangular_ring(n, p)
        sol = pair_solution_dim(d, mul, basis, elems, p)
        pairs = [(i,j) for i in range(n) for j in range(i,n)]
        diag = [k for k,(i,j) in enumerate(pairs) if i==j]
        fam = pair_family_rank(n, d, mul, basis, p, diag)
        print(f"T_{n}(F_{p}): solution dim {sol}, family rank {fam}, equal={sol==fam}")

    print("\n=== 4. Explicit certificates/counterexamples ===")
    cnt = t2_f2_extra_check()
    print(f"T_2(F_2) nonstandard char-2 map verified on all {cnt} ring elements; [f(E12),E12]=E12 != 0")
    ps = fxg_example_check()
    print(f"f(X)Xg(X)=0 explicit nonzero pair on M_2(F_p) verified for p in {ps}")

if __name__ == '__main__':
    main()
