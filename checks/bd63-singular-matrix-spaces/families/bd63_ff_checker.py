#!/usr/bin/env python3
"""
Exact checker for BD-63 finite-field non-geometric maximal singular subspaces.
All arithmetic is exact over F_2, F_3 (base field) and F_4, F_9 (extension witnesses).
No floating point, no randomness.

Run:  python3 bd63_ff_checker.py
"""
import hashlib, time

# ---------------------------------------------------------------
# Generic F_p matrix helpers (tuples, row-major, entries mod p)
# ---------------------------------------------------------------
def inv_mod(a, p):
    a %= p
    for x in range(1, p):
        if (a * x) % p == 1:
            return x
    raise ValueError("not invertible")

def det_mod(A, n, p):
    M = [list(A[i*n:(i+1)*n]) for i in range(n)]
    det = 1
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] % p:
                piv = r
                break
        if piv is None:
            return 0
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            det = (-det) % p
        pv = M[col][col] % p
        det = (det * pv) % p
        inv = inv_mod(pv, p)
        rowc = M[col]
        for c in range(col, n):
            rowc[c] = (rowc[c] * inv) % p
        for r in range(col+1, n):
            f = M[r][col] % p
            if f:
                rowr = M[r]
                for c in range(col, n):
                    rowr[c] = (rowr[c] - f * rowc[c]) % p
    return det % p

def rank_vecs(vecs, N, p):
    """Row-reduced basis and pivot list of vectors of length N over F_p."""
    basis = []
    pivots = []
    for vec in vecs:
        v = [x % p for x in vec]
        for b, pv in zip(basis, pivots):
            if v[pv]:
                f = v[pv]
                v = [(a - f*bb) % p for a, bb in zip(v, b)]
        pv = None
        for j in range(N):
            if v[j] % p:
                pv = j
                break
        if pv is None:
            continue
        inv = inv_mod(v[pv], p)
        v = [(a * inv) % p for a in v]
        nb = []
        npv = []
        for b, q in zip(basis, pivots):
            if b[pv]:
                f = b[pv]
                b = [(a - f*vv) % p for a, vv in zip(b, v)]
            nb.append(b)
            npv.append(q)
        nb.append(v)
        npv.append(pv)
        order = sorted(range(len(npv)), key=lambda i: npv[i])
        basis = [nb[i] for i in order]
        pivots = [npv[i] for i in order]
    return basis, pivots

def in_span(v, basis, pivots, p):
    x = list(v)
    for b, pv in zip(basis, pivots):
        if x[pv]:
            f = x[pv]
            x = [(a - f*bb) % p for a, bb in zip(x, b)]
    return all(a % p == 0 for a in x)

def complement_basis_generic(basis_vectors, N, p):
    cur, piv = rank_vecs(basis_vectors, N, p)
    comp = []
    for e in range(N):
        unit = [0]*N
        unit[e] = 1 % p
        if not in_span(unit, cur, piv, p):
            cur, piv = rank_vecs(cur + [unit], N, p)
            comp.append(tuple(unit))
    return comp

def span_vectors(basis, p):
    N = len(basis[0]) if basis else 0
    vals = [tuple([0]*N)]
    for b in basis:
        new = []
        for v in vals:
            for c in range(p):
                new.append(tuple((x + c*y) % p for x, y in zip(v, b)))
        vals = new
    return vals

# ---------------------------------------------------------------
# Fast F_2 bit-matrix layer (n*n bit integer, bit i*n+j)
# ---------------------------------------------------------------
def det_nonzero_f2(m, n):
    rows = [(m >> (i*n)) & ((1 << n) - 1) for i in range(n)]
    r = 0
    for col in range(n):
        piv = None
        for i in range(r, n):
            if (rows[i] >> col) & 1:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        for i in range(n):
            if i != r and ((rows[i] >> col) & 1):
                rows[i] ^= rows[r]
        r += 1
        if r == n:
            break
    return r == n

def rank_bits(vecs):
    basis = []
    for v in vecs:
        x = v
        for b in basis:
            p = (b & -b).bit_length() - 1
            if (x >> p) & 1:
                x ^= b
        if x:
            p = (x & -x).bit_length() - 1
            basis = [b ^ x if ((b >> p) & 1) else b for b in basis]
            basis.append(x)
            basis.sort(key=lambda z: (z & -z).bit_length())
    return basis

def span_bits(basis):
    vals = [0]
    for b in basis:
        vals += [v ^ b for v in vals]
    return vals

def complement_bits(basis, N):
    cur = list(basis)
    comp = []
    for e in range(N):
        v = 1 << e
        if len(rank_bits(cur + [v])) > len(cur):
            comp.append(v)
            cur.append(v)
    return comp

def verify_f2(basis, n, name):
    N = n*n
    # independence + dimension
    assert len(rank_bits(basis)) == len(basis), f"{name}: basis not independent"
    W = span_bits(basis)
    Wset = set(W)
    assert len(W) == 2**len(basis), f"{name}: span size mismatch"
    bad = None
    for A in W:
        if det_nonzero_f2(A, n):
            bad = A
            break
    assert bad is None, f"{name}: non-singular element {bad} in W"
    comp = complement_bits(basis, N)
    assert len(comp) == N - len(basis), f"{name}: complement dimension mismatch"
    reps = span_bits(comp) if comp else [0]
    det_tests = 0
    h = hashlib.sha256()
    cosets = 0
    for A in reps:
        if A in Wset:
            continue
        cosets += 1
        found = None
        for w in W:
            det_tests += 1
            if det_nonzero_f2(A ^ w, n):
                found = w
                break
        assert found is not None, f"{name}: coset {A} has no invertible representative; not maximal"
        h.update(A.to_bytes(4, 'little'))
        h.update(found.to_bytes(4, 'little'))
    print(f"[{name}] F_2 n={n}: dim={len(basis)} |W|={len(W)} "
          f"nonzero_cosets={cosets} det_tests={det_tests} witness_digest={h.hexdigest()}")
    return {'dim': len(basis), 'W_size': len(W), 'cosets': cosets,
            'det_tests': det_tests, 'witness_digest': h.hexdigest()}

def verify_f3(basis, n, name):
    N = n*n
    p = 3
    rb, piv = rank_vecs(basis, N, p)
    assert len(rb) == len(basis), f"{name}: basis not independent"
    W = span_vectors(basis, p)
    Wset = set(W)
    assert len(W) == 3**len(basis), f"{name}: span size mismatch"
    for A in W:
        assert det_mod(A, n, p) == 0, f"{name}: non-singular element in W: {A}"
    comp = complement_basis_generic(basis, N, p)
    assert len(comp) == N - len(basis)
    reps = span_vectors(comp, p) if comp else [tuple([0]*N)]
    det_tests = 0
    h = hashlib.sha256()
    cosets = 0
    for A in reps:
        if A in Wset:
            continue
        cosets += 1
        found = None
        for w in W:
            det_tests += 1
            M = tuple((a + b) % p for a, b in zip(A, w))
            if det_mod(M, n, p) != 0:
                found = w
                break
        assert found is not None, f"{name}: coset has no invertible representative; not maximal"
        h.update(bytes(A))
        h.update(bytes(found))
    print(f"[{name}] F_3 n={n}: dim={len(basis)} |W|={len(W)} "
          f"nonzero_cosets={cosets} det_tests={det_tests} witness_digest={h.hexdigest()}")
    return {'dim': len(basis), 'W_size': len(W), 'cosets': cosets,
            'det_tests': det_tests, 'witness_digest': h.hexdigest()}

# ---------------------------------------------------------------
# Extension field witnesses proving det is not identically zero
# ---------------------------------------------------------------
class ExtField:
    """F_{q^2}: q=2 with t^2+t+1=0; q=3 with t^2+1=0.
    Elements are pairs (a,b) = a + b*t over F_q."""
    def __init__(self, q):
        self.q = q
    def add(self, x, y):
        return ((x[0]+y[0]) % self.q, (x[1]+y[1]) % self.q)
    def mul(self, x, y):
        a,b = x; c,d = y; q = self.q
        if q == 2:
            # t^2 = t + 1
            return ((a*c + b*d) % 2, (a*d + b*c + b*d) % 2)
        else:
            # t^2 = -1 = 2
            return ((a*c - b*d) % 3, (a*d + b*c) % 3)
    def pow(self, x, e):
        r = (1 % self.q, 0)
        for _ in range(e):
            r = self.mul(r, x)
        return r
    def is_zero(self, x):
        return x[0] % self.q == 0 and x[1] % self.q == 0
    def det(self, M, n):
        # M entries are pairs; Gaussian elimination over F_{q^2}
        q = self.q
        def inv(x):
            # brute force q^2 small
            for a in range(q):
                for b in range(q):
                    if self.mul(x, (a,b)) == (1 % q, 0):
                        return (a,b)
            raise ValueError("no inverse")
        A = [list(row) for row in M]
        det = (1 % q, 0)
        for col in range(n):
            piv = None
            for r in range(col, n):
                if not self.is_zero(A[r][col]):
                    piv = r; break
            if piv is None:
                return (0, 0)
            if piv != col:
                A[col], A[piv] = A[piv], A[col]
                det = ((-det[0]) % q, (-det[1]) % q)
            pv = A[col][col]
            det = self.mul(det, pv)
            invp = inv(pv)
            rowc = A[col]
            for c in range(col, n):
                rowc[c] = self.mul(rowc[c], invp)
            for r in range(col+1, n):
                f = A[r][col]
                if not self.is_zero(f):
                    rowr = A[r]
                    for c in range(col, n):
                        rowr[c] = self.add(rowr[c], ((-self.mul(f, rowc[c])[0]) % q,
                                                     (-self.mul(f, rowc[c])[1]) % q))
        return det

def ext_eye(n, q):
    z = (0, 0); o = (1 % q, 0)
    M = [[z for _ in range(n)] for _ in range(n)]
    for i in range(n):
        M[i][i] = o
    return M

def ext_mul_scalar(M, c, E):
    return [[E.mul(x, c) for x in row] for row in M]

def ext_add(A, B, E):
    return [[E.add(x, y) for x, y in zip(ra, rb)] for ra, rb in zip(A, B)]

def matrix_to_tuple(M, n, q):
    return tuple(M[i][j] % q for i in range(n) for j in range(n))

# ---------------------------------------------------------------
# Explicit bases
# ---------------------------------------------------------------
def bits_to_matrix(m, n):
    return [[(m >> (i*n + j)) & 1 for j in range(n)] for i in range(n)]

def basis_f2_W3():
    # n=3, diag (x, x+y, y), strict upper
    n = 3
    def b(i, j): return 1 << (i*n + j)
    return n, [b(0,0) ^ b(1,1), b(1,1) ^ b(2,2), b(0,1), b(0,2), b(1,2)]

def basis_f2_W4():
    # n=4, diag (x, x+y, y, z), strict upper
    n = 4
    def b(i, j): return 1 << (i*n + j)
    return n, [b(0,0) ^ b(1,1), b(1,1) ^ b(2,2), b(3,3),
               b(0,1), b(0,2), b(0,3), b(1,2), b(1,3), b(2,3)]

def basis_f2_W5():
    # n=5, block upper [[W3, *],[0, M2]]
    n = 5
    def b(i, j): return 1 << (i*n + j)
    bs = [
        # top-left W3
        b(0,0) ^ b(1,1), b(1,1) ^ b(2,2), b(0,1), b(0,2), b(1,2),
        # cross B (3x2)
        b(0,3), b(0,4), b(1,3), b(1,4), b(2,3), b(2,4),
        # bottom M2
        b(3,3), b(3,4), b(4,3), b(4,4),
    ]
    return n, bs

def basis_f3_W4():
    # n=4, diag (x, x+y, x+2y, y), strict upper
    n = 4; p = 3
    def dmat(vals):
        M = [0]*(n*n)
        for i, v in enumerate(vals):
            M[i*n+i] = v % p
        return tuple(M)
    bs = [dmat((1,1,1,0)), dmat((0,1,2,1))]
    for i in range(n):
        for j in range(i+1, n):
            M = [0]*(n*n); M[i*n+j] = 1
            bs.append(tuple(M))
    return n, bs

# ---------------------------------------------------------------
# Main
# ---------------------------------------------------------------
def main():
    t0 = time.time()
    print("BD-63 finite-field exact checker")
    print("Bases are row-major; matrices in M_n(F_q).")
    print()

    # F_2 examples
    for name, builder in [("W3_F2", basis_f2_W3), ("W4_F2", basis_f2_W4), ("W5_F2", basis_f2_W5)]:
        n, bs = builder()
        print(f"--- {name}: {len(bs)} basis matrices")
        for m in bs:
            print("   ", bits_to_rows(m, n), " int=", m)
        verify_f2(bs, n, name)

    # F_3 example
    n, bs = basis_f3_W4()
    print(f"--- W4_F3: {len(bs)} basis matrices")
    for A in bs:
        print("   ", [A[i*n:(i+1)*n] for i in range(n)])
    verify_f3(bs, n, "W4_F3")

    print()
    print("--- extension-field non-singularity witnesses (det polynomial nonzero)")
    E2 = ExtField(2)
    w = (0, 1)  # omega in F4, omega^2 = omega+1
    w1 = (1, 0)
    # W3_F2 diag(x,x+y,y) at x=omega,y=1 -> entries omega, omega+1, 1
    diag3 = [w, E2.add(w, w1), w1]
    assert all(not E2.is_zero(x) for x in diag3)
    prod = (1, 0)
    for x in diag3: prod = E2.mul(prod, x)
    print("W3_F2 diagonal (omega, omega+1, 1): det =", prod, "nonzero =", not E2.is_zero(prod))
    # W4_F2 diag(x,x+y,y,z) at x=omega,y=1,z=1
    diag4 = [w, E2.add(w, w1), w1, w1]
    prod4 = (1, 0)
    for x in diag4: prod4 = E2.mul(prod4, x)
    print("W4_F2 diagonal (omega, omega+1, 1, 1): det =", prod4, "nonzero =", not E2.is_zero(prod4))
    # W5_F2 block diag(W3(omega), I_2)
    prod5 = (1, 0)
    for x in diag3: prod5 = E2.mul(prod5, x)
    print("W5_F2 block diag(W3(omega), I2): det =", prod5, "nonzero =", not E2.is_zero(prod5))
    # W4_F3 over F9 = F3[t]/(t^2+1), x=t, y=1
    E3 = ExtField(3)
    t = (0, 1)
    vals = [(0,1), E3.add(t,(1,0)), E3.add(t,(2,0)), (1,0)]
    # diag (x, x+y, x+2y, y)
    prod3 = (1, 0)
    for x in vals: prod3 = E3.mul(prod3, x)
    print("W4_F3 diagonal (t, t+1, t+2, 1): det =", prod3, "nonzero =", not E3.is_zero(prod3))
    print("elapsed_seconds", round(time.time()-t0, 3))

def bits_to_rows(m, n):
    return [[(m >> (i*n + j)) & 1 for j in range(n)] for i in range(n)]

if __name__ == '__main__':
    main()
