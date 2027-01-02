"""Descent from F_3[S_3]: ideals, quotients, subalgebras/corners.

Exact arithmetic mod p only. Uses coordinator's bd27lib only for the
standard J/K dimension computation; all quotient algebra constructions here
are independent.
"""
import sys, itertools, json
sys.path.insert(0, '/workspace/nucleus/work/projects/p-056943786827427e8709baf8c3143d70/repo/research/bd27-nonsymmetric-bilinear')
import bd27lib as B

p = 3

def rref(rows, ncols, p):
    A = [[x % p for x in r] for r in rows]
    m = len(A)
    pivots = []
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, m):
            if A[i][c]:
                piv = i; break
        if piv is None: continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], -1, p)
        A[r] = [(x * inv) % p for x in A[r]]
        for i in range(m):
            if i != r and A[i][c]:
                f = A[i][c]
                A[i] = [(A[i][j] - f * A[r][j]) % p for j in range(ncols)]
        pivots.append(c)
        r += 1
        if r == m: break
    return A[:r], pivots

def rank(rows, ncols, p):
    return len(rref(rows, ncols, p)[0])

def in_span(vec, basis_rref, pivots, p):
    w = [x % p for x in vec]
    for row, c in zip(basis_rref, pivots):
        if w[c]:
            f = w[c]
            w = [(w[j] - f * row[j]) % p for j in range(len(w))]
    return all(x == 0 for x in w)

def enumerate_subspaces(n, p):
    """Yield RREF basis tuples of all subspaces of F_p^n."""
    for mask in range(1 << n):
        pivots = [i for i in range(n) if mask >> i & 1]
        k = len(pivots)
        if k == 0:
            yield ()
            continue
        free = []
        for i, pi in enumerate(pivots):
            for c in range(pi + 1, n):
                if c not in pivots:
                    free.append((i, c))
        for vals in itertools.product(range(p), repeat=len(free)):
            rows = [[0] * n for _ in range(k)]
            for i, pi in enumerate(pivots):
                rows[i][pi] = 1
            for (i, c), v in zip(free, vals):
                if v:
                    rows[i][c] = v
            yield tuple(tuple(r) for r in rows)

def mat_mul_vec(mult, a, v, p, left=True):
    """If left: a*v; else v*a. a, v length n."""
    n = len(a)
    w = [0] * n
    for i, ai in enumerate(a):
        if not ai: continue
        for j, vj in enumerate(v):
            if not vj: continue
            c = ai * vj % p
            row = mult[i][j] if left else mult[j][i]
            for k in range(n):
                if row[k]:
                    w[k] = (w[k] + c * row[k]) % p
    return w

def mult_of_vectors(mult, a, b, p):
    n = len(a)
    w = [0]*n
    for i, ai in enumerate(a):
        if not ai: continue
        for j, bj in enumerate(b):
            if not bj: continue
            c = ai*bj % p
            row = mult[i][j]
            for k in range(n):
                if row[k]: w[k] = (w[k] + c*row[k]) % p
    return w

def is_ideal(mult, basis, p):
    n = len(mult)
    R, piv = rref(list(basis), n, p)
    if not R: return True
    for i in range(n):
        ei = [1 if k == i else 0 for k in range(n)]
        for b in R:
            for prod in (mat_mul_vec(mult, ei, b, p, True), mat_mul_vec(mult, ei, b, p, False)):
                if not in_span(prod, R, piv, p):
                    return False
    return True

def quotient_mult(mult, basisI, p):
    """Build multiplication table of A/I in a chosen coset basis."""
    n = len(mult)
    R, pivI = rref(list(basisI), n, p)
    pivset = set(pivI)
    freecols = [c for c in range(n) if c not in pivset]
    reps = []
    for c in freecols:
        v = [0]*n; v[c] = 1
        reps.append(v)
    m = len(reps)
    def reduce_to_coords(vec):
        w = [x % p for x in vec]
        for row, c in zip(R, pivI):
            if w[c]:
                f = w[c]
                w = [(w[j] - f*row[j]) % p for j in range(n)]
        return [w[c] % p for c in freecols]
    qmult = [[[0]*m for _ in range(m)] for _ in range(m)]
    for a in range(m):
        for b in range(m):
            prod = mult_of_vectors(mult, reps[a], reps[b], p)
            qmult[a][b] = reduce_to_coords(prod)
    return qmult, reps, R, pivI

def algebra_from_basis_subspace(mult, basis, p):
    """If subspace with given RREF basis is a subalgebra, return its structure
    constants in that basis, else (None, R, piv)."""
    n = len(mult)
    R, piv = rref(list(basis), n, p)
    d = len(R)
    if d == 0: return None, R, piv
    def coords(v):
        w = [x % p for x in v]
        cs = [0]*d
        for idx, (row, c) in enumerate(zip(R, piv)):
            cs[idx] = w[c] % p
            if w[c]:
                f = w[c]
                w = [(w[j] - f*row[j]) % p for j in range(n)]
        if any(w): return None
        return cs
    smult = [[[0]*d for _ in range(d)] for _ in range(d)]
    for i in range(d):
        for j in range(d):
            prod = mult_of_vectors(mult, R[i], R[j], p)
            cs = coords(prod)
            if cs is None: return None, R, piv
            smult[i][j] = cs
    return smult, R, piv

def find_identity_index(smult, p):
    d = len(smult)
    for ei in range(d):
        ok = True
        for j in range(d):
            if smult[ei][j] != [1 if k == j else 0 for k in range(d)]: ok=False; break
            if smult[j][ei] != [1 if k == j else 0 for k in range(d)]: ok=False; break
        if ok: return ei
    return None
