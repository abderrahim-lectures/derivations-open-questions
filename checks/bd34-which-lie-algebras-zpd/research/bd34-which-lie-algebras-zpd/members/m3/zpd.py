#!/usr/bin/env python3
"""Exact zpd decision utilities for finite-dimensional Lie algebras.

All arithmetic is exact: prime fields GF(p) here, and rationals via fractions
in the companion module when needed.  No floating point, no randomness.

Conventions:
  Basis e_0,...,e_{n-1}.
  Structure constants mult[i][j] = list of n coefficients of [e_i,e_j].
  Wedge basis indexed by pairs (i<j) in lexicographic order.
"""

from itertools import product


def wedge_pairs(n):
    return [(i, j) for i in range(n) for j in range(i + 1, n)]


PAIRS_CACHE = {}


def pairs(n):
    if n not in PAIRS_CACHE:
        PAIRS_CACHE[n] = wedge_pairs(n)
    return PAIRS_CACHE[n]


def idx_wedge(i, j, n):
    if i == j:
        return None
    if i > j:
        i, j = j, i
    # lexicographic position
    return i * n - i * (i + 1) // 2 + (j - i - 1)


def bracket(mult, x, y, p):
    n = len(x)
    out = [0] * n
    for i in range(n):
        xi = x[i]
        if xi == 0:
            continue
        col = mult[i]
        for j in range(n):
            yj = y[j]
            if yj == 0:
                continue
            c = (xi * yj) % p
            vec = col[j]
            for k in range(n):
                if vec[k]:
                    out[k] = (out[k] + c * vec[k]) % p
    return out


def wedge(mult_n, x, y, p):
    """Coordinates of x wedge y in the lexicographic wedge basis."""
    n = mult_n
    res = []
    for i in range(n):
        xi = x[i]
        for j in range(i + 1, n):
            res.append((xi * y[j] - x[j] * y[i]) % p)
    return res


def rref_rows(rows, p):
    """Row echelon basis over GF(p). rows is list of equal-length lists."""
    if not rows:
        return []
    m = len(rows[0])
    rows = [r[:] for r in rows]
    pivots = []
    r = 0
    for c in range(m):
        piv = None
        for i in range(r, len(rows)):
            if rows[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][c] % p, p - 2, p)
        rows[r] = [(v * inv) % p for v in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] % p:
                f = rows[i][c] % p
                rows[i] = [(rows[i][k] - f * rows[r][k]) % p for k in range(m)]
        pivots.append(c)
        r += 1
        if r == len(rows):
            break
    # keep nonzero rows
    return [row for row in rows if any(row)]


def rank_rows(rows, p):
    return len(rref_rows(rows, p))


def nullspace_matrix(mat, p):
    """Kernel of matrix mat (list of rows) over GF(p), returned as list of basis vectors."""
    # mat: r x c
    if not mat:
        return []
    r = len(mat)
    c = len(mat[0])
    a = [row[:] for row in mat]
    pivots = []
    row = 0
    for col in range(c):
        piv = None
        for i in range(row, r):
            if a[i][col] % p:
                piv = i
                break
        if piv is None:
            continue
        a[row], a[piv] = a[piv], a[row]
        inv = pow(a[row][col] % p, p - 2, p)
        a[row] = [(v * inv) % p for v in a[row]]
        for i in range(r):
            if i != row and a[i][col] % p:
                f = a[i][col] % p
                a[i] = [(a[i][k] - f * a[row][k]) % p for k in range(c)]
        pivots.append(col)
        row += 1
        if row == r:
            break
    free = [c for c in range(c) if c not in pivots]
    basis = []
    for f in free:
        v = [0] * c
        v[f] = 1
        for ri, pc in enumerate(pivots):
            v[pc] = (-a[ri][f]) % p
        basis.append(v)
    return basis


def mprime_matrix(mult, p):
    """Matrix of Lambda^2 L -> L in basis of wedges; returns rows (n x N)."""
    n = len(mult)
    ps = pairs(n)
    mat = [[0] * len(ps) for _ in range(n)]
    for col, (i, j) in enumerate(ps):
        v = mult[i][j]
        for k in range(n):
            mat[k][col] = v[k] % p
    return mat


def mprime_basis(mult, p):
    """Basis of M'_L = ker(Lambda^2 L -> [L,L])."""
    n = len(mult)
    mat = mprime_matrix(mult, p)
    # nullspace of mat (n x N)
    if not mat:
        return []
    return nullspace_matrix(mat, p)


def all_vectors(n, p):
    for tup in product(range(p), repeat=n):
        yield list(tup)


def ad_matrix(mult, x, p):
    """Matrix of ad_x (columns are [x,e_j])."""
    n = len(x)
    mat = [[0] * n for _ in range(n)]
    for j in range(n):
        ej = [0] * n
        ej[j] = 1
        col = bracket(mult, x, ej, p)
        for i in range(n):
            mat[i][j] = col[i] % p
    return mat


def span_K_prime_centralizers(mult, p, projective=True):
    """Exact span of x^y over all commuting pairs, using ker(ad x) for each x.

    For each x (one representative per projective line if projective=True),
    compute a basis y_1,...,y_r of ker(ad x) and add x ^ y_i.  This covers
    every commuting pair because [x,y]=0 iff y in ker(ad x).
    """
    n = len(mult)
    N = n * (n - 1) // 2
    if N == 0:
        return []
    rows = []
    vecs = list(all_vectors(n, p))
    if projective:
        pv = []
        for v in vecs:
            first = next((x for x in v if x % p), 0)
            if first == 0:
                continue
            if first == 1:
                pv.append(v)
        vecs = pv
    for x in vecs:
        A = ad_matrix(mult, x, p)
        ker = nullspace_matrix(A, p)  # columns/nullspace of linear map A
        for y in ker:
            w = wedge(n, x, y, p)
            if any(w):
                rows.append(w)
                rows = rref_rows(rows, p)
                if len(rows) == N:
                    return rows
    return rref_rows(rows, p)


def span_K_prime(mult, p, projective=False, fast=True):
    """Span of x^y over all commuting x,y, by exact exhaustive enumeration."""
    if fast and projective:
        return span_K_prime_centralizers(mult, p, projective=True)
    n = len(mult)
    N = n * (n - 1) // 2
    if N == 0:
        return []
    rows = []
    vecs = list(all_vectors(n, p))
    if projective:
        # Keep one representative per nonzero projective point (first nonzero coord 1)
        pv = []
        for v in vecs:
            first = next((x for x in v if x % p), 0)
            if first == 0:
                continue
            if first == 1:
                pv.append(v)
        vecs = pv
        # all pairs of projective points, including equal (x,x) gives zero wedge; still okay
        for a in range(len(vecs)):
            for b in range(a, len(vecs)):
                x, y = vecs[a], vecs[b]
                if all(v == 0 for v in bracket(mult, x, y, p)):
                    w = wedge(n, x, y, p)
                    if any(w):
                        rows.append(w)
                        rows = rref_rows(rows, p)
                    # scalar multiples covered projectively
    else:
        for x in vecs:
            for y in vecs:
                if all(v == 0 for v in bracket(mult, x, y, p)):
                    w = wedge(n, x, y, p)
                    if any(w):
                        rows.append(w)
                        rows = rref_rows(rows, p)
    return rref_rows(rows, p)


def zpd_check(mult, p, verbose=False):
    n = len(mult)
    Mp = mprime_basis(mult, p)
    K = span_K_prime(mult, p, projective=True)
    # compare subspaces: both in F^N; dim Mp = dim K and K subset Mp
    # Check K rows lie in rowspace of Mp and vice versa via ranks.
    ok_subset = rank_rows(Mp + K, p) == len(Mp)
    zpd = (len(K) == len(Mp)) and ok_subset
    if verbose:
        print(f"n={n} p={p} dim M'={len(Mp)} dim span K'={len(K)} zpd={zpd}")
    return zpd, len(Mp), len(K), Mp, K


# ---------- Examples ----------

def age1(p):
    """b(2)=age(1): basis [E,H,u,v] (indices 0..3), char != 2.
    [H,E]=2E, [H,u]=u, [H,v]=-v, [E,v]=u.
    """
    n = 4
    mult = [[[0] * n for _ in range(n)] for _ in range(n)]

    def setb(i, j, vec):
        mult[i][j] = vec[:]
        mult[j][i] = [(-v) % p for v in vec]

    setb(1, 0, [2, 0, 0, 0])  # [H,E] = 2E
    setb(1, 2, [0, 0, 1, 0])  # [H,u] = u
    setb(1, 3, [0, 0, 0, -1])  # [H,v] = -v
    setb(0, 3, [0, 0, 1, 0])  # [E,v] = u
    return mult


def heisenberg3(p):
    # basis x,y,c: [x,y]=c
    n = 3
    mult = [[[0] * n for _ in range(n)] for _ in range(n)]
    mult[0][1] = [0, 0, 1]
    mult[1][0] = [0, 0, -1 % p]
    return mult


def certificate_finite(mult, p):
    """Return either ('zpd', basis info) or ('nonzpd', phi, dimM, dimK).
    phi is a vector of length C(n,2) giving an alternating form in the
    annihilator of span K' but not a coboundary.
    """
    n = len(mult)
    N = n * (n - 1) // 2
    Mp = mprime_basis(mult, p)
    K = span_K_prime(mult, p, projective=True)
    ok_subset = rank_rows(Mp + K, p) == len(Mp)
    is_zpd = (len(K) == len(Mp)) and ok_subset
    if is_zpd:
        return ("zpd", Mp, K)
    # annihilator of K in (Lambda^2 L)^*
    W = nullspace_matrix(K, p)
    # coboundary forms = row space of bracket matrix (n x N)
    Bmat = mprime_matrix(mult, p)
    B = rref_rows(Bmat, p)
    # find w in W not in span B
    for w in W:
        if rank_rows(B + [w], p) > len(B):
            # Orthogonality to K is checked by construction of W=K^\perp.
            return ("nonzpd", w, len(Mp), len(K))
    raise RuntimeError("non-zpd but no separating certificate found")


if __name__ == "__main__":
    for p in [3, 5, 7]:
        print("age1 p", p, zpd_check(age1(p), p, verbose=True)[:3])
        res = certificate_finite(age1(p), p)
        print(" certificate:", res[0], res[1] if res[0] == "nonzpd" else "")
    for p in [2, 3, 5]:
        print("heis p", p, zpd_check(heisenberg3(p), p, verbose=True)[:3])
