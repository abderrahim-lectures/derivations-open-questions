"""Exact finite-field tools for BD-27 (non-symmetric bilinear maps on zpd algebras).

All arithmetic is integer arithmetic modulo a prime p (p = 2 or 3 here).
No floating point and no randomized step is used anywhere.
"""
import itertools


def rank_mod(rows, p):
    """Rank over F_p of a list of row vectors."""
    if not rows:
        return 0
    A = [[x % p for x in r] for r in rows]
    m = len(A)
    n = len(A[0])
    rk = 0
    for c in range(n):
        piv = None
        for i in range(rk, m):
            if A[i][c]:
                piv = i
                break
        if piv is None:
            continue
        A[rk], A[piv] = A[piv], A[rk]
        inv = pow(A[rk][c], -1, p)
        A[rk] = [(x * inv) % p for x in A[rk]]
        for i in range(m):
            if i != rk and A[i][c]:
                f = A[i][c]
                A[i] = [(A[i][j] - f * A[rk][j]) % p for j in range(n)]
        rk += 1
        if rk == m:
            break
    return rk


def nullspace(rows, p, ncols=None):
    """Basis of the nullspace of the matrix with given rows over F_p."""
    if ncols is None:
        if not rows:
            return []
        ncols = len(rows[0])
    A = [[x % p for x in r] for r in rows]
    m = len(A)
    n = ncols
    if m == 0:
        return [[1 if j == i else 0 for j in range(n)] for i in range(n)]
    rk = 0
    pivots = []
    for c in range(n):
        piv = None
        for i in range(rk, m):
            if A[i][c]:
                piv = i
                break
        if piv is None:
            continue
        A[rk], A[piv] = A[piv], A[rk]
        inv = pow(A[rk][c], -1, p)
        A[rk] = [(x * inv) % p for x in A[rk]]
        for i in range(m):
            if i != rk and A[i][c]:
                f = A[i][c]
                A[i] = [(A[i][j] - f * A[rk][j]) % p for j in range(n)]
        pivots.append(c)
        rk += 1
        if rk == m:
            break
    ispiv = [False] * n
    for c in pivots:
        ispiv[c] = True
    basis = []
    for f in range(n):
        if not ispiv[f]:
            v = [0] * n
            v[f] = 1
            for i, c in enumerate(pivots):
                v[c] = (-A[i][f]) % p
            basis.append(v)
    return basis


def solve_affine(A_rows, b, p):
    """Solve A x = b over F_p; return one solution or None."""
    m = len(A_rows)
    k = len(A_rows[0])
    M = [list(A_rows[i]) + [b[i] % p] for i in range(m)]
    rk = 0
    pivots = []
    for c in range(k):
        piv = None
        for i in range(rk, m):
            if M[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        inv = pow(M[rk][c], -1, p)
        M[rk] = [(x * inv) % p for x in M[rk]]
        for i in range(m):
            if i != rk and M[i][c] % p:
                f = M[i][c]
                M[i] = [(M[i][j] - f * M[rk][j]) % p for j in range(k + 1)]
        pivots.append(c)
        rk += 1
        if rk == m:
            break
    for i in range(rk, m):
        if M[i][k] % p:
            return None
    x = [0] * k
    for i, c in enumerate(pivots):
        x[c] = M[i][k] % p
    return x


def mulvec(mult, u, v, p):
    n = len(u)
    w = [0] * n
    for i, ui in enumerate(u):
        if ui:
            for j, vj in enumerate(v):
                if vj:
                    c = (ui * vj) % p
                    if c:
                        row = mult[i][j]
                        for k in range(n):
                            if row[k]:
                                w[k] = (w[k] + c * row[k]) % p
    return w


def mats_mu(mult, p):
    """Matrices of mu: A tensor A -> A and mu^op: A tensor A -> A."""
    n = len(mult)
    mu = [[0] * (n * n) for _ in range(n)]
    muop = [[0] * (n * n) for _ in range(n)]
    for i in range(n):
        for j in range(n):
            for k in range(n):
                c = mult[i][j][k] % p
                if c:
                    mu[k][i * n + j] = (mu[k][i * n + j] + c) % p
                    muop[k][j * n + i] = (muop[k][j * n + i] + c) % p
    return mu, muop


def product_span_dim(mult, p, both):
    """Dimension of span{u tensor v : uv = 0} (both=False) or uv = vu = 0 (both=True).

    For fixed u the conditions on v are linear, so the exact span is obtained by
    running over all u in A and inserting u tensor v for a basis of the solution space.
    """
    n = len(mult)
    if both:
        J, K = J_basis_and_K(mult, p)
        return len(J)
    # dim of span of u tensor v with uv=0
    basis = []

    def add(vec):
        w = vec[:]
        for b, piv in basis:
            if w[piv]:
                f = w[piv]
                w = [(w[i] - f * b[i]) % p for i in range(n * n)]
        piv = next((i for i, x in enumerate(w) if x), None)
        if piv is not None:
            inv = pow(w[piv], -1, p)
            w = [(x * inv) % p for x in w]
            basis.append((w, piv))

    allv = list(itertools.product(range(p), repeat=n))
    for u in allv:
        if not any(u):
            continue
        rows = []
        for k in range(n):
            row = [0] * n
            for j in range(n):
                s = 0
                for i in range(n):
                    if u[i] and mult[i][j][k]:
                        s += u[i] * mult[i][j][k]
                row[j] = s % p
            rows.append(row)
        for v in nullspace(rows, p):
            add([u[i] * v[j] % p for i in range(n) for j in range(n)])
    return len(basis)


def J_basis_and_K(mult, p):
    """Return (J_rows, K_basis) where J_rows spans span{u tensor v : uv=vu=0}
    and K_basis is a basis of ker(mu) cap ker(mu^op)."""
    n = len(mult)
    mu, muop = mats_mu(mult, p)
    K = nullspace(mu + muop, p)
    basis = []

    def add(vec):
        w = vec[:]
        for b, piv in basis:
            if w[piv]:
                f = w[piv]
                w = [(w[i] - f * b[i]) % p for i in range(n * n)]
        piv = next((i for i, x in enumerate(w) if x), None)
        if piv is not None:
            inv = pow(w[piv], -1, p)
            w = [(x * inv) % p for x in w]
            basis.append((w, piv))

    allv = list(itertools.product(range(p), repeat=n))
    for u in allv:
        if not any(u):
            continue
        rows1 = []
        rows2 = []
        for k in range(n):
            r1 = [0] * n
            r2 = [0] * n
            for j in range(n):
                s1 = 0
                s2 = 0
                for i in range(n):
                    if u[i]:
                        s1 += u[i] * mult[i][j][k]
                        s2 += u[i] * mult[j][i][k]
                r1[j] = s1 % p
                r2[j] = s2 % p
            rows1.append(r1)
            rows2.append(r2)
        for v in nullspace(rows1 + rows2, p):
            add([u[i] * v[j] % p for i in range(n) for j in range(n)])
    J_rows = [b for b, piv in basis]
    return J_rows, K


def find_dual_functional(J_rows, K_basis, p):
    """Find w in K_basis not in span(J_rows) and a functional x vanishing on J_rows with x(w)=1."""
    n2 = len(J_rows[0]) if J_rows else len(K_basis[0])
    dimJ = rank_mod(J_rows, p)
    w = None
    for kv in K_basis:
        if rank_mod(J_rows + [kv], p) > dimJ:
            w = kv
            break
    if w is None:
        return None, None
    x = solve_affine(J_rows + [w], [0] * len(J_rows) + [1], p)
    return x, w


def eval_functional(x, tensor, p):
    return sum(x[i] * tensor[i] for i in range(len(x))) % p


def check_functional_vanishes_on_J(x, J_rows, p):
    return all(eval_functional(x, r, p) == 0 for r in J_rows)


# ---------- algebra constructors: basis e_0, ..., e_{n-1} ----------

def unit_basis(n, p):
    mult = [[[0] * n for _ in range(n)] for _ in range(n)]
    return mult


def matrix_algebra(n, p):
    N = n * n
    mult = [[[0] * N for _ in range(N)] for _ in range(N)]

    def idx(i, j):
        return i * n + j

    for i in range(n):
        for j in range(n):
            for k in range(n):
                for l in range(n):
                    if j == k:
                        mult[idx(i, j)][idx(k, l)][idx(i, l)] = 1 % p
    return mult


def matrix_over(B, na, p):
    nb = len(B)
    N = na * na * nb
    mult = [[[0] * N for _ in range(N)] for _ in range(N)]

    def idx(i, j, b):
        return (i * na + j) * nb + b

    for i in range(na):
        for j in range(na):
            for u in range(nb):
                a = idx(i, j, u)
                for k in range(na):
                    for l in range(na):
                        for v in range(nb):
                            if j == k:
                                b = idx(k, l, v)
                                for w, coef in enumerate(B[u][v]):
                                    if coef:
                                        mult[a][b][idx(i, l, w)] = (mult[a][b][idx(i, l, w)] + coef) % p
    return mult


def triangular_over(B, na, p):
    nb = len(B)
    pairs = [(i, j) for i in range(na) for j in range(i, na)]
    pos = {a: k for k, a in enumerate(pairs)}
    N = len(pairs) * nb
    mult = [[[0] * N for _ in range(N)] for _ in range(N)]

    def idx(i, j, b):
        return pos[(i, j)] * nb + b

    for (i, j) in pairs:
        for (k, l) in pairs:
            if j == k:
                for u in range(nb):
                    a = idx(i, j, u)
                    for v in range(nb):
                        b = idx(k, l, v)
                        for w, coef in enumerate(B[u][v]):
                            if coef:
                                mult[a][b][idx(i, l, w)] = (mult[a][b][idx(i, l, w)] + coef) % p
    return mult


def triangular_field(n, p):
    """Upper triangular n x n matrices over F_p, basis (i,j), i<=j."""
    pairs = [(i, j) for i in range(n) for j in range(i, n)]
    pos = {a: k for k, a in enumerate(pairs)}
    N = len(pairs)
    mult = [[[0] * N for _ in range(N)] for _ in range(N)]
    for (i, j) in pairs:
        for (k, l) in pairs:
            if j == k:
                mult[pos[(i, j)]][pos[(k, l)]][pos[(i, l)]] = 1 % p
    return mult


def direct_product(m1, m2, p):
    n1 = len(m1)
    n2 = len(m2)
    N = n1 + n2
    mult = [[[0] * N for _ in range(N)] for _ in range(N)]
    for i in range(n1):
        for j in range(n1):
            for k, c in enumerate(m1[i][j]):
                if c:
                    mult[i][j][k] = c % p
    for i in range(n2):
        for j in range(n2):
            for k, c in enumerate(m2[i][j]):
                if c:
                    mult[n1 + i][n1 + j][n1 + k] = c % p
    return mult


def trunc_poly(p, k):
    """F_p[x]/(x^k), basis 1, x, ..., x^{k-1}."""
    n = k
    mult = [[[0] * n for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i + j < n:
                mult[i][j][i + j] = 1 % p
    return mult


def local_squarezero(p, m):
    """F_p[x_1,...,x_m]/(x_1,...,x_m)^2, dimension 1+m."""
    n = 1 + m
    mult = [[[0] * n for _ in range(n)] for _ in range(n)]
    mult[0][0][0] = 1 % p
    for i in range(1, n):
        mult[0][i][i] = 1 % p
        mult[i][0][i] = 1 % p
    return mult


def group_S3(p):
    """Group algebra F_p[S_3], basis all six permutations ordered by itertools.permutations."""
    elems = list(itertools.permutations(range(3)))
    idx = {e: i for i, e in enumerate(elems)}
    n = 6
    mult = [[[0] * n for _ in range(n)] for _ in range(n)]

    def comp(a, b):
        return tuple(a[b[i]] for i in range(3))

    for i, a in enumerate(elems):
        for j, b in enumerate(elems):
            mult[i][j][idx[comp(a, b)]] = 1 % p
    return mult, elems


def radical_square_zero(vertices, arrows, p):
    n = vertices + len(arrows)
    mult = [[[0] * n for _ in range(n)] for _ in range(n)]
    for i in range(vertices):
        mult[i][i][i] = 1 % p
    for k, (a, b) in enumerate(arrows):
        idx = vertices + k
        mult[a][idx][idx] = 1 % p
        mult[idx][b][idx] = 1 % p
    return mult


def tri_field(m, p):
    """Algebra of matrices [[a, v],[0, b]] with a,b in F_p and v in F_p^m."""
    n = 2 + m
    mult = [[[0] * n for _ in range(n)] for _ in range(n)]
    mult[0][0][0] = 1 % p
    mult[n - 1][n - 1][n - 1] = 1 % p
    for i in range(1, 1 + m):
        mult[0][i][i] = 1 % p
        mult[i][n - 1][i] = 1 % p
    return mult


def is_associative(mult, p):
    n = len(mult)

    def prod(a, b):
        w = [0] * n
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    if bj:
                        c = ai * bj % p
                        if c:
                            for k in range(n):
                                if mult[i][j][k]:
                                    w[k] = (w[k] + c * mult[i][j][k]) % p
        return w

    e = [[1 if k == i else 0 for k in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(n):
            for k in range(n):
                if prod(mult[i][j], e[k]) != prod(e[i], mult[j][k]):
                    return False
    return True
