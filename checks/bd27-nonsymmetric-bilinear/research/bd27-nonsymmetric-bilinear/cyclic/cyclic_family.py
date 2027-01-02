"""Exact verification of the cyclic radical-square-zero family C_n.

C_n over F_p: basis e_0,...,e_{n-1}, a_0,...,a_{n-1}, indices mod n.
Multiplication:
  e_i e_j = delta_ij e_i
  e_i a_j = delta_ij a_j
  a_i e_j = delta_{i+1,j} a_i
  a_i a_j = 0.
All arithmetic is exact integer arithmetic modulo p for small primes, plus
integer-identity checks for the symbolic decompositions in the proof.
No floating point or randomized steps.
"""
import itertools

# ------------------------- exact F_p linear algebra -------------------------

def rref(rows, ncols, p):
    A = [[x % p for x in r] for r in rows]
    m = len(A)
    pivots = []
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, m):
            if A[i][c]:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], -1, p)
        A[r] = [(x * inv) % p for x in A[r]]
        for i in range(m):
            if i != r and A[i][c]:
                f = A[i][c]
                A[i] = [(A[i][j] - f * A[r][j]) % p for j in range(ncols)]
        pivots.append(c)
        r += 1
        if r == m:
            break
    return A[:r], pivots

def rank(rows, ncols, p):
    return len(rref(rows, ncols, p)[0])

def nullspace(rows, ncols, p):
    """Basis of {x : rows * x = 0} over F_p."""
    if not rows:
        return [[1 if j == i else 0 for j in range(ncols)] for i in range(ncols)]
    R, pivots = rref(rows, ncols, p)
    ispiv = [False] * ncols
    for c in pivots:
        ispiv[c] = True
    basis = []
    for f in range(ncols):
        if not ispiv[f]:
            v = [0] * ncols
            v[f] = 1
            for i, c in enumerate(pivots):
                v[c] = (-R[i][f]) % p
            basis.append(v)
    return basis

def add_to_basis(vec, basis, p):
    """Incrementally add vec to reduced row-echelon span basis (list of (row,piv))."""
    w = [x % p for x in vec]
    for b, piv in basis:
        if w[piv]:
            f = w[piv]
            w = [(w[i] - f * b[i]) % p for i in range(len(w))]
    piv = next((i for i, x in enumerate(w) if x), None)
    if piv is None:
        return False
    inv = pow(w[piv], -1, p)
    w = [(x * inv) % p for x in w]
    # Also eliminate new pivot from existing rows to keep RREF
    for idx, (b, pv) in enumerate(basis):
        if b[piv]:
            f = b[piv]
            basis[idx] = ([(b[i] - f * w[i]) % p for i in range(len(w))], pv)
    basis.append((w, piv))
    return True

# ------------------------------ algebra C_n --------------------------------

def cycle_table(p, n):
    d = 2 * n
    am = [[[0] * d for _ in range(d)] for _ in range(d)]
    for i in range(n):
        am[i][i][i] = 1 % p
        a = n + i
        nx = (i + 1) % n
        am[i][a][a] = 1 % p
        am[a][nx][a] = 1 % p
    return am

def prod_vec(am, u, v, p):
    d = len(u)
    w = [0] * d
    for i, ui in enumerate(u):
        if not ui:
            continue
        for j, vj in enumerate(v):
            if not vj:
                continue
            c = (ui * vj) % p
            if c:
                row = am[i][j]
                for k in range(d):
                    if row[k]:
                        w[k] = (w[k] + c * row[k]) % p
    return w

def left_matrix(am, u, p, op=False):
    """Rows of the linear map v -> u v (op=False) or v u (op=True)."""
    d = len(u)
    rows = []
    for k in range(d):
        row = [0] * d
        for j in range(d):
            s = 0
            for i in range(d):
                if u[i]:
                    s += u[i] * (am[j][i][k] if op else am[i][j][k])
            row[j] = s % p
        rows.append(row)
    return rows

def mu_muop_rows(am, p):
    d = len(am)
    mu = [[0] * (d * d) for _ in range(d)]
    muop = [[0] * (d * d) for _ in range(d)]
    for i in range(d):
        for j in range(d):
            for k in range(d):
                c = am[i][j][k] % p
                if c:
                    mu[k][i * d + j] = (mu[k][i * d + j] + c) % p
                    muop[k][j * d + i] = (muop[k][j * d + i] + c) % p
    return mu, muop

def enumerate_ZJK(am, p):
    """Independent brute-force dims of Z, J, K by enumerating all u in F_p^d."""
    d = len(am)
    mu, muop = mu_muop_rows(am, p)
    # K = ker mu cap ker mu^op = nullspace of stacked rows
    K = nullspace(mu + muop, d * d, p)
    Zbasis = []
    Jbasis = []
    for u in itertools.product(range(p), repeat=d):
        if not any(u):
            continue
        uu = list(u)
        rows = left_matrix(am, uu, p, op=False)
        rows_op = left_matrix(am, uu, p, op=True)
        for v in nullspace(rows, d, p):
            if any(v):
                vec = [uu[i] * v[j] % p for i in range(d) for j in range(d)]
                add_to_basis(vec, Zbasis, p)
        for v in nullspace(rows + rows_op, d, p):
            if any(v):
                vec = [uu[i] * v[j] % p for i in range(d) for j in range(d)]
                add_to_basis(vec, Jbasis, p)
    return len(Zbasis), len(Jbasis), len(K)

# --------------------- claimed spanning sets from proof ---------------------

def unit(d, i):
    v = [0] * d
    v[i] = 1
    return v

def tensor(u, v):
    d = len(u)
    return [u[i] * v[j] for i in range(d) for j in range(d)]

def claimed_Z_basis(n):
    d = 2 * n
    e = [unit(d, i) for i in range(n)]
    a = [unit(d, n + i) for i in range(n)]
    out = []
    for i in range(n):
        for j in range(n):
            if i != j:
                out.append(tensor(e[i], e[j]))
    for i in range(n):
        for j in range(n):
            out.append(tensor(a[i], a[j]))
    for i in range(n):
        for j in range(n):
            if i != j:
                out.append(tensor(e[i], a[j]))
    for i in range(n):
        for j in range(n):
            if j != (i + 1) % n:
                out.append(tensor(a[i], e[j]))
    for i in range(n):
        nx = (i + 1) % n
        g = [0] * (d * d)
        g[i * d + (n + i)] = 1
        g[(n + i) * d + nx] = -1
        out.append(g)
    return out

def claimed_K_basis(n):
    d = 2 * n
    e = [unit(d, i) for i in range(n)]
    a = [unit(d, n + i) for i in range(n)]
    out = []
    for i in range(n):
        for j in range(n):
            if i != j:
                out.append(tensor(e[i], e[j]))
    for i in range(n):
        for j in range(n):
            out.append(tensor(a[i], a[j]))
    for i in range(n):
        for j in range(n):
            if i != j and i != (j + 1) % n:
                out.append(tensor(e[i], a[j]))
    for i in range(n):
        for j in range(n):
            if j != i and j != (i + 1) % n:
                out.append(tensor(a[i], e[j]))
    for i in range(n):
        nx = (i + 1) % n
        g1 = [0] * (d * d)
        g1[i * d + (n + i)] = 1
        g1[(n + i) * d + nx] = -1
        out.append(g1)
        g2 = [0] * (d * d)
        g2[nx * d + (n + i)] = 1
        g2[(n + i) * d + i] = -1
        out.append(g2)
    return out

def vec_eq(x, y):
    return list(x) == list(y)

def vec_add(*xs):
    return [sum(t) for t in zip(*xs)]

def vec_neg(x):
    return [-t for t in x]

def int_prod(am, u, v):
    d = len(u)
    w = [0] * d
    for i, ui in enumerate(u):
        if not ui:
            continue
        for j, vj in enumerate(v):
            if not vj:
                continue
            c = ui * vj
            row = am[i][j]
            for k in range(d):
                if row[k]:
                    w[k] += c * row[k]
    return w
