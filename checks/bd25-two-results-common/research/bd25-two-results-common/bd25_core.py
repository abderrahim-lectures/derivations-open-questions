"""Exact arithmetic core for BD-25 (no floating point, no randomness).

All algebras are finite-dimensional over a prime field F_p and are given by a
multiplication table on a basis.  An additive map between F_p-vector spaces is
F_p-linear, so it is represented by its matrix on a basis.  All linear algebra
is Gaussian elimination over F_p.
"""


def rref_mod(rows, ncols, p):
    """Return (rank, pivot_columns) of a matrix over F_p."""
    rows = [r[:] for r in rows]
    rows = [r for r in rows if any(x % p for x in r)]
    rank = 0
    pivots = []
    for col in range(ncols):
        pr = None
        for i in range(rank, len(rows)):
            if rows[i][col] % p:
                pr = i
                break
        if pr is None:
            continue
        rows[rank], rows[pr] = rows[pr], rows[rank]
        inv = pow(rows[rank][col], -1, p)
        rows[rank] = [(v * inv) % p for v in rows[rank]]
        for i in range(len(rows)):
            if i != rank and rows[i][col] % p:
                fac = rows[i][col]
                ri = rows[i]
                rr = rows[rank]
                rows[i] = [(ri[j] - fac * rr[j]) % p for j in range(ncols)]
        pivots.append(col)
        rank += 1
        if rank == len(rows):
            break
    return rank, pivots


def nullspace(rows, ncols, p):
    """Exact nullspace basis over F_p."""
    R = [r[:] for r in rows if any(x % p for x in r)]
    rank = 0
    pivots = []
    for col in range(ncols):
        pr = None
        for i in range(rank, len(R)):
            if R[i][col] % p:
                pr = i
                break
        if pr is None:
            continue
        R[rank], R[pr] = R[pr], R[rank]
        inv = pow(R[rank][col], -1, p)
        R[rank] = [(v * inv) % p for v in R[rank]]
        for i in range(len(R)):
            if i != rank and R[i][col] % p:
                fac = R[i][col]
                ri = R[i]
                rr = R[rank]
                R[i] = [(ri[j] - fac * rr[j]) % p for j in range(ncols)]
        pivots.append(col)
        rank += 1
    free = [c for c in range(ncols) if c not in pivots]
    basis = []
    for fc in free:
        v = [0] * ncols
        v[fc] = 1
        for ri, col in enumerate(pivots):
            v[col] = (-R[ri][fc]) % p
        basis.append(v)
    return basis


def nullity(rows, ncols, p):
    return ncols - rref_mod(rows, ncols, p)[0]


def mat_alg(n, p):
    """Matrix algebra M_n(F_p); basis E_{ij} in row-major order i*n+j."""
    N = n * n
    mult = [[[0] * N for _ in range(N)] for _ in range(N)]
    for i in range(n):
        for j in range(n):
            k = i * n + j
            for a in range(n):
                for b in range(n):
                    l = a * n + b
                    if j == a:
                        mult[k][l][i * n + b] = (mult[k][l][i * n + b] + 1) % p
    return N, mult


def tri_alg(n, p):
    """Upper triangular algebra T_n(F_p)."""
    pairs = [(i, j) for i in range(n) for j in range(i, n)]
    idx = {pr: k for k, pr in enumerate(pairs)}
    N = len(pairs)
    mult = [[[0] * N for _ in range(N)] for _ in range(N)]
    for k, (i, j) in enumerate(pairs):
        for l, (a, b) in enumerate(pairs):
            if j == a:
                mult[k][l][idx[(i, b)]] = (mult[k][l][idx[(i, b)]] + 1) % p
    return N, mult


def vec_mul(u, v, mult, p, N):
    out = [0] * N
    for k, uk in enumerate(u):
        if uk:
            for l, vl in enumerate(v):
                if vl:
                    m = mult[k][l]
                    c = (uk * vl) % p
                    for r in range(N):
                        if m[r]:
                            out[r] = (out[r] + c * m[r]) % p
    return out


def vec_add(u, v, p):
    return [(a + b) % p for a, b in zip(u, v)]


def vec_sub(u, v, p):
    return [(a - b) % p for a, b in zip(u, v)]


def comm(u, v, mult, p, N):
    return vec_sub(vec_mul(u, v, mult, p, N), vec_mul(v, u, mult, p, N), p)


def derivations(N, mult, p):
    """Basis of all derivations of a finite F_p-algebra.

    Unknown D[r][k] means D(e_k) = sum_r D[r][k] e_r.  The linear equations
    are D(e_i e_j) - D(e_i) e_j - e_i D(e_j) = 0.
    """
    rows = []
    for i in range(N):
        for j in range(N):
            for r in range(N):
                row = [0] * (N * N)
                for k in range(N):
                    row[r * N + k] = (row[r * N + k] + mult[i][j][k]) % p
                for s in range(N):
                    row[s * N + i] = (row[s * N + i] - mult[s][j][r]) % p
                    row[s * N + j] = (row[s * N + j] - mult[i][s][r]) % p
                rows.append(row)
    ns = nullspace(rows, N * N, p)
    basis = []
    for v in ns:
        basis.append([[v[r * N + k] for k in range(N)] for r in range(N)])
    return basis


def applyD(D, x, p, N):
    return [sum(D[r][k] * x[k] for k in range(N)) % p for r in range(N)]


def ad_matrix(a, N, mult, p):
    """Matrix of the inner derivation ad_a: x -> [a,x]."""
    D = [[0] * N for _ in range(N)]
    for j in range(N):
        e = [0] * N
        e[j] = 1
        out = comm(a, e, mult, p, N)
        for r in range(N):
            D[r][j] = out[r]
    return D


def homogeneous_quadratic_points(N, p):
    """Unisolvent set for homogeneous quadratic forms on F_p^N (any p).

    A homogeneous quadratic form q vanishes on all of F_p^N iff it vanishes
    at e_i and at e_i + e_j (i < j); the polar form is then zero.  The zero
    vector is omitted because q(0)=0 automatically.
    """
    pts = []
    for i in range(N):
        v = [0] * N
        v[i] = 1
        pts.append(v)
    for i in range(N):
        for j in range(i + 1, N):
            v = [0] * N
            v[i] = 1
            v[j] = 1
            pts.append(v)
    return pts


def condition_matrix(N, mult, p, cond, nmaps=1, points=None):
    """Matrix of a homogeneous quadratic additive condition.

    cond(x, Ys, p, N) is linear in the list Ys of nmaps elements of A and
    quadratic in x.  Unknowns are the images f_m(e_k) = sum_r c[m,k,r] e_r,
    columns m*N*N + k*N + r.  Returns (rows, ncols).
    """
    if points is None:
        points = homogeneous_quadratic_points(N, p)
    ncols = nmaps * N * N
    rows = []
    for x in points:
        vals = []
        for m in range(nmaps):
            vm = []
            for r in range(N):
                Ys = [[0] * N for _ in range(nmaps)]
                Ys[m][r] = 1
                vm.append(cond(x, Ys, p, N))
            vals.append(vm)
        for oc in range(N):
            row = [0] * ncols
            for m in range(nmaps):
                for k in range(N):
                    xk = x[k]
                    if xk:
                        for r in range(N):
                            row[m * N * N + k * N + r] = (xk * vals[m][r][oc]) % p
            rows.append(row)
    return rows, ncols


def cond_dim(N, mult, p, cond, nmaps=1, points=None):
    rows, ncols = condition_matrix(N, mult, p, cond, nmaps, points)
    return nullity(rows, ncols, p)


def eval_map(coeffs, x, p, N):
    """Evaluate an additive map with image coefficients coeffs[k*N+r]."""
    out = [0] * N
    for k in range(N):
        xk = x[k]
        if xk:
            for r in range(N):
                out[r] = (out[r] + xk * coeffs[k * N + r]) % p
    return out
