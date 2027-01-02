"""Exact finite-field linear algebra for BD-53 sanity tables.

Only prime fields F_p are used; all arithmetic is integer mod p.
No floating point, no randomness.
"""
from itertools import product


def rank_mod(rows, p):
    rows = [list(r) for r in rows]
    if not rows:
        return 0
    m, n = len(rows), len(rows[0])
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if rows[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][c] % p, p - 2, p)
        rows[r] = [(v * inv) % p for v in rows[r]]
        for i in range(m):
            if i != r and rows[i][c] % p:
                f = rows[i][c] % p
                rows[i] = [(a - f * b) % p for a, b in zip(rows[i], rows[r])]
        r += 1
        if r == m:
            break
    return r


def rref_nullspace(rows, ncols, p):
    rows = [list(r) for r in rows]
    m = len(rows)
    pivots = []
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, m):
            if rows[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][c] % p, p - 2, p)
        rows[r] = [(v * inv) % p for v in rows[r]]
        for i in range(m):
            if i != r and rows[i][c] % p:
                f = rows[i][c] % p
                rows[i] = [(a - f * b) % p for a, b in zip(rows[i], rows[r])]
        pivots.append(c)
        r += 1
        if r == m:
            break
    free = [c for c in range(ncols) if c not in pivots]
    ns = []
    for f in free:
        v = [0] * ncols
        v[f] = 1
        for i, pc in enumerate(pivots):
            v[pc] = (-rows[i][f]) % p
        ns.append(v)
    return len(pivots), ns


def sym_basis(d):
    return [(i, j) for i in range(d) for j in range(i, d)]


def matmul(alg, x, y, p):
    d = len(alg)
    out = [0] * d
    for i, xi in enumerate(x):
        if xi:
            for j, yj in enumerate(y):
                if yj:
                    coef = xi * yj % p
                    for k, v in enumerate(alg[i][j]):
                        if v:
                            out[k] = (out[k] + coef * v) % p
    return out


def algebra_from_mul(d, mul, p):
    return [[[v % p for v in mul(i, j)] for j in range(d)] for i in range(d)]


def Tn(n, p):
    idx = [(i, j) for i in range(n) for j in range(i, n)]
    pos = {ij: k for k, ij in enumerate(idx)}
    d = len(idx)

    def mul(a, b):
        i, j = idx[a]
        k, l = idx[b]
        out = [0] * d
        if j == k:
            out[pos[(i, l)]] = 1
        return out

    return algebra_from_mul(d, mul, p)


def Mn(n, p):
    idx = [(i, j) for i in range(n) for j in range(n)]
    pos = {ij: k for k, ij in enumerate(idx)}
    d = n * n

    def mul(a, b):
        i, j = idx[a]
        k, l = idx[b]
        out = [0] * d
        if j == k:
            out[pos[(i, l)]] = 1
        return out

    return algebra_from_mul(d, mul, p)


def prod_alg(A, B, p):
    dA, dB = len(A), len(B)
    d = dA + dB
    out = [[[0] * d for _ in range(d)] for _ in range(d)]
    for i in range(dA):
        for j in range(dA):
            for k, v in enumerate(A[i][j]):
                out[i][j][k] = v
    for i in range(dB):
        for j in range(dB):
            for k, v in enumerate(B[i][j]):
                out[dA + i][dA + j][dA + k] = v
    return out


def field_alg(p):
    return [[[1 % p]]]


def incidence_from_poset(elements, rel, p):
    idx = [(a, b) for a in elements for b in elements if rel(a, b)]
    pos = {ab: k for k, ab in enumerate(idx)}
    d = len(idx)

    def mul(x, y):
        a, b = idx[x]
        c, e = idx[y]
        out = [0] * d
        if b == c:
            out[pos[(a, e)]] = 1
        return out

    return algebra_from_mul(d, mul, p)


def group_alg(elems, mul, p):
    d = len(elems)
    pos = {g: i for i, g in enumerate(elems)}

    def tm(a, b):
        out = [0] * d
        out[pos[mul(elems[a], elems[b])]] = 1
        return out

    return algebra_from_mul(d, tm, p)


def zlpd_test(name, alg, p):
    """Exact tensor criterion: U=span{x tensor y : [x,y]=0} equals K=ker([,]),
    tested by enumerating projective representatives over F_p."""
    d = len(alg)
    C = [[[(alg[i][j][k] - alg[j][i][k]) % p for k in range(d)]
          for j in range(d)] for i in range(d)]
    piv_img = {}
    img_basis = []

    def add_img(v):
        v = list(v)
        for piv in sorted(piv_img):
            if v[piv]:
                f = v[piv]
                b = piv_img[piv]
                for q in range(piv, d):
                    v[q] = (v[q] - f * b[q]) % p
        piv = next((q for q in range(d) if v[q]), None)
        if piv is None:
            return
        inv = pow(v[piv], p - 2, p)
        v = [(x * inv) % p for x in v]
        piv_img[piv] = v

    for i in range(d):
        for j in range(d):
            add_img(C[i][j])
    imrank = len(piv_img)

    reps = []
    for x in product(range(p), repeat=d):
        first = next((xi for xi in x if xi), None)
        if first == 1:
            reps.append(x)
    piv_u = {}
    u_vectors = {}

    def reduce_vec(v, basis_dict, n):
        v = list(v)
        for piv in sorted(basis_dict):
            if v[piv]:
                f = v[piv]
                b = basis_dict[piv]
                for q in range(piv, n):
                    v[q] = (v[q] - f * b[q]) % p
        return v

    def add_u(v):
        v = reduce_vec(v, piv_u, d * d)
        piv = next((q for q in range(len(v)) if v[q]), None)
        if piv is None:
            return
        inv = pow(v[piv], p - 2, p)
        piv_u[piv] = [(x * inv) % p for x in v]

    for x in reps:
        vj = []
        for j in range(d):
            v = [0] * d
            for i, xi in enumerate(x):
                if xi:
                    cij = C[i][j]
                    for k in range(d):
                        if cij[k]:
                            v[k] = (v[k] + xi * cij[k]) % p
            vj.append(v)
        for y in reps:
            ok = True
            for k in range(d):
                s = 0
                for j, yj in enumerate(y):
                    if yj:
                        s += yj * vj[j][k]
                if s % p:
                    ok = False
                    break
            if ok:
                row = [0] * (d * d)
                for i, xi in enumerate(x):
                    if xi:
                        for j, yj in enumerate(y):
                            if yj:
                                row[i * d + j] = (xi * yj) % p
                add_u(row)
    Kdim = d * d - imrank
    Urank = len(piv_u)
    ok = Urank == Kdim
    print(f"zLpd {name:12s} F_{p}: d={d}, dim[A,A]={imrank}, Kdim={Kdim}, dim U={Urank}, zLpd={ok}")
    assert ok


def center_basis(alg, p):
    d = len(alg)
    eqs = []
    for i in range(d):
        for l in range(d):
            row = [(alg[j][i][l] - alg[i][j][l]) % p for j in range(d)]
            if any(row):
                eqs.append(row)
    return rref_nullspace(eqs, d, p)[1]


def fi_a_dimensions(alg, p, idvec):
    """Compare commuting quadratic traces T(x)=B(x,x) with the standard
    centroid-valued family lam*x^2 + mu(x)x + nu(x,x)*1 over F_p (p>=3)."""
    d = len(alg)
    sb = sym_basis(d)
    idx = {}
    n = 0
    for (i, j) in sb:
        for k in range(d):
            idx[(i, j, k)] = n
            n += 1
    eqs = []
    for x in product(range(p), repeat=d):
        Tcoeff = [[0] * n for _ in range(d)]
        for (i, j) in sb:
            coef = (x[i] * x[j]) % p
            if coef:
                for k in range(d):
                    Tcoeff[k][idx[(i, j, k)]] = coef
        ckx = []
        for k in range(d):
            v = [0] * d
            for j, xj in enumerate(x):
                if xj:
                    for l in range(d):
                        v[l] = (v[l] + xj * (alg[k][j][l] - alg[j][k][l])) % p
            ckx.append(v)
        for l in range(d):
            row = [0] * n
            for k in range(d):
                coef = ckx[k][l]
                if coef:
                    bc = Tcoeff[k]
                    for q in range(n):
                        if bc[q]:
                            row[q] = (row[q] + coef * bc[q]) % p
            if any(row):
                eqs.append(row)
    rank, ns = rref_nullspace(eqs, n, p)
    sol_dim = n - rank

    zcb = center_basis(alg, p)
    std = []
    prod = {}
    for (i, j) in sb:
        if i == j:
            prod[(i, j)] = alg[i][i]
        else:
            prod[(i, j)] = [(alg[i][j][a] + alg[j][i][a]) % p for a in range(d)]
    for lam in zcb:
        vec = [0] * n
        for (i, j), v in prod.items():
            mv = matmul(alg, lam, v, p)
            for k, val in enumerate(mv):
                if val:
                    vec[idx[(i, j, k)]] = val
        std.append(vec)
    for a in range(d):
        for z in zcb:
            vec = [0] * n
            for l in range(d):
                aa, bb = (a, l) if a <= l else (l, a)
                el = [1 if q == l else 0 for q in range(d)]
                zel = matmul(alg, z, el, p)
                for k, val in enumerate(zel):
                    if val:
                        vec[idx[(aa, bb, k)]] = (vec[idx[(aa, bb, k)]] + val) % p
            std.append(vec)
    for (a, b) in sb:
        for z in zcb:
            vec = [0] * n
            z1 = matmul(alg, z, idvec, p)
            for k, val in enumerate(z1):
                if val:
                    vec[idx[(a, b, k)]] = (vec[idx[(a, b, k)]] + val) % p
            std.append(vec)
    std_rank = rank_mod(std, p)
    comb_rank = rank_mod(std + ns, p)
    print(f"FI(a) F_{p}: d={d} center_dim={len(zcb)} vars={n} sol_dim={sol_dim} std_dim={std_rank} equal={sol_dim == std_rank == comb_rank}")
    assert sol_dim == std_rank == comb_rank
