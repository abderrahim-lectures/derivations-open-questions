"""Exact finite-field linear algebra for BD-66.

Computes the space C_n of commuting traces t: X -> M_m(F_p) of n-additive maps
(homogeneous polynomial maps of degree n, valid when p > n) and the space Std_n
of standard-form traces
    t(x) = lambda_0 x^n + sum_{i=1}^n lambda_i(x) x^{n-i}
with lambda_0 in F_p and each lambda_i a homogeneous degree-i polynomial on X
(trace of an i-additive map into F_p).
Everything is exact arithmetic modulo p.
"""
import itertools, sys
from collections import defaultdict

def comps(d, deg):
    if d == 1:
        yield (deg,)
        return
    for a in range(deg + 1):
        for rest in comps(d - 1, deg - a):
            yield (a,) + rest

def monomials(d, deg):
    return list(comps(d, deg))

def mul_mono(a, b):
    return tuple(x + y for x, y in zip(a, b))

def inv(a, p):
    return pow(a % p, p - 2, p)

def _eliminate(rows, p):
    pivots = {}
    for row in rows:
        r = {c: v % p for c, v in row.items() if v % p}
        while r:
            pcs = [c for c in r if c in pivots]
            if pcs:
                c = min(pcs)
                f = r[c]
                pr = pivots[c]
                for cc, vv in pr.items():
                    nv = (r.get(cc, 0) - f * vv) % p
                    if nv:
                        r[cc] = nv
                    elif cc in r:
                        del r[cc]
            else:
                c = min(r)
                iv = inv(r[c], p)
                pivots[c] = {cc: (vv * iv) % p for cc, vv in r.items()}
                break
    return pivots

def rref_nullspace(rows, ncols, p):
    """rows: list of dict col->val representing equations sum val*x_col=0.
    Returns (rank, basis list of vectors as list length ncols)."""
    pivots = _eliminate(rows, p)
    rank = len(pivots)
    pivot_cols = set(pivots)
    free = [c for c in range(ncols) if c not in pivot_cols]
    basis = []
    for f in free:
        vec = [0] * ncols
        vec[f] = 1
        for c in sorted(pivots, reverse=True):
            pr = pivots[c]
            s = 0
            for j, v in pr.items():
                if j != c and vec[j]:
                    s = (s + v * vec[j]) % p
            vec[c] = (-s) % p
        basis.append(vec)
    return rank, basis

def rank_of_vectors(vectors, ncols, p):
    """Rank of span of vectors (list of list length ncols)."""
    rows = [{c: x % p for c, x in enumerate(v) if x % p} for v in vectors]
    return len(_eliminate(rows, p))

def mat_mul(P, Q, p):
    m = len(P)
    R = [[None] * m for _ in range(m)]
    for i in range(m):
        for j in range(m):
            acc = {}
            for k in range(m):
                A = P[i][k]; B = Q[k][j]
                if not A or not B:
                    continue
                for ea, ca in A.items():
                    for eb, cb in B.items():
                        e = mul_mono(ea, eb)
                        val = (acc.get(e, 0) + ca * cb) % p
                        if val:
                            acc[e] = val
                        elif e in acc:
                            del acc[e]
            R[i][j] = acc
    return R

def eye_poly(m, d):
    # constant polynomial I: exponent zero tuple
    zero = (0,) * d
    return [[{zero: 1} if i == j else {} for j in range(m)] for i in range(m)]

def zero_poly(m):
    return [[{} for _ in range(m)] for _ in range(m)]

def poly_add_scaled(dst, src, scale, p):
    for e, c in src.items():
        nv = (dst.get(e, 0) + scale * c) % p
        if nv:
            dst[e] = nv
        elif e in dst:
            del dst[e]

def mat_add_scaled(dst, src, scale, p):
    m = len(dst)
    for i in range(m):
        for j in range(m):
            poly_add_scaled(dst[i][j], src[i][j], scale, p)

def involution_basis(m, kind, p):
    """Return list of basis matrices of X (symmetric or skew) for:
    kind = ('orth',) transpose; ('sympl',) symplectic on M_2;
    kind = ('orth','S') or ('orth','K') etc."""
    mats = []
    if kind[0] == 'orth':
        sig = kind[1]
        if sig == 'S':
            for i in range(m):
                E = [[0]*m for _ in range(m)]; E[i][i] = 1; mats.append(E)
            for i in range(m):
                for j in range(i+1, m):
                    E = [[0]*m for _ in range(m)]; E[i][j] = 1; E[j][i] = 1; mats.append(E)
        elif sig == 'K':
            for i in range(m):
                for j in range(i+1, m):
                    E = [[0]*m for _ in range(m)]; E[i][j] = 1; E[j][i] = p-1; mats.append(E)
        else:
            raise ValueError
    elif kind[0] == 'sympl':
        # Standard symplectic involution X* = J^{-1} X^T J on M_m(F_p),
        # m even, J = [[0, I_r],[-I_r, 0]], r = m//2.  In char != 2.
        sig = kind[1]
        if m % 2 != 0 or p == 2:
            raise ValueError('symplectic requires even m and char != 2')
        r = m // 2
        J = [[0]*m for _ in range(m)]
        for i in range(r):
            J[i][r+i] = 1
            J[r+i][i] = p-1
        # J^{-1} = -J
        def sigma(X):
            # X^T
            Y = [[X[j][i] % p for j in range(m)] for i in range(m)]
            # J^{-1} Y J = (-J) Y J
            def mul(A,B):
                return [[sum(A[i][k]*B[k][j] for k in range(m)) % p for j in range(m)] for i in range(m)]
            Jinv = [[(-J[i][j]) % p for j in range(m)] for i in range(m)]
            return mul(mul(Jinv, Y), J)
        # basis of +1 and -1 eigenspaces of sigma
        for i in range(m):
            for j in range(m):
                E = [[0]*m for _ in range(m)]
                E[i][j] = 1
                SE = sigma(E)
                if sig == 'S':
                    # E + sigma(E) (zero if anti-symmetric pair; dedup later)
                    M = [[(E[a][b] + SE[a][b]) % p for b in range(m)] for a in range(m)]
                elif sig == 'K':
                    M = [[(E[a][b] - SE[a][b]) % p for b in range(m)] for a in range(m)]
                else:
                    raise ValueError
                # add if linearly independent of current basis
                if any(any(M[a][b] for b in range(m)) for a in range(m)):
                    # check linear independence via rank in F_p^{m*m}
                    vec = [M[a][b] for a in range(m) for b in range(m)]
                    cur = [[B[a][b] for a in range(m) for b in range(m)] for B in mats]
                    if rank_of_vectors(cur+[vec], m*m, p) > len(mats):
                        mats.append(M)
    else:
        raise ValueError
    return mats

def analyze(m, kind, n, p, verbose=True):
    Xbasis = involution_basis(m, kind, p)
    d = len(Xbasis)
    A_basis_vecs = []
    # ambient coordinate basis: matrix entries (r,s)
    M_n = monomials(d, n)
    idx_n = {mu: i for i, mu in enumerate(M_n)}
    nvars = m * m * len(M_n)
    def var(r, s, mu):
        return (r * m + s) * len(M_n) + idx_n[mu]
    # X(t) polynomial matrix
    Xpoly = [[{} for _ in range(m)] for _ in range(m)]
    for a, B in enumerate(Xbasis):
        e = tuple(1 if k == a else 0 for k in range(d))
        for r in range(m):
            for s in range(m):
                coeff = B[r][s] % p
                if coeff:
                    Xpoly[r][s][e] = coeff % p
    # Build commuting constraints: [T,X]=0, T general degree n matrix polynomial
    # coefficient rows indexed by (r,s,mono_{n+1})
    rows_dict = {}
    M_n1 = monomials(d, n+1)
    idx_n1 = {mu: i for i, mu in enumerate(M_n1)}
    def add_eq(r, s, mono, col, val):
        key = (r, s, idx_n1[mono])
        row = rows_dict.get(key)
        if row is None:
            row = {}
            rows_dict[key] = row
        nv = (row.get(col, 0) + val) % p
        if nv:
            row[col] = nv
        elif col in row:
            del row[col]
    # For each variable u_{(a,b),mu}: T_{a,b} has mon_mu.
    # (TX)_{r,s} = sum_k T_{r,k} X_{k,s}: variable u_{(r,k),mu} contributes mon_mu * X_{k,s} to entry (r,s)
    # (XT)_{r,s} = sum_k X_{r,k} T_{k,s}: variable u_{(k,s),mu} contributes - X_{r,k} * mon_mu to entry (r,s)
    for a in range(m):
        for b in range(m):
            for mu in M_n:
                col = var(a, b, mu)
                # TX part: T_{a,b} = entry (a,b); (TX)_{a,s} += T_{a,b} X_{b,s}
                for s in range(m):
                    for e, c in Xpoly[b][s].items():
                        mono = mul_mono(mu, e)
                        add_eq(a, s, mono, col, c)
                # XT part: (XT)_{r,b} += X_{r,a} T_{a,b} (since T_{k,s} with k=a,s=b)
                for r in range(m):
                    for e, c in Xpoly[r][a].items():
                        mono = mul_mono(mu, e)
                        add_eq(r, b, mono, col, -c)
    rows = [r for r in rows_dict.values() if r]
    rankC, basisC = rref_nullspace(rows, nvars, p)
    dimC = len(basisC)
    # Build Std generators
    # Precompute powers X^k for k=0..n
    Xpows = [eye_poly(m, d)]
    for k in range(1, n+1):
        Xpows.append(mat_mul(Xpows[-1], Xpoly, p))
    std_vecs = []
    # i from 0..n: lambda_i degree i polynomial; basis monomials nu of degree i
    for i in range(n + 1):
        for nu in monomials(d, i):
            # G(x) = mon_nu(t) * X^{n-i}(t)
            G = [[{} for _ in range(m)] for _ in range(m)]
            P = Xpows[n-i]
            for r in range(m):
                for s in range(m):
                    for e, c in P[r][s].items():
                        mono = mul_mono(nu, e)
                        G[r][s][mono] = (G[r][s].get(mono, 0) + c) % p
            vec = [0] * nvars
            for r in range(m):
                for s in range(m):
                    for mono, c in G[r][s].items():
                        vec[var(r, s, mono)] = c % p
            std_vecs.append(vec)
    dimStd = rank_of_vectors(std_vecs, nvars, p)
    # check inclusion C subset Std: rank(Std + basisC)
    all_vecs = std_vecs + basisC
    dimBoth = rank_of_vectors(all_vecs, nvars, p)
    contained = (dimBoth == dimStd)
    if verbose:
        print(f"m={m} kind={kind} n={n} p={p}: dimX={d} ambient={nvars} eqs={len(rows)} rankC_eq={rankC} dimC={dimC} dimStd={dimStd} dimC+Std={dimBoth} CsubsetStd={contained}")
        if not contained:
            # find witness in C basis not in Std: could compute by checking each basis vector rank
            for bi, v in enumerate(basisC):
                r0 = rank_of_vectors(std_vecs, nvars, p)
                r1 = rank_of_vectors(std_vecs + [v], nvars, p)
                if r1 > r0:
                    print(f"   witness basis vector {bi}: increases Std rank {r0}->{r1}")
                    break
    return dict(m=m, kind=kind, n=n, p=p, dX=d, nvars=nvars, dimC=dimC, dimStd=dimStd, contained=contained, basisC=basisC, std_vecs=std_vecs, M_n=M_n, nvars_full=nvars)

if __name__ == '__main__':
    tests = [
        (2, ('sympl','S'), 1, 3),
        (2, ('sympl','S'), 2, 3),
        (2, ('sympl','K'), 1, 3),
        (2, ('sympl','K'), 2, 3),
        (2, ('orth','S'), 1, 3),
        (2, ('orth','S'), 2, 3),
        (2, ('orth','K'), 1, 3),
        (2, ('orth','K'), 2, 3),
        (2, ('orth','S'), 2, 5),
        (2, ('sympl','K'), 2, 5),
        (3, ('orth','S'), 1, 3),
        (3, ('orth','S'), 1, 5),
        (3, ('orth','K'), 1, 3),
        (3, ('orth','K'), 1, 5),
    ]
    for m, kind, n, p in tests:
        if p <= n:
            print('skip p<=n', m, kind, n, p); continue
        analyze(m, kind, n, p)
