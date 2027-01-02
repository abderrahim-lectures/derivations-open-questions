#!/usr/bin/env python3
"""
Exact verification / dimension computation for the two functional identities
in Bresar ZPD book Section 9.3:

(a) symmetric bilinear B on A=M_n(F) with [B(x,x),x]=0 for all x;
    compare the dimension of the solution space (in char != 2, where B is
    determined by its diagonal) with the parametrized family
      B(x,x) = lambda x^2 + mu(x) x + nu(x,x) 1.

(b) skew-symmetric bilinear B: A x A -> A with
      J(x,y,z) := [B(x,y),z] + [B(z,x),y] + [B(y,z),x] = 0
    for all x,y,z;
    compare the solution space with the parametrized family
      B(x,y) = lambda[x,y] + mu(x)y - mu(y)x + nu(x,y) 1.

All exact over F_p.  Polynomial identities are expanded coefficient-wise
(not merely evaluated at field points), so small characteristics are handled
correctly.  No randomness, no floats.
"""
import sys
from itertools import combinations_with_replacement, combinations

def mat_mul(A, B, n, p):
    return tuple(tuple(sum(A[i][k]*B[k][j] for k in range(n)) % p for j in range(n)) for i in range(n))

def mat_add(A, B, n, p):
    return tuple(tuple((A[i][j]+B[i][j]) % p for j in range(n)) for i in range(n))

def mat_sub(A, B, n, p):
    return tuple(tuple((A[i][j]-B[i][j]) % p for j in range(n)) for i in range(n))

def mat_scale(c, A, n, p):
    return tuple(tuple((c*A[i][j]) % p for j in range(n)) for i in range(n))

def unit(n, i, j):
    return tuple(tuple(1 if (a == i and b == j) else 0 for b in range(n)) for a in range(n))

def ident(n):
    return tuple(tuple(1 if a == b else 0 for b in range(n)) for a in range(n))

def flatten(A, n):
    return tuple(A[i][j] for i in range(n) for j in range(n))

def rank_left_nullity(maps, p):
    """maps: list of m vectors length D.  Return (rank, nullity, ker_basis)."""
    m = len(maps)
    if m == 0: return 0, 0, []
    D = len(maps[0])
    rows = [list(maps[k]) + [1 if j == k else 0 for j in range(m)] for k in range(m)]
    ncols = D + m
    rank = 0
    for col in range(D):
        piv = None
        for r in range(rank, m):
            if rows[r][col] % p:
                piv = r; break
        if piv is None: continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        inv = pow(rows[rank][col] % p, p-2, p)
        pr = rows[rank]
        for c in range(col, ncols): pr[c] = (pr[c]*inv) % p
        for r in range(m):
            if r != rank and rows[r][col] % p:
                f = rows[r][col] % p; rr = rows[r]
                for c in range(col, ncols): rr[c] = (rr[c] - f*pr[c]) % p
        rank += 1
        if rank == m: break
    ker = [tuple(rows[r][D+j] % p for j in range(m)) for r in range(rank, m)]
    return rank, len(ker), ker

# ---------------- FI(a) ----------------
def fi_a(n, p, verbose=True):
    """
    Unknown: homogeneous quadratic map Q: A -> A, Q(x)=B(x,x) for a symmetric
    bilinear B.  In char != 2 the map B <-> Q is a linear bijection, so the
    dimension of the solution space in Q equals that for symmetric B.
    Unknown coordinates: Q_{ab} in A for each pair a<=b (a,b flatten indices),
    i.e. #pairs * n^2 scalars.
    Condition: P(x) := [Q(x), x] = Q(x)x - x Q(x) = 0 as a formal cubic
    polynomial identity (all monomial coefficients checked).
    Compare with Q(x)=lambda x^2 + mu(x)x + nu(x,x) 1.
    """
    n2 = n*n
    B = [unit(n, i, j) for i in range(n) for j in range(n)]
    prods = {(a,b): mat_mul(B[a], B[b], n, p) for a in range(n2) for b in range(n2)}
    pairs = [(a,b) for a in range(n2) for b in range(a, n2)]
    monomials = list(combinations_with_replacement(range(n2), 3))
    midx = {m: i for i, m in enumerate(monomials)}
    D = len(monomials) * n2

    def qpoly_to_Pvec(Qpoly):
        """Qpoly: dict (a,b) sorted -> matrix.  Return P=Qx-xQ in D coords."""
        vec = [0]*D
        for (a,b), M in Qpoly.items():
            for r in range(n2):
                key = tuple(sorted((a,b,r)))
                base = midx[key]*n2
                Mm = mat_mul(M, B[r], n, p)
                MB = mat_mul(B[r], M, n, p)
                for i in range(n):
                    for j in range(n):
                        vec[base + i*n + j] = (vec[base + i*n + j] + Mm[i][j] - MB[i][j]) % p
        return tuple(vec)

    # Unknown basis: Q_{ab} = E_k
    maps = []
    names = []
    for (a,b) in pairs:
        for k in range(n2):
            M = unit(n, k//n, k%n)
            maps.append(qpoly_to_Pvec({(a,b): M}))
            names.append((a,b,k))
    rank_eq, dim_sol, ker_sol = rank_left_nullity(maps, p)
    # Parametrized family in Q-coordinate space (#pairs * n2)
    def qpoly_to_Qvec(Qpoly):
        v = []
        for (a,b) in pairs:
            M = Qpoly.get((a,b), [[0]*n for _ in range(n)])
            for i in range(n):
                for j in range(n):
                    v.append(M[i][j] % p)
        return tuple(v)
    # lambda: x^2
    Qx2 = {}
    for r in range(n2):
        for s_ in range(n2):
            key = tuple(sorted((r,s_)))
            if key not in Qx2: Qx2[key] = [[0]*n for _ in range(n)]
            for i in range(n):
                for j in range(n):
                    Qx2[key][i][j] = (Qx2[key][i][j] + prods[(r,s_)][i][j]) % p
    pmaps = [qpoly_to_Qvec(Qx2)]
    # mu_r: Q = x_r * x = sum_s x_r x_s B[s]
    for r in range(n2):
        Qmu = {}
        for s_ in range(n2):
            key = tuple(sorted((r,s_)))
            if key not in Qmu: Qmu[key] = [[0]*n for _ in range(n)]
            for i in range(n):
                for j in range(n):
                    Qmu[key][i][j] = (Qmu[key][i][j] + B[s_][i][j]) % p
        pmaps.append(qpoly_to_Qvec(Qmu))
    # nu symmetric: Q = nu(x,x) I, basis nu_{a,b}: monomial (a,b) coeff 1 (a=a) or 2 (a<b)
    for (a,b) in pairs:
        c = 1 if a == b else 2 % p
        pmaps.append(qpoly_to_Qvec({(a,b): mat_scale(c % p, ident(n), n, p)}))
    prank, pnull, pker = rank_left_nullity(pmaps, p)
    if verbose:
        # verify parametrized Qs satisfy P=0
        ok = True
        # reconstruct Qpoly from vector and test via qpoly_to_Pvec
        for v in pmaps:
            Qp = {}
            for pi,(a,b) in enumerate(pairs):
                M = [[0]*n for _ in range(n)]
                for i in range(n):
                    for j in range(n):
                        M[i][j] = v[pi*n2 + i*n + j] % p
                Qp[(a,b)] = M
            if any(x % p for x in qpoly_to_Pvec(Qp)):
                ok = False; break
        print(f"FI(a) n={n} p={p}: dim solution(Q)={dim_sol}, parametrized family dim={prank}, param nullity={pnull}, P(param)=0: {ok}, rank eqs={rank_eq}, unknown dim={len(maps)}, D={D}")
    return dim_sol, prank, pnull, rank_eq

def poly_commutator_zero(Qpoly, n, p):
    """Check [Qpoly(x), x] == 0 as formal cubic polynomial.
    Qpoly: dict (a,b) sorted -> matrix. Returns True if zero."""
    n2 = n*n
    B = [unit(n, i, j) for i in range(n) for j in range(n)]
    polys = {}
    for (a,b), M in Qpoly.items():
        for r in range(n2):
            key = tuple(sorted((a,b,r)))
            if key not in polys: polys[key] = [[0]*n for _ in range(n)]
            Mm = mat_mul(M, B[r], n, p)
            MB = mat_mul(B[r], M, n, p)
            for i in range(n):
                for j in range(n):
                    polys[key][i][j] = (polys[key][i][j] + Mm[i][j] - MB[i][j]) % p
    return all(all(v % p == 0 for row in M for v in row) for M in polys.values())

# ---------------- FI(b) ----------------
def fi_b(n, p, verbose=True):
    """
    Skew bilinear B: A x A -> A.  Unknowns B_{ab}^{k} for a<b, target basis k.
    Jacobi trilinear alternating identity checked on triples a<b<c (sufficient
    because J is alternating trilinear).
    Compute:
      - dim of full skew-symmetric bilinear space,
      - dim of the Jacobi solution space,
      - dim of the parametrized family
            B(x,y) = lambda[x,y] + mu(x)y - mu(y)x + nu(x,y) 1,
      - verify every parametrized B satisfies J=0.
    """
    n2 = n*n
    B = [unit(n, i, j) for i in range(n) for j in range(n)]
    prods = {(a,b): mat_mul(B[a], B[b], n, p) for a in range(n2) for b in range(n2)}
    comm = {(a,b): mat_sub(prods[(a,b)], prods[(b,a)], n, p) for a in range(n2) for b in range(n2)}
    pairs_in = [(a,b) for a in range(n2) for b in range(a+1, n2)]
    unk = [(a,b,k) for (a,b) in pairs_in for k in range(n2)]
    unkidx = {u:i for i,u in enumerate(unk)}
    triples = list(combinations(range(n2), 3))
    rowkeys = [(tr, d) for tr in triples for d in range(n2)]
    D = len(rowkeys)
    rowidx = {rk:i for i,rk in enumerate(rowkeys)}

    def Bval_from_coords(coords, u, v):
        """B(E_u,E_v) from a coordinate vector over unk."""
        if u < v:
            base_unknowns = [(u,v,k) for k in range(n2)]
            vals = [coords[unkidx[(u,v,k)]] for k in range(n2)]
        elif u > v:
            base_unknowns = [(v,u,k) for k in range(n2)]
            vals = [(-coords[unkidx[(v,u,k)]]) % p for k in range(n2)]
        else:
            vals = [0]*n2
        M = [[0]*n for _ in range(n)]
        for k,val in enumerate(vals):
            Bk = B[k]
            for i in range(n):
                for j in range(n):
                    M[i][j] = (M[i][j] + val*Bk[i][j]) % p
        return tuple(tuple(row) for row in M)

    def jacobi_residual(coords):
        vec = [0]*D
        for (x,y,z) in triples:
            Bxy = Bval_from_coords(coords, x, y)
            Bzx = Bval_from_coords(coords, z, x)
            Byz = Bval_from_coords(coords, y, z)
            J = mat_add(mat_add(
                mat_sub(mat_mul(Bxy, B[z], n,p), mat_mul(B[z], Bxy, n,p), n,p),
                mat_sub(mat_mul(Bzx, B[y], n,p), mat_mul(B[y], Bzx, n,p), n,p), n,p),
                mat_sub(mat_mul(Byz, B[x], n,p), mat_mul(B[x], Byz, n,p), n,p), n,p)
            flat = flatten(J, n)
            base = rowidx[((x,y,z),0)]
            for d in range(n2): vec[base+d] = flat[d] % p
        return tuple(vec)

    # Equation map: each unknown -> J residual
    maps = []
    for ui,(a,b,k) in enumerate(unk):
        coords = [0]*len(unk); coords[ui] = 1
        maps.append(jacobi_residual(coords))
    rank_eq, nullity_sol, ker_sol = rank_left_nullity(maps, p)

    # Parametrized family coords in unknown space
    pmaps = []
    # lambda: [x,y]
    coords = [0]*len(unk)
    for (a,b) in pairs_in:
        C = comm[(a,b)]
        for k in range(n2):
            coords[unkidx[(a,b,k)]] = C[k//n][k%n] % p
    pmaps.append(tuple(coords))
    # mu_r: x_r y - y_r x
    for r in range(n2):
        coords = [0]*len(unk)
        for (a,b) in pairs_in:
            val = [[0]*n for _ in range(n)]
            for i in range(n):
                for j in range(n):
                    t = (B[b][i][j] if a==r else 0) - (B[a][i][j] if b==r else 0)
                    val[i][j] = t % p
            for k in range(n2):
                coords[unkidx[(a,b,k)]] = val[k//n][k%n] % p
        pmaps.append(tuple(coords))
    # nu_{ab}: nu(x,y) I with nu(E_a,E_b)=1 for a<b
    for (a,b) in pairs_in:
        coords = [0]*len(unk)
        Iflat = flatten(ident(n), n)
        for k in range(n2):
            coords[unkidx[(a,b,k)]] = Iflat[k] % p
        pmaps.append(tuple(coords))
    prank, pnull, pker = rank_left_nullity(pmaps, p)
    # subfamily without mu: pmaps[0] (lambda) and last C(n2,2) maps (nu)
    nonmu = [pmaps[0]] + pmaps[1+n2:]
    nrank, nnull, nker = rank_left_nullity(nonmu, p)
    if verbose:
        # verify every parametrized basis vector is in Jacobi solution space
        ok = True
        for v in pmaps:
            if any(x % p for x in jacobi_residual(list(v))):
                ok = False; break
        ok_nomu = True
        for v in nonmu:
            if any(x % p for x in jacobi_residual(list(v))):
                ok_nomu = False; break
        print(f"FI(b) n={n} p={p}: total skew dim={len(unk)}, dim Jacobi-space={nullity_sol}, dim full family(A,mu,nu)={prank}, dim (lambda,nu) family={nrank}, P(params)=0 full: {ok}, (lambda,nu) in kernel: {ok_nomu}, param nullity={pnull}, rank eqs={rank_eq}")
    return nullity_sol, prank, pnull, len(unk)

if __name__ == "__main__":
    for n in (2,3):
        for p in (3,5):
            fi_a(n,p)
    for n in (2,3):
        for p in (2,3,5):
            fi_b(n,p)
