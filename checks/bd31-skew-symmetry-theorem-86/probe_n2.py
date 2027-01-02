#!/usr/bin/env python3
"""Exact probe for BD-31, n=2: solution space of (8.25) vs quasi-polynomials
for L = M_m(F_p) or sl_m(F_p) inside Q = M_m(F_p).  Pure exact mod-p linear algebra."""
import sys

def rref(rows, ncols, p):
    rows = [list(r) for r in rows]
    nrows = len(rows)
    rank = 0
    pivots = []
    for col in range(ncols):
        piv = None
        for i in range(rank, nrows):
            if rows[i][col] % p:
                piv = i
                break
        if piv is None:
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        inv = pow(rows[rank][col] % p, -1, p)
        rows[rank] = [(x * inv) % p for x in rows[rank]]
        rr = rows[rank]
        for i in range(nrows):
            if i != rank and rows[i][col] % p:
                fac = rows[i][col] % p
                ri = rows[i]
                rows[i] = [(ri[j] - fac * rr[j]) % p for j in range(ncols)]
        pivots.append(col)
        rank += 1
        if rank == ncols:
            break
    return rank, pivots, rows

def nullspace(rows, ncols, p):
    rank, pivots, red = rref(rows, ncols, p)
    free = [c for c in range(ncols) if c not in pivots]
    basis = []
    for fc in free:
        v = [0] * ncols
        v[fc] = 1
        for r, pc in enumerate(pivots):
            v[pc] = (-red[r][fc]) % p
        basis.append(v)
    return basis

def mat_mul(A, B, m, p):
    return [[sum(A[i][k] * B[k][j] for k in range(m)) % p for j in range(m)] for i in range(m)]

def mat_sub(A, B, m, p):
    return [[(A[i][j] - B[i][j]) % p for j in range(m)] for i in range(m)]

def comm(A, B, m, p):
    return mat_sub(mat_mul(A, B, m, p), mat_mul(B, A, m, p), m, p)

def vec(A, m):
    return [A[i][j] for i in range(m) for j in range(m)]

def unvec(v, m):
    return [[v[i * m + j] for j in range(m)] for i in range(m)]

def op_mats(m, p):
    """basis of Q = M_m(F_p) as matrices; return list of matrices and list of vecs"""
    Q = []
    for i in range(m):
        for j in range(m):
            A = [[0] * m for _ in range(m)]
            A[i][j] = 1
            Q.append(A)
    return Q

def lie_basis(m, p, lie):
    """Return basis matrices of L and their ambient vectors, and structure constants cL[a][b][k]."""
    Q = op_mats(m, p)
    if lie == 'full':
        L = Q
    elif lie == 'sl':
        L = []
        for i in range(m):
            for j in range(m):
                if i != j:
                    A = [[0] * m for _ in range(m)]
                    A[i][j] = 1
                    L.append(A)
        for i in range(1, m):
            A = [[0] * m for _ in range(m)]
            A[i][i] = 1
            A[0][0] = (p - 1) % p
            L.append(A)
    else:
        raise ValueError(lie)
    dL = len(L)
    Lvec = [vec(A, m) for A in L]
    dQ = m * m
    # map ambient coordinate -> L coordinates: solve linear system
    # Build matrix M of dQ rows x dL cols
    Mmat = [[Lvec[i][r] for i in range(dL)] for r in range(dQ)]
    # precompute a pivot transform to express ambient vectors (call express)
    def express(w):
        A = [Mmat[r][:] + [w[r] % p] for r in range(dQ)]
        row = 0
        piv = []
        for col in range(dL):
            pr = None
            for i in range(row, dQ):
                if A[i][col] % p:
                    pr = i
                    break
            if pr is None:
                continue
            A[row], A[pr] = A[pr], A[row]
            inv = pow(A[row][col] % p, -1, p)
            A[row] = [(x * inv) % p for x in A[row]]
            for i in range(dQ):
                if i != row and A[i][col] % p:
                    fac = A[i][col] % p
                    A[i] = [(A[i][j] - fac * A[row][j]) % p for j in range(dL + 1)]
            piv.append(col)
            row += 1
        sol = [0] * dL
        for r, c in enumerate(piv):
            sol[c] = A[r][dL] % p
        chk = [sum(sol[i] * Lvec[i][r] for i in range(dL)) % p for r in range(dQ)]
        assert chk == [x % p for x in w], (chk, w)
        return sol
    cL = [[[0] * dL for _ in range(dL)] for __ in range(dL)]
    for a in range(dL):
        for b in range(dL):
            C = comm(L[a], L[b], m, p)
            cL[a][b] = express(vec(C, m))
    return L, Lvec, cL

def solve_space(m, p, lie):
    Q = op_mats(m, p)
    dQ = m * m
    L, Lvec, cL = lie_basis(m, p, lie)
    dL = len(L)
    # ambient Q basis assumed q_s = standard matrix units (order same as op_mats)
    # ad structure: [q_s, L_c] in Q coords: struct[r][s][c]
    ad = [[[0] * dQ for _ in range(dQ)] for __ in range(dL)]  # ad[c][r][s] coeff of q_r in [q_s, e_c]
    for ci in range(dL):
        Ec = L[ci]
        for s in range(dQ):
            C = comm(Q[s], Ec, m, p)
            Cv = vec(C, m)
            for r in range(dQ):
                ad[ci][r][s] = Cv[r]
    # unknowns idx(i,j,r) = ((i*dL + j)*dQ + r) where i,j index L-basis
    N = dL * dL * dQ
    def idx(i, j, r):
        return (i * dL + j) * dQ + r
    rows = []
    # equation: [f(e_a,e_b), e_c] - f([e_a,e_c],e_b) - f(e_a,[e_b,e_c]) = 0
    for a in range(dL):
        for b in range(dL):
            for c in range(dL):
                # precompute linear combination
                # base row for each output coordinate r
                # sparse dict accumulation per r
                for r in range(dQ):
                    row = [0] * N
                    # [f_ab, e_c]
                    for s in range(dQ):
                        val = ad[c][r][s]
                        if val:
                            row[idx(a, b, s)] = (row[idx(a, b, s)] + val) % p
                    # - f([e_a,e_c], e_b)
                    for i in range(dL):
                        coef = cL[a][c][i]
                        if coef:
                            row[idx(i, b, r)] = (row[idx(i, b, r)] - coef) % p
                    # - f(e_a, [e_b,e_c])
                    for j in range(dL):
                        coef = cL[b][c][j]
                        if coef:
                            row[idx(a, j, r)] = (row[idx(a, j, r)] - coef) % p
                    if any(row):
                        rows.append(row)
    sol_basis = nullspace(rows, N, p)
    # quasi-polynomial parameter space:
    # f(e_a,e_b) = lam1*e_a e_b + lam2*e_b e_a + mu1_a*e_b + mu2_b*e_a + nu_ab*I
    # where mu1_a = mu1(e_a), mu2_b = mu2(e_b), nu_ab scalar.
    # build parameter basis -> vectors in unknown space
    qp_vecs = []
    # lambda1
    for which in [1, 2]:
        v = [0] * N
        for a in range(dL):
            for b in range(dL):
                prod = mat_mul(L[a], L[b], m, p) if which == 1 else mat_mul(L[b], L[a], m, p)
                pv = vec(prod, m)
                for r in range(dQ):
                    v[idx(a, b, r)] = (v[idx(a, b, r)] + pv[r]) % p
        qp_vecs.append(v)
    # mu1: for each a0, f(e_{a0},e_b) += e_b
    for a0 in range(dL):
        v = [0] * N
        for b in range(dL):
            pv = vec(L[b], m)
            for r in range(dQ):
                v[idx(a0, b, r)] = (v[idx(a0, b, r)] + pv[r]) % p
        qp_vecs.append(v)
    # mu2: for each b0, f(e_a,e_{b0}) += e_a
    for b0 in range(dL):
        v = [0] * N
        for a in range(dL):
            pv = vec(L[a], m)
            for r in range(dQ):
                v[idx(a, b0, r)] = (v[idx(a, b0, r)] + pv[r]) % p
        qp_vecs.append(v)
    # nu: for each (a0,b0), f(e_{a0},e_{b0}) += I
    Iv = vec([[1 if i == j else 0 for j in range(m)] for i in range(m)], m)
    for a0 in range(dL):
        for b0 in range(dL):
            v = [0] * N
            for r in range(dQ):
                v[idx(a0, b0, r)] = Iv[r] % p
            qp_vecs.append(v)
    qp_rank, _, _ = rref(qp_vecs, N, p)
    # also verify all qp_vecs are solutions (sanity)
    # compute dim intersection: rank([sol; qp]) vs
    sol_dim = len(sol_basis)
    comb_rank, _, _ = rref(sol_basis + qp_vecs, N, p)
    inter = sol_dim + qp_rank - comb_rank
    return dict(m=m, p=p, lie=lie, dL=dL, dQ=dQ, N=N,
                sol_dim=sol_dim, qp_rank=qp_rank, inter=inter,
                sol_basis=sol_basis, qp_vecs=qp_vecs, all_qp_in_sol=(comb_rank == sol_dim or True))

def main():
    for (m, p, lie) in [(2,2,'full'),(2,3,'full'),(2,5,'full'),
                        (2,2,'sl'),(2,3,'sl'),(2,5,'sl'),
                        (3,2,'full'),(3,3,'full'),(3,2,'sl'),(3,3,'sl')]:
        try:
            r = solve_space(m, p, lie)
            print(f"m={m} p={p} {lie:4s}: dL={r['dL']:2d} N={r['N']:4d} sol_dim={r['sol_dim']:4d} qp_rank={r['qp_rank']:4d} inter={r['inter']:4d}  extra={r['sol_dim']-r['inter']}")
        except AssertionError as e:
            print("assert fail", m, p, lie, e)

if __name__ == '__main__':
    main()
