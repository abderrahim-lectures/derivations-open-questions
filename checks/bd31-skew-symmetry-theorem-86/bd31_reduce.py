#!/usr/bin/env python3
"""Reduced exact solver for BD-31, n=2, L = Q = M_m(F_p).
Condition (E): [f(x,y),z] = f([x,z],y) + f(x,[y,z]).
Equivalently with Phi(b)(a) = f(a,b):  Phi([a,b]) = [ad_a, Phi(b)]  (ad_a(u)=[a,u]).
We parametrize Phi(y) and Phi(w_j) for a basis of the centralizer of y, using
Phi([z,y]) = [ad_z, Phi(y)], then impose all equations exactly.
"""
import sys, time
import numpy as np

def mat_mul_mod(A, B, p):
    return (A @ B) % p

def rref_mod(A, p):
    A = np.array(A, dtype=np.int64) % p
    m, n = A.shape
    rank = 0
    pivots = []
    for col in range(n):
        nz = np.nonzero(A[rank:, col])[0]
        if len(nz) == 0:
            continue
        piv = rank + int(nz[0])
        if piv != rank:
            tmp = A[rank].copy(); A[rank] = A[piv]; A[piv] = tmp
        inv = pow(int(A[rank, col]), -1, p)
        if inv != 1:
            A[rank] = (A[rank] * inv) % p
        prow = A[rank].copy()
        mask = A[:, col] != 0
        mask[rank] = False
        if np.any(mask):
            fac = A[mask, col].copy()
            A[mask] = (A[mask] - np.outer(fac, prow)) % p
        pivots.append(col)
        rank += 1
        if rank == m:
            break
    return rank, pivots, A

def nullspace_mod(A, p):
    A = np.array(A, dtype=np.int64) % p
    m, n = A.shape
    rank, pivots, R = rref_mod(A, p)
    free = [c for c in range(n) if c not in pivots]
    basis = []
    for fc in free:
        v = np.zeros(n, dtype=np.int64)
        v[fc] = 1
        for r, pc in enumerate(pivots):
            v[pc] = (-R[r, fc]) % p
        basis.append(v)
    return basis

def inverse_mod(M, p):
    n = M.shape[0]
    rank0, _, _ = rref_mod(M % p, p)
    assert rank0 == n
    A = np.concatenate([M % p, np.eye(n, dtype=np.int64)], axis=1)
    rank, piv, R = rref_mod(A, p)
    assert rank == n
    return R[:, n:] % p

def mat_comm(X, Y, p):
    return (X @ Y - Y @ X) % p

def build_gl(m, p):
    """Basis of Q = M_m(F_p): standard matrix units E_ij, list of m x m matrices."""
    B = []
    for i in range(m):
        for j in range(m):
            A = np.zeros((m, m), dtype=np.int64)
            A[i, j] = 1
            B.append(A)
    return B

def coords_in_basis(V, basis_matrices, p):
    """Express matrix V in the basis (assumed full M_m standard units order). For standard units:
    V[i,j] is the coefficient of E_ij."""
    return np.array([V[i, j] for i in range(V.shape[0]) for j in range(V.shape[1])], dtype=np.int64) % p

def from_coords(v, m):
    return np.array(v, dtype=np.int64).reshape(m, m) % 1  # placeholder

def structure_constants(B, m, p):
    d = len(B)
    # product and commutator coords in standard unit basis
    cL = np.zeros((d, d, d), dtype=np.int64)
    for a in range(d):
        for b in range(d):
            C = mat_comm(B[a], B[b], p)
            cL[a, b] = coords_in_basis(C, B, p)
    return cL

def ad_matrices(B, cL, d, p):
    """M_a: matrix of u -> [B_a, u] in basis B; columns j = coords [B_a, B_j] = cL[a,j]."""
    M = np.zeros((d, d, d), dtype=np.int64)  # M[a] is d x d
    for a in range(d):
        M[a] = cL[a].T  # columns j = cL[a,j]; cL[a] has rows j, cols k -> transpose gives [k,j]
    return M

def centralizer_constraints(Ad, d, p):
    """Ad is a single d x d matrix (operator). Unknown A (d x d). Equations [Ad, A]=0.
    Return matrix rows (d^2 equations x d^2 unknowns), unknown index (r,c) -> r*d+c."""
    rows = []
    for j in range(d):
        for r in range(d):
            row = np.zeros(d * d, dtype=np.int64)
            # (Ad A)[r,j] = sum_s Ad[r,s] A[s,j]
            for s in range(d):
                val = Ad[r, s] % p
                if val:
                    row[s * d + j] = (row[s * d + j] + val) % p
            # (A Ad)[r,j] = sum_s A[r,s] Ad[s,j]
            for s in range(d):
                val = Ad[s, j] % p
                if val:
                    row[r * d + s] = (row[r * d + s] - val) % p
            if np.any(row):
                rows.append(row)
    return np.array(rows, dtype=np.int64).reshape(-1, d * d) % p

def centralizer_basis(Ad_list, d, p):
    """Basis of {A in M_d(F_p): [Ad,A]=0 for all Ad in Ad_list}. Returns list of d x d matrices."""
    allrows = []
    for Ad in Ad_list:
        allrows.append(centralizer_constraints(Ad, d, p))
    if allrows:
        R = np.concatenate(allrows, axis=0) % p
    else:
        R = np.zeros((0, d * d), dtype=np.int64)
    ns = nullspace_mod(R, p)
    return [v.reshape(d, d) % p for v in ns]

def solve_case(m, p, verbose=True):
    t0 = time.time()
    B = build_gl(m, p)
    d = len(B)
    cL = structure_constants(B, m, p)
    M = ad_matrices(B, cL, d, p)  # M[a][k,j] = coeff of B_k in [B_a,B_j]
    # choose a regular element y: try to find an element whose centralizer dim is minimal (hopefully m)
    best = None
    # candidates: companion matrices for polys x^m + ... and diagonal if possible
    cand = []
    # companion matrix of t^m + c_{m-1} t^{m-1}+...+c0
    import itertools
    max_tries = min(p ** m, 60)
    tried = 0
    for coeffs in itertools.product(range(p), repeat=m):
        # companion matrix
        Y = np.zeros((m, m), dtype=np.int64)
        for i in range(m - 1):
            Y[i + 1, i] = 1
        for i in range(m):
            Y[i, m - 1] = (-coeffs[i]) % p
        # make sure minimal polynomial has degree m: check centralizer dim via rank of [.,Y]
        cand.append(Y)
        tried += 1
        if tried >= max_tries:
            break
    for Y in cand:
        # adYminus: u -> [u,Y]
        Nmat = np.zeros((d, d), dtype=np.int64)
        for j in range(d):
            C = mat_comm(B[j], Y, p)
            Nmat[:, j] = coords_in_basis(C, B, p)
        # rank and pivot columns of Nmat
        rk, pc, _ = rref_mod(Nmat.copy(), p)
        ns = nullspace_mod(Nmat, p)  # kernel of Nmat: vectors z with Nmat z = 0
        k = len(ns)
        # check [image basis U | kernel basis W] invertible
        Ptest = np.zeros((d, d), dtype=np.int64)
        Ptest[:, :rk] = Nmat[:, pc] % p
        for j in range(k):
            Ptest[:, rk + j] = ns[j] % p
        rkP, _, _ = rref_mod(Ptest, p)
        if rkP != d:
            continue
        if best is None or k < best[0]:
            best = (k, Y, Nmat, ns)
        if best[0] == m:
            # cannot get centralizer dimension below m for a cyclic element; m is the minimum possible here
            break
    k, Y, Nmat, Wbasis = best  # Wbasis: list of coordinate vectors w_j (length d) with [w_j,Y]=0
    if verbose:
        print(f"[m={m} p={p}] d={d} chosen y centralizer dim k={k} (elapsed {time.time()-t0:.1f}s)", flush=True)
    # image basis of Nmat: pick pivot columns of Nmat (column space basis)
    # use RREF of Nmat to find pivot columns
    rank, pivots, R = rref_mod(Nmat.T, p)  # rank of Nmat = rank Nmat.T; pivot columns of Nmat = pivot columns of Nmat.T? 
    # RREF of Nmat.T has pivots in rows corresponding to columns of Nmat
    # Better: find independent columns of Nmat by RREF of Nmat itself: pivot columns
    rank2, pivcols, _ = rref_mod(Nmat.copy(), p)
    # Wait rref_mod operates on rows; pivot columns of Nmat = pivot columns from row elimination of Nmat.
    Ucols = list(pivcols)
    r = len(Ucols)
    U = Nmat[:, Ucols] % p  # d x r, columns are u_i = [z_i, Y] with z_i = basis vector B_{Ucols[i]}? No: columns of Nmat are Nmat e_j = [B_j,Y]; so z_i = e_{Ucols[i]}.
    # Express every basis vector e_b in coordinates of [U | W]:
    P = np.zeros((d, d), dtype=np.int64)
    P[:, :r] = U
    for j in range(k):
        P[:, r + j] = Wbasis[j] % p
    try:
        Pinv = inverse_mod(P, p)  # columns? P * coeff = e_b, coeff = Pinv @ e_b
    except AssertionError:
        print("P not invertible! rank", np.linalg.matrix_rank(P), "r+k", r + k, "d", d)
        raise
    # ad_{z_i} matrices: z_i = standard basis vector e_{Ucols[i]}
    ad_zi = [M[idx] for idx in Ucols]
    # V0: A_y in centralizer of ad_w for all w in Wbasis, where ad_w = sum_i w_i M[i]
    AdW = []
    for w in Wbasis:
        Aw = np.zeros((d, d), dtype=np.int64)
        for i in range(d):
            if w[i]:
                Aw = (Aw + int(w[i]) * M[i]) % p
        AdW.append(Aw)
    C0 = centralizer_basis(AdW, d, p)  # basis of possible A_y
    C1 = centralizer_basis([Nmat], d, p)  # Watch: ad_Y matrix is M[?] not Nmat: Nmat = -ad_Y, centralizer same
    c0 = len(C0); c1 = len(C1)
    D = c0 + k * c1
    if verbose:
        print(f"[m={m} p={p}] r={r} k={k} c0={c0} c1={c1} params D={D} (elapsed {time.time()-t0:.1f}s)", flush=True)
    # Now for each parameter build Phi matrices A_b and residuals.
    # Parameter basis vectors: e_i for i<c0 -> A_y = C0[i]; for j=1..k, l=0..c1-1 -> A_{Wbasis[j-1]} = C1[l].
    # We'll compute residual vector of length d^4 per parameter: for all a,b (d^2) residual matrix (d^2 entries).
    # Precompute [ad_z, A_y] linear maps from A_y -> matrix: for each z_i, operator T_i(A)=M[zi]A - A M[zi].
    Dlist = D
    # For a given A_y and list Aw, compute all A_b:
    # coeff[b] = Pinv[:, b] give lambda_i (first r), mu_j (next k)
    def build_A_all(Ay, Aw_list):
        A_all = []
        for b in range(d):
            coeff = Pinv[:, b] % p
            Ab = np.zeros((d, d), dtype=np.int64)
            for ii in range(r):
                lam = int(coeff[ii])
                if lam:
                    T = mat_comm(Ad_z[ii], Ay, p)
                    Ab = (Ab + lam * T) % p
            for jj in range(k):
                mu = int(coeff[r + jj])
                if mu:
                    Ab = (Ab + mu * Aw_list[jj]) % p
            A_all.append(Ab)
        return A_all
    Ad_z = ad_zi
    ycoords = coords_in_basis(Y, B, p)
    # residuals: for each a,b: sum_l cL[a,b,l] A_all[l] - [M[a], A_all[b]], plus consistency sum_b y_b A_all[b] = A_y
    def residual_vec(A_all, Ay):
        out = np.zeros(d * d * d * d + d * d, dtype=np.int64)
        pos = 0
        for a in range(d):
            for b in range(d):
                lhs = np.zeros((d, d), dtype=np.int64)
                for l in range(d):
                    coef = int(cL[a, b, l])
                    if coef:
                        lhs = (lhs + coef * A_all[l]) % p
                rhs = mat_comm(M[a], A_all[b], p)
                res = (lhs - rhs) % p
                out[pos:pos + d * d] = res.reshape(-1) % p
                pos += d * d
        cons = np.zeros((d, d), dtype=np.int64)
        for b in range(d):
            coef = int(ycoords[b])
            if coef:
                cons = (cons + coef * A_all[b]) % p
        cons = (cons - Ay) % p
        out[pos:pos + d * d] = cons.reshape(-1) % p
        return out
    # Build residuals for each parameter basis (store only as needed adaptively? D ~ 100-200, Mvec=d^4=65536 -> 200x65536 int16 ~ 26MB)
    resid_rows = []
    # base parameters for Ay
    for i0 in range(c0):
        Ay = C0[i0]
        Aw_list = [np.zeros((d, d), dtype=np.int64) for _ in range(k)]
        A_all = build_A_all(Ay, Aw_list)
        resid_rows.append(residual_vec(A_all, Ay))
    for j0 in range(k):
        for l0 in range(c1):
            Ay = np.zeros((d, d), dtype=np.int64)
            Aw_list = [np.zeros((d, d), dtype=np.int64) for _ in range(k)]
            Aw_list[j0] = C1[l0]
            A_all = build_A_all(Ay, Aw_list)
            resid_rows.append(residual_vec(A_all, Ay))
    Rmat = np.array(resid_rows, dtype=np.int16) % p  # D x Mvec
    Rmat = Rmat.astype(np.int64) % p
    if verbose:
        print(f"[m={m} p={p}] residuals built D={D}, Mvec={Rmat.shape[1]} (elapsed {time.time()-t0:.1f}s)", flush=True)
    # Adaptive exact left nullspace of Rmat: find alpha in F_p^D with alpha^T Rmat = 0.
    # Start with a set S of columns. Iterate: compute kernel of Rmat[:,S]^T? We want alpha with Rmat[:,S]^T alpha = 0.
    # That's nullspace of matrix Rmat[:,S]^T of shape (|S|, D).
    S = list(range(min(Rmat.shape[1], max(2 * D + 10, 50))))
    for it in range(D + 5):
        sub = Rmat[:, S].T  # |S| x D
        ker = nullspace_mod(sub, p)  # list of alpha (length D)
        # check each ker vector on full Rmat
        bad_col = None
        for alpha in ker:
            full = (alpha @ Rmat) % p  # length Mvec, computation in int64
            nz = np.nonzero(full)[0]
            if len(nz) > 0:
                # add first nonzero column not already in S
                for cidx in nz:
                    if int(cidx) not in S:
                        bad_col = int(cidx)
                        break
                if bad_col is not None:
                    break
        if bad_col is None:
            # verified all kernel vectors on full residual
            sol_dim = len(ker)
            if verbose:
                print(f"[m={m} p={p}] sol_dim={sol_dim} (params D={D}, it={it}, elapsed {time.time()-t0:.1f}s)", flush=True)
            return dict(m=m, p=p, d=d, k=k, c0=c0, c1=c1, D=D, sol_dim=sol_dim,
                        ker=ker, Rmat=Rmat, C0=C0, C1=C1, Pinv=Pinv, cL=cL, M=M, r=r, Ucols=Ucols, Wbasis=Wbasis, B=B)
        S.append(bad_col)
        if verbose:
            print(f"[m={m} p={p}] it={it} added column {bad_col}, S size {len(S)}", flush=True)
    raise RuntimeError("adaptive kernel did not converge")

if __name__ == '__main__':
    for (m, p) in [(2, 2), (2, 3), (2, 5), (3, 2), (3, 3), (3, 5)]:
        r = solve_case(m, p)
        print(f"RESULT m={m} p={p} sol_dim={r['sol_dim']} (d={r['d']}, k={r['k']}, c0={r['c0']}, c1={r['c1']}, D={r['D']})", flush=True)
