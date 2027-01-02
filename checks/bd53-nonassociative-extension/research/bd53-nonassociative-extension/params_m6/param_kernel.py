#!/usr/bin/env python3
"""
Exact finite-field linear algebra for the parameter kernels of Bresar's
Section 9.3 normal forms on M_n(F_p).

Families:
  K_sym  : (alpha, tau, sigma) -> alpha(xy+yx) + tau(x)y + tau(y)x + sigma(x,y)I
  T916   : (S, alpha, tau, sigma) -> S([x,y]) + K_sym(x,y)
  T917   : (lambda, gamma) -> lambda*[x,y] + gamma([x,y]) I
  C920   : (alpha1, alpha2, tau, sigma, delta) ->
              alpha1 xy + alpha2 yx + tau(x)y + tau(y)x + sigma(x,y)I + delta([x,y])I

All arithmetic is exact mod p (p prime).  No randomness, no floating point.
The evaluation of a bilinear map on all pairs of basis elements determines it.
"""
import sys

def pmod(x, p):
    return x % p

def mat_mul(A, B, n, p):
    return tuple(
        tuple(sum(A[i][k] * B[k][j] for k in range(n)) % p for j in range(n))
        for i in range(n)
    )

def mat_add(A, B, n, p):
    return tuple(tuple((A[i][j] + B[i][j]) % p for j in range(n)) for i in range(n))

def mat_sub(A, B, n, p):
    return tuple(tuple((A[i][j] - B[i][j]) % p for j in range(n)) for i in range(n))

def mat_scale(c, A, n, p):
    return tuple(tuple((c * A[i][j]) % p for j in range(n)) for i in range(n))

def zero_mat(n):
    return tuple(tuple(0 for _ in range(n)) for _ in range(n))

def unit(n, i, j):
    return tuple(tuple(1 if (a == i and b == j) else 0 for b in range(n)) for a in range(n))

def ident(n):
    return tuple(tuple(1 if (a == b) else 0 for b in range(n)) for a in range(n))

def flatten(A, n):
    return tuple(A[i][j] for i in range(n) for j in range(n))

def basis_mats(n):
    """All matrix units in lexicographic (i,j) order."""
    return [unit(n, i, j) for i in range(n) for j in range(n)]

def sl_basis(n, p):
    """Basis of trace-zero n x n matrices: E_ij (i!=j) and E_ii - E_nn (i<n)."""
    out = []
    for i in range(n):
        for j in range(n):
            if i != j:
                out.append(unit(n, i, j))
    for i in range(n - 1):
        out.append(mat_sub(unit(n, i, i), unit(n, n - 1, n - 1), n, p))
    assert len(out) == n * n - 1
    return out

def express_in_basis(z, basis, n, p):
    """Express matrix z in list basis (assumed an independent spanning set
    of sl_n).  Uses the known coordinate shape: off-diagonal entries are
    read directly; diagonal entries solve the trace constraint.
    Returns coefficients in the same order as sl_basis."""
    # order: all off-diagonal (i,j) lex, then diagonal differences E_ii-E_{n-1,n-1}
    coeffs = []
    for i in range(n):
        for j in range(n):
            if i != j:
                coeffs.append(z[i][j] % p)
    return tuple(coeffs)

def trace(A, n, p):
    return sum(A[i][i] for i in range(n)) % p

# ---------- modular Gaussian elimination ----------
def rank_mod_rows(rows, ncols, p):
    """Rank of a list of dense rows (lists of ints) over F_p."""
    rows = [list(r) for r in rows]
    rank = 0
    nrows = len(rows)
    for col in range(ncols):
        piv = None
        for r in range(rank, nrows):
            if rows[r][col] % p:
                piv = r
                break
        if piv is None:
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        inv = pow(rows[rank][col] % p, p - 2, p)
        pr = rows[rank]
        for c in range(col, ncols):
            pr[c] = (pr[c] * inv) % p
        for r in range(nrows):
            if r != rank and rows[r][col] % p:
                f = rows[r][col] % p
                rr = rows[r]
                for c in range(col, ncols):
                    rr[c] = (rr[c] - f * pr[c]) % p
        rank += 1
        if rank == nrows:
            break
    return rank

def nullspace_from_param_maps(maps, p):
    """
    maps: list of m vectors (tuples of length D) over F_p; a parameter vector c
    gives the map sum_k c_k maps[k].  Returns (rank, nullity, kernel basis in
    parameter coordinates).

    Computes the LEFT nullspace {c in F_p^m : sum_k c_k maps[k] = 0} by row
    reducing the m x D matrix (rows = maps) while tracking row combinations
    through an augmented identity block.
    """
    m = len(maps)
    if m == 0:
        return 0, 0, []
    D = len(maps[0])
    rows = [list(maps[k]) + [1 if j == k else 0 for j in range(m)] for k in range(m)]
    ncols = D + m
    rank = 0
    for col in range(D):
        piv = None
        for r in range(rank, m):
            if rows[r][col] % p:
                piv = r
                break
        if piv is None:
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        inv = pow(rows[rank][col] % p, p - 2, p)
        pr = rows[rank]
        for c in range(col, ncols):
            pr[c] = (pr[c] * inv) % p
        for r in range(m):
            if r != rank and rows[r][col] % p:
                f = rows[r][col] % p
                rr = rows[r]
                for c in range(col, ncols):
                    rr[c] = (rr[c] - f * pr[c]) % p
        rank += 1
        if rank == m:
            break
    ker = []
    for r in range(rank, m):
        assert all(rows[r][c] % p == 0 for c in range(D))
        ker.append(tuple(rows[r][D + j] % p for j in range(m)))
    return rank, len(ker), ker


def evaluate_family(n, p, family):
    """
    Returns (maps, param_names) where maps[k] is the flattened output of the
    k-th parameter basis map over all ordered pairs of matrix units.
    """
    B = basis_mats(n)  # ordered list length n^2
    nb = len(B)
    Dmat = n * n  # dim M_n
    # For each ordered pair (a,b) of basis matrices, output vector length n^2.
    pairs = [(a, b) for a in range(nb) for b in range(nb)]

    # Precompute products and commutators for basis pairs
    prod = {}
    for a in range(nb):
        for b in range(nb):
            prod[(a, b)] = mat_mul(B[a], B[b], n, p)

    # Flatten helper for matrices on each pair
    def out_vec_of_mat(M):
        return flatten(M, n)

    # parameter basis maps: list of (name, function returning matrix per pair)
    params = []

    if family in ("K_sym", "T916", "C920"):
        # alpha or alpha1/alpha2
        if family == "C920":
            for idx, label in ((0, "alpha1"), (1, "alpha2")):
                params.append((label, lambda a, b, idx=idx: prod[(a, b)] if idx == 0 else prod[(b, a)]))
        else:
            params.append(("alpha", lambda a, b: mat_add(prod[(a, b)], prod[(b, a)], n, p)))
        # tau(x)y and tau(y)x : tau basis functional = coordinate extraction x[i][j]
        # Note tau(x) is scalar; for basis functional tau_{kl}(x)=x[k][l].
        # Then tau(x)y = x[k][l] * y. To keep linear in x,y, on pair (B[a],B[b]):
        # tau(B[a]) is 1 if B[a]=E_kl else 0, times B[b].
        # Similarly tau(y)x.
        for k in range(n):
            for l in range(n):
                # basis functional tau_{kl}
                # value on E_{k,l} is 1; else 0
                def mk(k=k, l=l):
                    def f(a, b):
                        # tau(B[a])*B[b] + tau(B[b])*B[a]
                        va = 1 if (k == (a // n) and l == (a % n)) else 0
                        vb = 1 if (k == (b // n) and l == (b % n)) else 0
                        M1 = mat_scale(va, B[b], n, p) if va else zero_mat(n)
                        M2 = mat_scale(vb, B[a], n, p) if vb else zero_mat(n)
                        return mat_add(M1, M2, n, p)
                    return f
                params.append((f"tau_{k}{l}", mk()))
        # sigma symmetric basis: just symmetric bilinear forms.
        # Use basis sigma^{(k,l)}_{(r,s)}? Easier: parameterize symmetric
        # matrices S (n^2 x n^2) and let sigma(x,y)= x^T S y (flatten coords),
        # with S symmetric.  Basis of symmetric n^2 x n^2 matrices:
        # diagonal units E_{aa}, and off-diagonal E_{ab}+E_{ba} (a<b).
        m = n * n
        for a in range(m):
            def mk(a=a):
                def f(x, y):
                    # (flatten x)_a * (flatten y)_a
                    return mat_scale(1, zero_mat(n), n, p)  # placeholder
                return f
            # break out below; handled specially
        # Sigma contribution is scalar * I.  For basis symmetric matrix with
        # entry pattern (u,v): sigma(x,y) = x_u y_v + (x_v y_u if u!=v else 0)
        # (where diagonal has x_u y_u).
        for u in range(m):
            for v in range(u, m):
                ui, uj = divmod(u, n)
                vi, vj = divmod(v, n)
                def mksig(ui=ui, uj=uj, vi=vi, vj=vj, u=u, v=v):
                    def f(a, b):
                        # flatten B[a] at index u is 1 iff a == u
                        # Evaluation on pair (a,b):
                        xu = 1 if a == u else 0
                        xv = 1 if a == v else 0
                        yu = 1 if b == u else 0
                        yv = 1 if b == v else 0
                        if u == v:
                            val = (xu * yu) % p
                        else:
                            val = (xu * yv + xv * yu) % p
                        return mat_scale(val, ident(n), n, p)
                    return f
                params.append((f"sigma_{u}_{v}", mksig()))
        # delta for C920: delta([x,y]) I, delta on sl_n
        if family == "C920":
            slb = sl_basis(n, p)
            # A linear functional delta on sl_n: basis dual to slb
            for idx in range(len(slb)):
                def mkdelta(idx=idx):
                    def f(a, b):
                        C = mat_sub(prod[(a, b)], prod[(b, a)], n, p)
                        # coefficients of C in slb: offdiag entries, then diag diffs
                        # coefficients read as in express_in_basis
                        coords = express_in_basis(C, slb, n, p)
                        val = coords[idx] if idx < len(coords) else 0
                        # For diagonal difference coefficients: C_ii for i<n;
                        # since C trace 0, coordinate of E_ii-E_nn is C_ii.
                        if idx >= (n * n - n):
                            i = idx - (n * n - n)
                            val = C[i][i] % p
                        return mat_scale(val, ident(n), n, p)
                    return f
                params.append((f"delta_{idx}", mkdelta()))
    if family in ("T916", "T917", "C920"):
        # S: M_n -> M_n arbitrary: n^2*n^2 params; only restriction to sl_n matters
        if family == "T916":
            for row in range(n):
                for col in range(n):
                    for k in range(n):
                        for l in range(n):
                            # basis map S_{row col;k l}: E_{row,col} -> [x,y]_{k l} E_{row,col}
                            # i.e. S([x,y]) = (coeff of E_{k,l} in [x,y]) * E_{row,col}
                            def mk(row=row, col=col, k=k, l=l):
                                def f(a, b):
                                    C = mat_sub(prod[(a, b)], prod[(b, a)], n, p)
                                    val = C[k][l] % p
                                    return mat_scale(val, unit(n, row, col), n, p)
                                return f
                            params.append((f"S_{row}{col}_{k}{l}", mk()))
        elif family in ("T917",):
            # lambda and gamma on sl_n
            params.append(("lambda", lambda a, b: mat_sub(prod[(a, b)], prod[(b, a)], n, p)))
            for idx in range(n * n - 1):
                def mkgamma(idx=idx):
                    def f(a, b):
                        C = mat_sub(prod[(a, b)], prod[(b, a)], n, p)
                        coords = express_in_basis(C, sl_basis(n, p), n, p)
                        if idx < n * n - n:
                            val = coords[idx]
                        else:
                            i = idx - (n * n - n)
                            val = C[i][i] % p
                        return mat_scale(val, ident(n), n, p)
                    return f
                params.append((f"gamma_{idx}", mkgamma()))
        elif family == "C920":
            pass  # C920 has no S

    # flatten maps
    maps = []
    names = []
    for (name, fn) in params:
        vec = []
        for (a, b) in pairs:
            vec.extend(flatten(fn(a, b), n))
        maps.append(tuple(vec))
        names.append(name)
    return maps, names

def run_table():
    ns = [2, 3]
    ps = [2, 3, 5, 7]
    fams = ["K_sym", "T916", "T917", "C920"]
    print("n p family  #params  rank  nullity")
    for n in ns:
        for p in ps:
            for fam in fams:
                maps, names = evaluate_family(n, p, fam)
                rank, nullity, ker = nullspace_from_param_maps(maps, p)
                print(f"{n} {p} {fam:6s} {len(maps):7d} {rank:6d} {nullity:7d}")
                if nullity > 0 and nullity <= 3:
                    for v in ker:
                        nz = [(names[i], v[i]) for i in range(len(v)) if v[i] % p]
                        print("    kernel:", nz[:30])
    return

if __name__ == "__main__":
    run_table()
