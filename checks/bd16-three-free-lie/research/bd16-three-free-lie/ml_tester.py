#!/usr/bin/env python3
"""Exact multilinear functional-identity tester for subspaces of finite-dimensional algebras.

Field: F_p for a prime p.  Input: associative algebra A by structure constants,
subspace L (basis vectors in A coordinates), center C(A) basis.
We test conditions (a) and (b) of d-freeness for d=3, restricted to multilinear
maps E_i, F_j: for each m and I,J with union = range(m),
  (a) max(|I|,|J|) <= 3: equation =0 solutions must equal the standard subspace;
  (b) max(|I|,|J|) <= 2: central-valued solutions must equal the =0 solutions.
All linear algebra is exact elimination over F_p.  No floating point, no randomness.
"""
import itertools

def rank_mod(rows, p):
    piv = {}
    for row in rows:
        r = {c: v % p for c, v in row.items() if v % p}
        while r:
            c = min(r)
            if c in piv:
                factor = r[c]
                for cc, vv in piv[c].items():
                    nv = (r.get(cc, 0) - factor * vv) % p
                    if nv:
                        r[cc] = nv
                    elif cc in r:
                        del r[cc]
            else:
                inv = pow(r[c], p - 2, p)
                r = {cc: (vv * inv) % p for cc, vv in r.items()}
                piv[c] = r
                break
    return len(piv)

class Algebra:
    def __init__(self, D, mult, p):
        self.D = D; self.mult = mult; self.p = p

def matrix_algebra(n, p):
    D = n*n
    mult = []
    for a in range(D):
        i, j = divmod(a, n)
        row = []
        for b in range(D):
            k, l = divmod(b, n)
            row.append({i*n+l: 1 % p} if j == k else {})
        mult.append(row)
    return Algebra(D, mult, p)

def span_basis(vecs, p):
    basis = []
    for v in vecs:
        r = [x % p for x in v]
        for b in basis:
            pc = next(i for i, x in enumerate(b) if x)
            if r[pc]:
                fac = r[pc]
                r = [(r[i] - fac*b[i]) % p for i in range(len(r))]
        if any(r):
            piv = next(i for i, x in enumerate(r) if x)
            inv = pow(r[piv], p-2, p)
            basis.append([(x*inv) % p for x in r])
    return basis

def mul_A(alg, u, v):
    p, D = alg.p, alg.D
    out = [0]*D
    for a, ua in enumerate(u):
        if ua:
            for b, vb in enumerate(v):
                if vb:
                    for c, w in alg.mult[a][b].items():
                        out[c] = (out[c] + ua*vb*w) % p
    return out

def mult_matrices(alg, x):
    D = alg.D
    colsR = []; colsL = []
    for a in range(D):
        e = [0]*D; e[a] = 1
        colsR.append(mul_A(alg, e, x))  # e_a * x
        colsL.append(mul_A(alg, x, e))  # x * e_a
    Rm = [[colsR[j][i] for j in range(D)] for i in range(D)]
    Lm = [[colsL[j][i] for j in range(D)] for i in range(D)]
    return Rm, Lm

def projection_matrix(A_dim, center_basis, p, project):
    """Return matrix P with rows spanning (A/C)^* if project else identity (A^*)."""
    if not project:
        return [[1 if i == j else 0 for j in range(A_dim)] for i in range(A_dim)]
    cb = span_basis(center_basis, p)
    allbas = cb[:]
    for a in range(A_dim):
        e = [0]*A_dim; e[a] = 1
        if len(span_basis(allbas + [e], p)) > len(allbas):
            allbas = span_basis(allbas + [e], p)
    assert len(allbas) == A_dim, (len(allbas), A_dim)
    B = allbas
    aug = [row[:] + [1 if i == j else 0 for j in range(A_dim)] for i, row in enumerate(B)]
    for c in range(A_dim):
        piv = next(r for r in range(c, A_dim) if aug[r][c] % p)
        aug[c], aug[piv] = aug[piv], aug[c]
        inv = pow(aug[c][c] % p, p-2, p)
        aug[c] = [(x*inv) % p for x in aug[c]]
        for r in range(A_dim):
            if r != c and aug[r][c] % p:
                fac = aug[r][c] % p
                aug[r] = [(aug[r][k] - fac*aug[c][k]) % p for k in range(2*A_dim)]
    Binv = [row[A_dim:] for row in aug]
    # coef_j = sum_i y_i * Binv[i][j]; keep j >= dim C
    return [[Binv[i][j] for i in range(A_dim)] for j in range(len(cb), A_dim)]

def build(alg, basis, center, I, J, m, p, project):
    D = alg.D; d = len(basis)
    P = projection_matrix(D, center, p, project)
    nproj = len(P)
    funcs = [('E', i) for i in I] + [('F', j) for j in J]
    tuple_list = list(itertools.product(range(d), repeat=m-1))
    tindex = {t: k for k, t in enumerate(tuple_list)}
    block = len(tuple_list) * D
    U = len(funcs) * block
    def col(fidx, tup, a):
        return fidx*block + tindex[tup]*D + a
    mats = [mult_matrices(alg, x) for x in basis]
    rows = []
    for xt in itertools.product(range(d), repeat=m):
        eq = [dict() for _ in range(D)]
        for fidx, (typ, idx) in enumerate(funcs):
            tup_wo = xt[:idx] + xt[idx+1:]
            Rm, Lm = mats[xt[idx]]
            M = Rm if typ == 'E' else Lm
            for out in range(D):
                row = eq[out]
                for a in range(D):
                    val = M[out][a] % p
                    if val:
                        c = col(fidx, tup_wo, a)
                        row[c] = (row.get(c, 0) + val) % p
        for k in range(nproj):
            row = {}
            for out in range(D):
                coef = P[k][out] % p
                if coef:
                    for c, v in eq[out].items():
                        nv = (row.get(c, 0) + coef*v) % p
                        if nv:
                            row[c] = nv
                        elif c in row:
                            del row[c]
            if row:
                rows.append(row)
    # standard solutions subspace (images in unknown space)
    std_rows = []
    tl2 = list(itertools.product(range(d), repeat=max(m-2, 0)))
    for fi, (ti, i) in enumerate(funcs):
        if ti != 'E': continue
        for fj, (tj, j) in enumerate(funcs):
            if tj != 'F' or i == j: continue
            for u in tl2:
                for bcoord in range(D):
                    pvec = [0]*D; pvec[bcoord] = 1
                    vec = {}
                    # E_i(x_hat_i) = x_j pvec, F_j(x_hat_j) = -pvec x_i
                    for tup in tuple_list:
                        vars_orig = [None]*m; pos = 0
                        for v in range(m):
                            if v == i: continue
                            vars_orig[v] = tup[pos]; pos += 1
                        ok = True; up = 0
                        for v in range(m):
                            if v == i or v == j: continue
                            if vars_orig[v] != u[up]: ok = False; break
                            up += 1
                        if not ok: continue
                        prod = mul_A(alg, basis[vars_orig[j]], pvec)
                        for a, val in enumerate(prod):
                            if val:
                                c = col(fi, tup, a)
                                vec[c] = (vec.get(c, 0) + val) % p
                    for tup in tuple_list:
                        vars_orig = [None]*m; pos = 0
                        for v in range(m):
                            if v == j: continue
                            vars_orig[v] = tup[pos]; pos += 1
                        ok = True; up = 0
                        for v in range(m):
                            if v == i or v == j: continue
                            if vars_orig[v] != u[up]: ok = False; break
                            up += 1
                        if not ok: continue
                        prod = mul_A(alg, pvec, basis[vars_orig[i]])
                        for a, val in enumerate(prod):
                            if val:
                                c = col(fj, tup, a)
                                vec[c] = (vec.get(c, 0) - val) % p
                    vec = {c: v for c, v in vec.items() if v % p}
                    if vec:
                        std_rows.append(vec)
    cb = span_basis(center, p)
    if cb:
        for fi, (ti, k) in enumerate(funcs):
            if ti != 'E' or k not in set(J): continue
            fj = next(x for x, (tt, kk) in enumerate(funcs) if tt == 'F' and kk == k)
            for tup in tuple_list:
                for cvec in cb:
                    vec = {}
                    for a, val in enumerate(cvec):
                        if val:
                            c1 = col(fi, tup, a); c2 = col(fj, tup, a)
                            vec[c1] = (vec.get(c1, 0) + val) % p
                            vec[c2] = (vec.get(c2, 0) - val) % p
                    vec = {c: v for c, v in vec.items() if v % p}
                    if vec:
                        std_rows.append(vec)
    return rows, std_rows, U

def check_case(alg, basis, center, I, J, m, p):
    I = tuple(sorted(I)); J = tuple(sorted(J))
    rows_f, std_rows, U = build(alg, basis, center, I, J, m, p, project=False)
    rk_f = rank_mod(rows_f, p)
    rk_std = rank_mod(std_rows, p)
    null_f = U - rk_f
    res = {'U': U, 'rk_full': rk_f, 'null_full': null_f, 'rk_std': rk_std,
           'a_ok': (null_f == rk_std)}
    if max(len(I), len(J)) <= 2:
        rows_c, _, _ = build(alg, basis, center, I, J, m, p, project=True)
        rk_c = rank_mod(rows_c, p)
        res['rk_cent'] = rk_c
        res['b_ok'] = (rk_c == rk_f)
    return res

def all_cases_for_d3(d=3):
    """Yield (I,J,m) with m=|I union J| <= 6, I,J nonempty subsets, union all variables,
    max(|I|,|J|)<=3.  Variables 0-based."""
    for m in range(1, 7):
        allvars = set(range(m))
        for ri in range(1, min(3, m)+1):
            for I in itertools.combinations(range(m), ri):
                for rj in range(1, min(3, m)+1):
                    for J in itertools.combinations(range(m), rj):
                        if set(I) | set(J) == allvars:
                            yield I, J, m

if __name__ == '__main__':
    # quick test: M_2 over F_101 should fail (b) at I=(1,),J=(0,),m=2
    p = 101
    alg = matrix_algebra(2, p)
    basis = [[1 if k == i else 0 for k in range(4)] for i in range(4)]
    center = [[1,0,0,1]]
    for I,J,m in [((1,),(0,),2), ((0,1),(0,1),2), ((0,),(0,),1)]:
        print(I,J,m, check_case(alg,basis,center,I,J,m,p))
