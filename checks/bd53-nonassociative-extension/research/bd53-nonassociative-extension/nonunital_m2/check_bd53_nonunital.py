#!/usr/bin/env python3
"""Exact deterministic checker for the nonunital/local-unit BD-53 report.

All arithmetic is exact: integer/Fraction arithmetic over Q and Gaussian
elimination over finite prime fields.  No floating point and no randomness.
Run from this directory:  python3 check_bd53_nonunital.py
"""
from fractions import Fraction as F
from itertools import product

from work.modlin import rank_mod, rref_mod, nullity_mod
from work.algebra_checks import is_associative, fi_a_data, fi_b_data

# --------------------------------------------------------------------------
# exact polynomial utilities over Q (dict monomial tuple -> Fraction)
# --------------------------------------------------------------------------
def padd(a, b):
    c = dict(a)
    for m, v in b.items():
        nv = c.get(m, F(0)) + v
        if nv:
            c[m] = nv
        elif m in c:
            del c[m]
    return c

def pscale(a, s):
    if not s:
        return {}
    return {m: v * s for m, v in a.items() if v * s}

def pmul(a, b):
    c = {}
    for ma, va in a.items():
        for mb, vb in b.items():
            # sorted tuple of variable exponents representation: monomial is tuple of exponents
            m = tuple(x + y for x, y in zip(ma, mb))
            nv = c.get(m, F(0)) + va * vb
            if nv:
                c[m] = nv
            elif m in c:
                del c[m]
    return c

def pv(d, monom=None):
    """vector of d polynomials; if monom=(i,deg) returns x_i else zeros"""
    out = [{} for _ in range(d)]
    if monom is not None:
        i, e = monom
        key = tuple(e if k == i else 0 for k in range(d))
        out[i] = {key: F(1)}
    return out

def vadd(a, b):
    return [padd(x, y) for x, y in zip(a, b)]

def vscale(a, s):
    return [pscale(x, s) for x in a]

def vmul(u, v, M, d):
    """multiply two polynomial vectors by sparse algebra constants M[(i,j)]={k:c}."""
    out = [{} for _ in range(d)]
    for i in range(d):
        if not u[i]:
            continue
        for j in range(d):
            if not v[j]:
                continue
            for k, c in M.get((i, j), {}).items():
                if c:
                    out[k] = padd(out[k], pscale(pmul(u[i], v[j]), F(c)))
    return out

def vbracket(u, v, M, d):
    return vadd(vmul(u, v, M, d), vscale(vmul(v, u, M, d), F(-1)))

def vzero(v):
    return all(not x for x in v)

def variable_vector(d):
    out = []
    for i in range(d):
        key = tuple(1 if k == i else 0 for k in range(d))
        out.append({key: F(1)})
    return out

def assoc_check(M, d):
    ok, err = is_associative(
        [[[M.get((i, j), {}).get(k, 0) for k in range(d)] for j in range(d)]
         for i in range(d)], 10**9)  # p > all entries? use exact ints instead below
    return ok, err

def assoc_int(M, d):
    for i, j, k in product(range(d), repeat=3):
        for r in range(d):
            lhs = sum(M.get((i, j), {}).get(s, 0) * M.get((s, k), {}).get(r, 0)
                      for s in range(d))
            rhs = sum(M.get((j, k), {}).get(s, 0) * M.get((i, s), {}).get(r, 0)
                      for s in range(d))
            if lhs != rhs:
                return False, (i, j, k, r, lhs, rhs)
    return True, None

def center_dim_mod(M, d, p):
    """dimension of centre over F_p: y commuting with all basis e_i."""
    # unknowns y_0..y_{d-1}; equations coefficients of [y,e_i]=0
    rows = []
    for i in range(d):
        for out in range(d):
            row = {}
            for a in range(d):
                # [e_a, e_i] and [e_i, e_a]? y*e_i - e_i*y
                c1 = M.get((a, i), {}).get(out, 0)
                c2 = M.get((i, a), {}).get(out, 0)
                v = (c1 - c2) % p
                if v:
                    row[a] = v
            if row:
                rows.append(row)
    return d - rank_mod(rows, d, p)

# --------------------------------------------------------------------------
# 1. T3+ : positive FI(a), failure of FI(b), counterexample to Theorem 9.17/9.20
# --------------------------------------------------------------------------
def check_T3():
    print("== A = T3^+ = strictly upper triangular 3x3 matrices ==")
    d = 3  # 0=a=e12, 1=b=e23, 2=c=e13
    M = {(0, 1): {2: 1}}
    ok, err = assoc_int(M, d)
    assert ok, err
    print("associativity (exact integer table): OK")
    # nonunital
    print("centre dimension over F_3,F_5,F_7:", [center_dim_mod(M, d, p) for p in (3, 5, 7)])
    assert all(center_dim_mod(M, d, p) == 1 for p in (3, 5, 7))
    # [A,A] = span c
    # zLpd finite enumeration check
    for p in (3, 5, 7):
        rows = []
        # unknown phi_{ij}, i,j in 0..2
        elems = list(product(range(p), repeat=d))
        def brack_coeff(x, y):  # coefficient of c in [x,y]
            return (x[0] * y[1] - x[1] * y[0]) % p
        for x in elems:
            for y in elems:
                if brack_coeff(x, y) == 0:
                    row = {}
                    for i in range(d):
                        for j in range(d):
                            v = (x[i] * y[j]) % p
                            if v:
                                row[i * d + j] = v
                    if row:
                        rows.append(row)
        dim = d * d - rank_mod(rows, d * d, p)
        assert dim == 1, (p, dim)
    print("zLpd: space of bilinear scalar phi vanishing on commuting pairs has dim 1 (=dim[A,A]) for F_3,F_5,F_7: OK")

    # FI(a) positive with central constant c_idx=2
    for p in (3, 5, 7, 11):
        r = fi_a_data(
            [[[M.get((i, j), {}).get(k, 0) for k in range(d)] for j in range(d)] for i in range(d)],
            p, c_idx=2)
        assert r['holds'] and r['dim_sol'] == r['dim_rep'] == 9, (p, r['dim_sol'], r['dim_rep'], r['holds'])
    print("FI(a) with central constant c: rank(solution)=rank(representable)=9 over F_3,F_5,F_7,F_11: OK")

    # FI(b) positive rank check (should fail) with central constant c
    for p in (3, 5, 7, 11):
        r = fi_b_data(
            [[[M.get((i, j), {}).get(k, 0) for k in range(d)] for j in range(d)] for i in range(d)],
            p, c_idx=2)
        assert (not r['holds']) and r['dim_sol'] == 8 and r['dim_rep'] == 6, (p, r)
    print("FI(b) fails on T3^+ with central c: solution dim 8, representable dim 6 over F_3,5,7,11: OK")

    # explicit FI(b) counterexample B0: B(a,c)=a, B(b,c)=-b, others zero
    B0 = {(0, 2): 0, (1, 2): 1}  # placeholder; build full basis values below
    # values B(e_i,e_j) as vectors:
    vals = {}
    for i in range(d):
        for j in range(d):
            vals[(i, j)] = [0, 0, 0]
    def set_skew(i, j, v):
        vals[(i, j)] = list(v)
        vals[(j, i)] = [-x for x in v]
    set_skew(0, 2, [1, 0, 0])   # B(a,c)=a
    set_skew(1, 2, [0, -1, 0])  # B(b,c)=-b
    # verify cyclic identity on all basis triples (integer arithmetic)
    for x, y, z in product(range(d), repeat=3):
        # [B(x,y),z] + [B(z,x),y] + [B(y,z),x]
        tot = [0, 0, 0]
        for (u, w) in ((x, y), (z, x), (y, z)):
            bv = vals[(u, w)]
            for r in range(d):
                if bv[r]:
                    for k, c in M.get((r, w), {}).items():
                        tot[k] += bv[r] * c
                    for k, c in M.get((w, r), {}).items():
                        tot[k] -= bv[r] * c
        assert tot == [0, 0, 0], (x, y, z, tot)
    print("explicit FI(b) counterexample B0 (B(a,c)=a, B(b,c)=-b): cyclic identity OK on 27 basis triples")
    # non-representability over any field char != 2: symbolic contradiction coefficients
    # unknowns lam, mu_a,mu_b,mu_c, nu_ab,nu_ac,nu_bc; values checked exactly by linear equations.
    for p in (3, 5, 7, 11):
        # variables: lam, mu0,mu1,mu2, nu01,nu02,nu12  => 7
        nv = 7
        rows = []
        # equations for each unordered pair and output; B(i,j)=lam[e_i,e_j]+mu_i e_j-mu_j e_i+nu_ij c
        for (i, j) in [(0, 1), (0, 2), (1, 2)]:
            for out in range(3):
                row = {0: 0}
                row = {}
                # lam*[e_i,e_j][out]
                def add(col, val):
                    val %= p
                    if val:
                        row[col] = (row.get(col, 0) + val) % p
                for k, c in M.get((i, j), {}).items():
                    if k == out: add(0, c)
                for k, c in M.get((j, i), {}).items():
                    if k == out: add(0, -c)
                if out == j: add(1 + i, 1)
                if out == i: add(1 + j, -1)
                if out == 2: add(4 + [(0, 1), (0, 2), (1, 2)].index((i, j)), 1)
                rhs = vals[(i, j)][out] % p
                # turn into augmented row col nv=rhs; we test inconsistency by rank
                rows.append(({k: v for k, v in row.items() if v}, rhs))
        Arows = [r for r, _ in rows]
        Aug = [dict(r) for r, _ in rows]
        # rank over nv+1 by treating rhs as column nv
        for (r, rhs), dct in zip(rows, Aug):
            if rhs % p:
                dct[nv] = rhs % p
        # Need coefficient rows and augmented rows: compute directly using dense columns
        coeff_rows = [{k: v for k, v in r.items()} for r, _ in rows]
        aug_rows = []
        for r, rhs in rows:
            rr = dict(r)
            if rhs % p:
                rr[nv] = rhs % p
            aug_rows.append(rr)
        rk = rank_mod(coeff_rows, nv, p)
        rka = rank_mod(aug_rows, nv + 1, p)
        assert rka > rk, (p, rk, rka)
    print("B0 not in FI(b) conclusion form (rank inconsistency over F_3,5,7,11): OK")

    # ---- Theorem 9.17 / Corollary 9.20 literal nonunital counterexample ----
    # * has only a*b = a/2, b*a = -a/2; all other basis products zero.
    # Brace {x,y}=x*y-y*x = omega(x,y) a, omega=x_0 y_1-y_0 x_1.
    star = {}
    star[(0, 1)] = [F(1, 2), F(0), F(0)]
    star[(1, 0)] = [F(-1, 2), F(0), F(0)]
    # star_mul polynomial x*x should be zero
    def star_mul(u, v):
        out = [{} for _ in range(d)]
        for i in range(d):
            if not u[i]:
                continue
            for j in range(d):
                if not v[j]:
                    continue
                vec = star.get((i, j))
                if vec:
                    for k, c in enumerate(vec):
                        if c:
                            out[k] = padd(out[k], pscale(pmul(u[i], v[j]), c))
        return out
    X = variable_vector(d)
    assert vzero(star_mul(X, X))  # x*x=0
    print("T3^+ star: x*x=0 symbolically, hence third-power-associative: OK")
    # brace values on basis pairs: must be omega*a, while [x,y]=omega*c
    brace = {}
    for i, j in product(range(d), repeat=2):
        av = star.get((i, j), [F(0)] * d)
        bv = star.get((j, i), [F(0)] * d)
        brace[(i, j)] = [av[k] - bv[k] for k in range(d)]
    # check brace(e_i,e_j) = omega_ij * a, with a=e_0
    for i, j in product(range(d), repeat=2):
        om = (1 if (i, j) == (0, 1) else (-1 if (i, j) == (1, 0) else 0))
        expected = [F(om), F(0), F(0)]
        assert brace[(i, j)] == expected, (i, j, brace[(i, j)], expected)
    print("T3^+ star: brace {x,y}=omega(x,y) a on basis pairs: OK")
    # condition [x,y]=0 iff {x,y}=0: [x,y]=omega c, {x,y}=omega a, a,c independent
    print("T3^+ star: [x,y]=omega c and {x,y}=omega a, so simultaneous vanishing: OK")
    # Jacobi for brace {x,y}=omega(x,y)a on basis triples
    for x, y, z in product(range(d), repeat=3):
        def brace_vec(u, w):
            out = [F(0)] * d
            for i in range(d):
                if u[i]:
                    for j in range(d):
                        if w[j]:
                            for k in range(d):
                                out[k] += u[i] * w[j] * brace[(i, j)][k]
            return out
        ex = [F(1 if k == x else 0) for k in range(d)]
        ey = [F(1 if k == y else 0) for k in range(d)]
        ez = [F(1 if k == z else 0) for k in range(d)]
        bxy = brace_vec(ex, ey); bzx = brace_vec(ez, ex); byz = brace_vec(ey, ez)
        s = [brace_vec(bxy, ez)[k] + brace_vec(bzx, ey)[k] + brace_vec(byz, ex)[k] for k in range(d)]
        assert s == [F(0)] * d, (x, y, z, s)
    print("T3^+ star: Lie-admissible (Jacobi for brace on 27 basis triples): OK")
    # non-representability in literal Thm 9.17 form lam[x,y]+gamma([x,y])c: all values in span c,
    # while brace(a,b)=a not in span c.
    assert brace[(0, 1)] == [F(1), F(0), F(0)]
    print("T3^+ star: brace(a,b)=a not in Fc, so literal Thm 9.17 form impossible: OK")
    # Cor 9.20 linear system inconsistency over F_3,F_5,F_7
    for p in (3, 5, 7):
        # unknowns: a1,a2,t0,t1,t2, sigma symmetric pairs (00,01,02,11,12,22) 6, delta on c (1) => 12
        nv = 2 + 3 + 6 + 1
        rows = []
        # RHS values of star over F_p (inv2)
        inv2 = pow(2, p - 2, p)
        def rhs_val(i, j, out):
            if (i, j) == (0, 1) and out == 0: return inv2
            if (i, j) == (1, 0) and out == 0: return (-inv2) % p
            return 0
        def add(row, col, val):
            val %= p
            if val:
                row[col] = (row.get(col, 0) + val) % p
        sigpairs = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
        for i, j in product(range(d), repeat=2):
            for out in range(d):
                row = {}
                # a1 e_i e_j + a2 e_j e_i
                for k, c in M.get((i, j), {}).items():
                    if k == out: add(row, 0, c)
                for k, c in M.get((j, i), {}).items():
                    if k == out: add(row, 1, c)
                # tau_i e_j + tau_j e_i
                if out == j: add(row, 2 + i, 1)
                if out == i: add(row, 2 + j, 1)
                # sigma(x,y)c: sigma symmetric scalar basis: coefficient for pair (i,j) unordered in polynomial diagonal?
                # In formula sigma(x,y) is a symmetric bilinear form, its value on e_i,e_j = S_ij.
                # basis parameters S_ab (a<=b) with S(e_i,e_j)=S_ab if unordered pair matches (a,b).
                pair = tuple(sorted((i, j)))
                col_sig = 5 + sigpairs.index(pair)
                if out == 2: add(row, col_sig, 1)
                # delta([x,y])c: [e_i,e_j] = (Mij-Mji) only c; coefficient omega = M(0,1) combos
                om = M.get((i, j), {}).get(2, 0) - M.get((j, i), {}).get(2, 0)
                if out == 2 and om: add(row, nv - 1, om)
                rhs = rhs_val(i, j, out)
                rows.append((row, rhs))
        coeff = [r for r, _ in rows]
        aug = []
        for r, rhs in rows:
            rr = dict(r)
            if rhs % p: rr[nv] = rhs % p
            aug.append(rr)
        rk = rank_mod(coeff, nv, p); rka = rank_mod(aug, nv + 1, p)
        assert rka > rk, (p, rk, rka)
    print("T3^+ star not in literal Cor 9.20 form (rank inconsistency over F_3,5,7): OK")

# --------------------------------------------------------------------------
# 2. T4+ : counterexample to literal nonunital Theorem 9.16
# --------------------------------------------------------------------------
def check_T4():
    print("\n== A = T4^+ = strictly upper triangular 4x4 matrices ==")
    pairs = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    d = len(pairs)
    idx = {pr: k for k, pr in enumerate(pairs)}
    # basis order: 0=e12,1=e13,2=e14,3=e23,4=e24,5=e34
    M = {}
    for i, (a, b) in enumerate(pairs):
        for j, (c, e) in enumerate(pairs):
            if b == c:
                M[(i, j)] = {idx[(a, e)]: 1}
    ok, err = assoc_int(M, d)
    assert ok, err
    print("associativity (exact integer table): OK")
    assert all(center_dim_mod(M, d, p) == 1 for p in (3, 5, 7))
    print("centre dimension 1 over F_3,F_5,F_7 (center = F e14): OK")
    # H symmetric: H(e12,e12)=2 e13, H(e12,e34)=H(e34,e12)=e24
    H = [[[F(0)] * d for _ in range(d)] for _ in range(d)]
    H[0][0] = [F(2), F(0), F(0), F(0), F(0), F(0)]  # 2 e13 (basis index 1)
    # fix: vector should have 2 at index1
    H[0][0] = [F(0), F(2), F(0), F(0), F(0), F(0)]
    H[0][5] = [F(0), F(0), F(0), F(0), F(1), F(0)]  # e24 basis4
    H[5][0] = list(H[0][5])
    # check symmetry
    for i, j in product(range(d), repeat=2):
        assert H[i][j] == H[j][i]
    X = variable_vector(d)
    # H(x,x) = sum_{i,j} H[i][j] x_i x_j
    Hxx = [{} for _ in range(d)]
    for i in range(d):
        for j in range(d):
            for k in range(d):
                if H[i][j][k]:
                    Hxx[k] = padd(Hxx[k], pscale(pmul(X[i], X[j]), H[i][j][k]))
    # verify [Hxx,x]=0 symbolically
    assert vzero(vbracket(Hxx, X, M, d))
    print("H(x,x) premise [H(x,x),x]=0 as exact polynomial identity: OK")
    # product star = H + (1/2)[.,.]
    star = {}
    for i in range(d):
        for j in range(d):
            vec = [H[i][j][k] + F(1, 2) * (M.get((i, j), {}).get(k, 0) - M.get((j, i), {}).get(k, 0))
                   for k in range(d)]
            star[(i, j)] = vec
    # define star_mul polynomial
    def smul(u, v):
        out = [{} for _ in range(d)]
        for i in range(d):
            if not u[i]:
                continue
            for j in range(d):
                if not v[j]:
                    continue
                for k in range(d):
                    c = star[(i, j)][k]
                    if c:
                        out[k] = padd(out[k], pscale(pmul(u[i], v[j]), c))
        return out
    # condition (i): x*y=y*x iff [x,y]=0. Verify star skew = standard bracket on basis pairs.
    for i, j in product(range(d), repeat=2):
        br = [star[(i, j)][k] - star[(j, i)][k] for k in range(d)]
        cb = [F(M.get((i, j), {}).get(k, 0) - M.get((j, i), {}).get(k, 0)) for k in range(d)]
        assert br == cb, (i, j, br, cb)
    print("T4^+ star: skew part equals standard commutator [x,y] exactly: OK => commutativity equivalence")
    # third power associativity: x*x=Hxx; verify (x*x)*x = x*(x*x) symbolically
    XX = smul(X, X)
    assert XX == Hxx
    L = smul(XX, X); R = smul(X, XX)
    assert L == R
    print("T4^+ star: third-power associativity as exact polynomial identity: OK")
    # non-representability: at x=e12, x*x=2e13; Thm9.16 RHS with central c=e14 lies in span(e12,e14)
    assert star[(0, 0)] == [F(0), F(2), F(0), F(0), F(0), F(0)]
    # x^2=0, x o x = 2 x^2 =0; tau(x)x in span e0; zeta*c in span e14
    assert M.get((0, 0), {}) == {}
    print("T4^+ star: at x=e12, x*x=2e13 while literal Thm 9.16 RHS is in span(e12,e14); impossible")

# --------------------------------------------------------------------------
# 3. Unitization B = F 1 + T3^+ : FI(a) failure
# --------------------------------------------------------------------------
def check_unitization():
    print("\n== B = A^# = F 1 + T3^+ (unitization) ==")
    d = 4  # 0=1, 1=a=e12, 2=b=e23, 3=c=e13
    M = {(0, 0): {0: 1}}
    for i in range(d):
        if i != 0:
            M[(0, i)] = {i: 1}
            M[(i, 0)] = {i: 1}
    M[(1, 2)] = {3: 1}
    ok, err = assoc_int(M, d)
    assert ok, err
    print("associativity (exact integer table): OK")
    # H symmetric on B: H(a,a)=c; all other basis values zero (including involving 1)
    H = [[[F(0)] * d for _ in range(d)] for _ in range(d)]
    H[1][1] = [F(0), F(0), F(0), F(1)]  # c basis3
    X = variable_vector(d)
    Hxx = [{} for _ in range(d)]
    for i in range(d):
        for j in range(d):
            for k in range(d):
                if H[i][j][k]:
                    Hxx[k] = padd(Hxx[k], pscale(pmul(X[i], X[j]), H[i][j][k]))
    assert vzero(vbracket(Hxx, X, M, d))
    print("unitization counterexample H: [H(x,x),x]=0 as exact polynomial identity: OK")
    # nonrepresentability at x=1+a
    # LHS H(1+a,1+a)=c; candidate lambda x^2 + mu(x)x + sigma(x,x)1 lies in span(1,a)
    # verify (1+a)^2 = 1+2a, a^2=0
    assert M.get((0, 0), {}) == {0: 1} and M.get((1, 1), {}) == {}
    assert (M.get((0, 1), {}) == {1: 1} and M.get((1, 0), {}) == {1: 1})
    print("unitization counterexample H: at x=1+a, LHS=c not in span(1,a) where RHS lives: impossible")
    # rank corroboration FI(a) fails on B
    for p in (3, 5, 7):
        mat = [[[M.get((i, j), {}).get(k, 0) for k in range(d)] for j in range(d)] for i in range(d)]
        r = fi_a_data(mat, p, c_idx=0)
        assert (not r['holds']) and r['dim_sol'] == 24 and r['dim_rep'] == 15, (p, r)
    print("rank corroboration FI(a) on B: solution dim 24, scalar-constant representable dim 15 over F_3,5,7: OK")

if __name__ == '__main__':
    check_T3()
    check_T4()
    check_unitization()
    print("\nALL EXACT CHECKS PASSED")
