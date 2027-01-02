#!/usr/bin/env python3
"""Exact coordinator verification for BD-30.

All arithmetic is exact: integer or finite-field arithmetic.  No floating
point, no randomness.  Covers:
  (1) m=2 product-separated identity on M_2(F_2), selected M_2(F_3), M_3(F_2)
      and multi-summand m=2 dimensions over M_2(F_2), M_2(F_3);
  (2) exhaustive arbitrary-function census of the m=3 single-summand
      identity over F_2, with direct standard/telescope classification and
      one-function-split refinements of the 14 remaining solutions;
  (3) exact torus-syzygy ranks verifying the pairwise cut-shift theorem
      (rank = d^m - (d-1)^m and pairwise span = kernel) for m <= 6, d = 2
      and m <= 4, d = 3.
Additional finite checks for the field m=3 classification, the two m=3
two-term identities, and the non-prime counterexamples are in the companion
scripts run by reproduce.sh.
"""
from itertools import product, combinations

# ----------------------------------------------------------------------
# exact linear algebra over F_p
# ----------------------------------------------------------------------
def rank_fp(rows, ncols, p):
    rows = [[x % p for x in r] for r in rows if any(x % p for x in r)]
    nr = len(rows)
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, nr):
            if rows[i][c]:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][c], -1, p)
        if inv != 1:
            rows[r] = [(v * inv) % p for v in rows[r]]
        rr = rows[r]
        for i in range(nr):
            if i != r and rows[i][c]:
                f = rows[i][c]
                rows[i] = [(rows[i][j] - f * rr[j]) % p for j in range(ncols)]
        r += 1
        if r == nr:
            break
    return r

# ----------------------------------------------------------------------
# matrix helpers for M_n(F_p)
# ----------------------------------------------------------------------
def mat_mul(A, B, p, n):
    C = [[0] * n for _ in range(n)]
    for i in range(n):
        for k in range(n):
            a = A[i][k]
            if a:
                for j in range(n):
                    C[i][j] = (C[i][j] + a * B[k][j]) % p
    return C

def mat_flat(A, n):
    return tuple(A[i][j] for i in range(n) for j in range(n))

def mat_unflat(v, n):
    return [[v[i * n + j] for j in range(n)] for i in range(n)]

def mat_basis(n):
    out = []
    for i in range(n):
        for j in range(n):
            M = [[0] * n for _ in range(n)]
            M[i][j] = 1
            out.append(M)
    return out

def m2_additive_dim(n, p, a, b):
    """Dimension of additive solutions of a x F(y) + G(x) y b = 0 over M_n(F_p)."""
    basis = mat_basis(n)
    N = n * n
    nunk = 2 * N * N
    rows = []
    for yi, y in enumerate(basis):
        for xi, x in enumerate(basis):
            Lx = mat_mul(a, x, p, n)
            Ryb = mat_mul(y, b, p, n)
            for i in range(n):
                for j in range(n):
                    row = [0] * nunk
                    for k in range(n):
                        if Lx[i][k]:
                            idx = yi * N + k * n + j
                            row[idx] = (row[idx] + Lx[i][k]) % p
                    for l in range(n):
                        if Ryb[l][j]:
                            idx = N * N + xi * N + i * n + l
                            row[idx] = (row[idx] + Ryb[l][j]) % p
                    if any(row):
                        rows.append(row)
    return nunk - rank_fp(rows, nunk, p)

def multi_m2_dim(n, p, alist, blist):
    """Dimension of additive F_u,G_v solving sum_u a_u x F_u(y)+sum_v G_v(x) y b_v=0."""
    basis = mat_basis(n)
    N = n * n
    r, s = len(alist), len(blist)
    nunk = (r + s) * N * N
    rows = []
    for xi, x in enumerate(basis):
        for yi, y in enumerate(basis):
            Ls = [mat_mul(a, x, p, n) for a in alist]
            Rs = [mat_mul(y, b, p, n) for b in blist]
            for i in range(n):
                for j in range(n):
                    row = [0] * nunk
                    for u in range(r):
                        for k in range(n):
                            if Ls[u][i][k]:
                                idx = u * N * N + yi * N + k * n + j
                                row[idx] = (row[idx] + Ls[u][i][k]) % p
                    for v in range(s):
                        for l in range(n):
                            if Rs[v][l][j]:
                                idx = (r + v) * N * N + xi * N + i * n + l
                                row[idx] = (row[idx] + Rs[v][l][j]) % p
                    if any(row):
                        rows.append(row)
    return nunk - rank_fp(rows, nunk, p)

def E(i, j, n):
    M = [[0] * n for _ in range(n)]
    M[i][j] = 1
    return M

def Iden(n):
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]

# ----------------------------------------------------------------------
# F_2 exhaustive census for m=3 single-summand arbitrary functions
# ----------------------------------------------------------------------
def f2_m3_census():
    vals = lambda k: list(product((0, 1), repeat=2 ** k))
    F1s, E3s = vals(2), vals(2)
    E2s, F2s = vals(1), vals(1)
    sols = []
    for e1 in (0, 1):
        for f3 in (0, 1):
            for e2 in E2s:
                for f2 in F2s:
                    for f1 in F1s:
                        for e3 in E3s:
                            ok = True
                            for x1 in (0, 1):
                                for x2 in (0, 1):
                                    for x3 in (0, 1):
                                        t1 = e1 & x1 & f1[x2 * 2 + x3]
                                        t2 = e2[x1] & x2 & f2[x3]
                                        t3 = e3[x1 * 2 + x2] & x3 & f3
                                        if (t1 ^ t2 ^ t3) != 0:
                                            ok = False
                                            break
                                    if not ok:
                                        break
                                if not ok:
                                    break
                            if ok:
                                sols.append((e1, f1, e2, f2, e3, f3))
    def t1z(s): return s[0] == 0 or all(v == 0 for v in s[1])
    def t2z(s): return all(v == 0 for v in s[2]) or all(v == 0 for v in s[3])
    def t3z(s): return all(v == 0 for v in s[4]) or s[5] == 0
    def triv(s): return t1z(s) and t2z(s) and t3z(s)
    def p12(s):
        e1, f1, e2, f2, e3, f3 = s
        if not t3z(s): return False
        return any(
            all(f1[x2 * 2 + x3] == (m * x2 * f2[x3]) % 2 for x2 in (0, 1) for x3 in (0, 1))
            and all(e2[x1] == (e1 * x1 * m) % 2 for x1 in (0, 1))
            for m in (0, 1))
    def p23(s):
        e1, f1, e2, f2, e3, f3 = s
        if not t1z(s): return False
        return any(
            all(f2[x3] == (m * x3 * f3) % 2 for x3 in (0, 1))
            and all(e3[x1 * 2 + x2] == (e2[x1] * x2 * m) % 2 for x1 in (0, 1) for x2 in (0, 1))
            for m in (0, 1))
    def p13(s):
        e1, f1, e2, f2, e3, f3 = s
        if not t2z(s): return False
        for M0 in (0, 1):
            for M1 in (0, 1):
                M = (M0, M1)
                if (all(f1[x2 * 2 + x3] == (M[x2] * x3 * f3) % 2 for x2 in (0, 1) for x3 in (0, 1))
                        and all(e3[x1 * 2 + x2] == (e1 * x1 * M[x2]) % 2 for x1 in (0, 1) for x2 in (0, 1))):
                    return True
        return False
    def direct_std(s): return triv(s) or p12(s) or p23(s) or p13(s)

    triples = [(x1, x2, x3) for x1 in (0, 1) for x2 in (0, 1) for x3 in (0, 1)]
    def term_vec(gap, E, F):
        out = []
        for x1, x2, x3 in triples:
            xs = (x1, x2, x3)
            xi = xs[gap - 1]
            if gap == 1:
                out.append((E & xi & F[x2 * 2 + x3]) % 2)
            elif gap == 2:
                out.append((E[x1] & xi & F[x3]) % 2)
            else:
                out.append((E[x1 * 2 + x2] & xi & F) % 2)
        return tuple(out)
    def pairable(terms):
        def rec(lst):
            if not lst:
                return True
            v0 = lst[0]
            if all(v == 0 for v in v0):
                return rec(lst[1:])
            for j in range(1, len(lst)):
                if all((v0[t] + lst[j][t]) % 2 == 0 for t in range(8)):
                    if rec(lst[1:j] + lst[j + 1:]):
                        return True
            return False
        return rec([t[3] for t in terms])
    def refine(s):
        e1, f1, e2, f2, e3, f3 = s
        for bits in product((0, 1), repeat=4):
            a = bits
            b = tuple(f1[i] ^ a[i] for i in range(4))
            terms = [(1, e1, a), (1, e1, b), (2, e2, f2), (3, e3, f3)]
            tv = [(g, EE, FF, term_vec(g, EE, FF)) for g, EE, FF in terms]
            if pairable(tv):
                return 'F1'
        for bits in product((0, 1), repeat=2):
            a = bits
            b = tuple(e2[i] ^ a[i] for i in range(2))
            terms = [(1, e1, f1), (2, a, f2), (2, b, f2), (3, e3, f3)]
            tv = [(g, EE, FF, term_vec(g, EE, FF)) for g, EE, FF in terms]
            if pairable(tv):
                return 'E2'
        for bits in product((0, 1), repeat=2):
            a = bits
            b = tuple(f2[i] ^ a[i] for i in range(2))
            terms = [(1, e1, f1), (2, e2, a), (2, e2, b), (3, e3, f3)]
            tv = [(g, EE, FF, term_vec(g, EE, FF)) for g, EE, FF in terms]
            if pairable(tv):
                return 'F2'
        for bits in product((0, 1), repeat=4):
            a = bits
            b = tuple(e3[i] ^ a[i] for i in range(4))
            terms = [(1, e1, f1), (2, e2, f2), (3, a, f3), (3, b, f3)]
            tv = [(g, EE, FF, term_vec(g, EE, FF)) for g, EE, FF in terms]
            if pairable(tv):
                return 'E3'
        return None

    assert len(sols) == 2160
    by_ends = {}
    direct = 0
    refined = {}
    for s in sols:
        key = (s[0], s[5])
        by_ends[key] = by_ends.get(key, 0) + 1
        if direct_std(s):
            direct += 1
        else:
            r = refine(s)
            assert r is not None
            refined[r] = refined.get(r, 0) + 1
    assert direct == 2146 and sum(refined.values()) == 14
    assert by_ends == {(0, 0): 1792, (0, 1): 160, (1, 0): 160, (1, 1): 48}
    return len(sols), by_ends, direct, refined

# ----------------------------------------------------------------------
# torus syzygy ranks
# ----------------------------------------------------------------------
def torus_rank_data(m, d, p=101):
    N = d ** m
    def idx(t):
        s = 0
        for x in t:
            s = s * d + x
        return s
    W = []
    for i in range(m):
        vecs = []
        for t in product(range(d), repeat=m):
            if t[i] != 0:
                continue
            v = [0] * N
            for xi in range(d):
                tt = list(t)
                tt[i] = xi
                v[idx(tt)] = 1
            vecs.append(v)
        W.append(vecs)
    sizes = [len(w) for w in W]
    offs = [0]
    for s in sizes:
        offs.append(offs[-1] + s)
    M = offs[-1]
    rows = [v for Wi in W for v in Wi]
    rk = rank_fp(rows, N, p)
    ker = M - rk
    # pairwise syzygies
    syz = []
    for i, j in combinations(range(m), 2):
        cols = W[i] + W[j]
        ncol = len(cols)
        mat = [[cols[k][r] for k in range(ncol)] for r in range(N)]
        # nullspace of mat via rref
        A = [[x % p for x in row] for row in mat]
        pivcols = []
        rr = 0
        for c in range(ncol):
            piv = None
            for q in range(rr, N):
                if A[q][c]:
                    piv = q
                    break
            if piv is None:
                continue
            A[rr], A[piv] = A[piv], A[rr]
            inv = pow(A[rr][c], -1, p)
            A[rr] = [(x * inv) % p for x in A[rr]]
            for q in range(N):
                if q != rr and A[q][c]:
                    f = A[q][c]
                    A[q] = [(A[q][t] - f * A[rr][t]) % p for t in range(ncol)]
            pivcols.append(c)
            rr += 1
            if rr == N:
                break
        free = [c for c in range(ncol) if c not in pivcols]
        for fc in free:
            vec = [0] * ncol
            vec[fc] = 1
            for ri, pc in enumerate(pivcols):
                vec[pc] = (-A[ri][fc]) % p
            full = [0] * M
            for k in range(len(W[i])):
                full[offs[i] + k] = vec[k]
            for k in range(len(W[j])):
                full[offs[j] + k] = vec[len(W[i]) + k]
            syz.append(full)
    pairdim = rank_fp(syz, M, p) if syz else 0
    return M, rk, ker, pairdim

def main():
    print("=== BD-30 coordinator exact verification ===")
    print()
    print("[1] m=2 identity a x F(y) + G(x) y b = 0 over M_n(F_p), additive F,G")
    # all 256 constant pairs over M_2(F_2)
    n, p = 2, 2
    basis = mat_basis(n)
    Z = [[0] * n for _ in range(n)]
    all_mats = [mat_unflat(v, n) for v in product((0, 1), repeat=4)]
    counts = {}
    examples = {}
    for a in all_mats:
        for b in all_mats:
            d = m2_additive_dim(n, p, a, b)
            key = (a != Z, b != Z)
            counts[key] = counts.get(key, 0) + 1
            examples.setdefault(key, set()).add(d)
    print("  M_2(F_2), all 256 constant pairs:")
    for key in [(True, True), (True, False), (False, True), (False, False)]:
        print(f"    (a neq 0, b neq 0)=({key[0]},{key[1]}): pairs={counts[key]}, nullities={sorted(examples[key])}")
    assert counts == {(True, True): 225, (True, False): 15, (False, True): 15, (False, False): 1}
    assert examples[(True, True)] == {4}
    assert examples[(True, False)] == {16}
    assert examples[(False, True)] == {16}
    assert examples[(False, False)] == {32}
    # selected M_2(F_3), M_3(F_2)
    n, p = 2, 3
    I3 = Iden(n)
    print("  selected larger cases:")
    for (n, p, a, b, label) in [
        (2, 3, Iden(2), Iden(2), "M2F3 I,I"),
        (2, 3, E(0, 0, 2), E(1, 1, 2), "M2F3 E11,E22"),
        (2, 3, E(0, 1, 2), E(0, 1, 2), "M2F3 E12,E12"),
        (3, 2, E(0, 0, 3), E(2, 2, 3), "M3F2 E11,E33"),
    ]:
        d = m2_additive_dim(n, p, a, b)
        print(f"    {label}: nullity={d}, n^2={n*n}")
        assert d == n * n
    # multi-summand m=2
    print("  multi-summand m=2 dimensions (expected r*s*n^2):")
    for (n, p, label) in [(2, 2, "M2F2"), (2, 3, "M2F3")]:
        I = Iden(n); e00 = E(0, 0, n); e11 = E(1, 1, n); e01 = E(0, 1, n)
        for alist, blist, name in [
            ([I], [I], "1+1 I,I"),
            ([I, e00], [I], "2+1 I,E11|I"),
            ([I, e00], [I, e00], "2+2 I,E11|I,E11"),
            ([I, e01], [I, e01], "2+2 I,E12|I,E12"),
        ]:
            d = multi_m2_dim(n, p, alist, blist)
            exp = len(alist) * len(blist) * n * n
            print(f"    {label} {name}: dim={d}, r*s*n^2={exp}")
            assert d == exp
    print()
    print("[2] F_2 exhaustive census, m=3 single summand arbitrary functions")
    total, by_ends, direct, refined = f2_m3_census()
    print(f"  solutions = {total} out of 16384")
    print(f"  endpoint breakdown (e1,f3): {by_ends}")
    print(f"  direct trivial-or-single-telescope = {direct}; refined = {sum(refined.values())} {refined}")
    print()
    print("[3] torus syzygy ranks: rank(sum W_i) = d^m-(d-1)^m, pairwise span = kernel")
    for m, d in [(2, 2), (2, 3), (3, 2), (3, 3), (4, 2), (4, 3), (5, 2), (6, 2)]:
        M, rk, ker, pairdim = torus_rank_data(m, d, 101)
        formula = d ** m - (d - 1) ** m
        print(f"  m={m}, d={d}: M={M}, rank={rk} (formula {formula}), kernel={ker}, pairwise={pairdim}")
        assert rk == formula and ker == pairdim
        # cross-check the same rank over a second prime
        M2, rk2, ker2, pair2 = torus_rank_data(m, d, 1009)
        assert (rk2, ker2, pair2) == (rk, ker, pairdim)
    print()
    print("ALL BD-30 COORDINATOR CHECKS PASSED")

if __name__ == "__main__":
    main()
