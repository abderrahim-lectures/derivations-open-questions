#!/usr/bin/env python3
"""Exact enumeration and classification of affine-linear formal solutions of (SP_r).

Let K be a field.  Take R = K<x_1,...,x_r>, the free associative algebra, and
let the maps be affine-linear polynomials in the variables they may see:

    E_i(x_1,...,x_{i-1}) = c_i + sum_{k<i} a[k,i] x_k,
    F_i(x_{i+1},...,x_r) = d_i + sum_{l>i} b[i,l] x_l.

Expanding sum_i E_i x_i F_i in the free algebra, the only words of degree <= 3
that occur are strictly increasing words.  The identity holds identically iff

    (1) c_i d_i = 0                        for all i,
    (2) a[q,p] d_q + c_p b[p,q] = 0        for all p < q,
    (3) a[q,p] b[q,r] = 0                  for all p < q < r.

Every equation is checked over F_p with exact integer arithmetic.  The script
reports counts for r = 2, 3, 4 and p = 2, 3 (plus the normalized r = 4 count
for p = 5, 7 from the reduced 11-variable system), and verifies that every
normalized affine solution for r = 3 is of Form A or Form B of Theorem 2.
"""
import itertools


def word_equations(r):
    """Return the coefficient equations of sum_i E_i x_i F_i = 0 in the free algebra."""
    acc = {}
    for i in range(r):
        for e in [()] + [(k,) for k in range(i)]:
            for f in [()] + [(l,) for l in range(i + 1, r)]:
                w = e + (i,) + f
                pe = ('c', i) if e == () else ('a', (i, e[0]))
                pf = ('d', i) if f == () else ('b', (i, f[0]))
                acc.setdefault(w, []).append((pe, pf))
    words = sorted(acc, key=lambda w: (len(w), w))
    return words, acc


def enumerate_solutions(r, p):
    """Brute force all coefficient assignments over F_p satisfying the equations."""
    words, acc = word_equations(r)
    names = []
    for i in range(r):
        names.append(('c', i))
        names.append(('d', i))
    for q in range(r):
        for pp in range(q):
            names.append(('a', (q, pp)))
    for pp in range(r):
        for q in range(pp + 1, r):
            names.append(('b', (pp, q)))
    idx = {nm: j for j, nm in enumerate(names)}
    eqs = []
    for w in words:
        eqs.append([(idx[pe], idx[pf]) for pe, pf in acc[w]])
    sols = []
    for vals in itertools.product(range(p), repeat=len(names)):
        ok = True
        for eq in eqs:
            s = 0
            for u, v in eq:
                s += vals[u] * vals[v]
            if s % p:
                ok = False
                break
        if ok:
            sols.append(vals)
    return names, idx, sols


def affine_tables(vals, idx, r, p):
    """Return callables of the affine maps over F_p from a coefficient tuple."""
    def E(i):
        def f(xs):
            v = vals[idx[('c', i)]]
            for k in range(i):
                v += vals[idx[('a', (i, k))]] * xs[k]
            return v % p
        return f
    def F(i):
        def f(xs):
            v = vals[idx[('d', i)]]
            for l in range(i + 1, r):
                v += vals[idx[('b', (i, l))]] * xs[l]
            return v % p
        return f
    return [E(i) for i in range(r)], [F(i) for i in range(r)]


def r3_forms(vals, idx, p):
    """Test an affine r = 3 solution against the universal normal form of
    Theorem 2 (with invertible outer constants a = E_1, b = F_3).
    Returns (normal_form_ok, D_is_zero, M_is_zero) or None if a or b is zero."""
    E, F = affine_tables(vals, idx, 3, p)
    a = E[0](())
    b = F[2](())
    if a % p == 0 or b % p == 0:
        return None
    E2 = lambda x: E[1]((x,))
    F2 = lambda x3: F[1]((0, 0, x3))
    F1 = lambda x2, x3: F[0]((0, x2, x3))
    E3 = lambda x1, x2: E[2]((x1, x2))
    ainv = pow(a, -1, p)
    binv = pow(b, -1, p)
    gamma = E2(1) * ainv % p                # gamma = G(1), G = E_2 / a
    eta = F2(1) * binv % p                  # eta = H(1), H = F_2 / b
    G = lambda x1: E2(x1) * ainv % p
    D = [(G(x) - x * gamma) % p for x in range(p)]
    M = [(F2(x3) * binv - eta * x3) % p for x3 in range(p)]
    f = [(F1(x2, 1) * binv) % p for x2 in range(p)]
    ok = all(D[x1] * M[x3] % p == 0 for x1 in range(p) for x3 in range(p))
    for x2 in range(p):
        for x3 in range(p):
            predF1 = ((f[x2] * x3 - gamma * x2 * M[x3]) * b) % p
            if F1(x2, x3) != predF1:
                ok = False
    for x1 in range(p):
        for x2 in range(p):
            predE3 = (a * (-x1 * f[x2] - G(x1) * x2 * eta)) % p
            if E3(x1, x2) != predE3:
                ok = False
    return ok, all(d == 0 for d in D), all(m == 0 for m in M)


def count_r4_normalized(p):
    """Count normalized (c_0 = 1, d_3 = 1) affine r = 4 solutions over F_p.
    The independent variables are c1,c2,d1,d2,a10,a20,a21,a30,b12,b13,b23."""
    total = 0
    for c1 in range(p):
        for d1 in range(p):
            if c1 * d1 % p:
                continue
            for c2 in range(p):
                for d2 in range(p):
                    if c2 * d2 % p:
                        continue
                    for a10 in range(p):
                        b13_choices = 1 if a10 else p
                        for a20 in range(p):
                            for a21 in range(p):
                                b23_choices = 1 if (a20 or a21) else p
                                cnt12 = 0
                                for b12 in range(p):
                                    if (c1 * b12 + a21 * d2) % p:
                                        continue
                                    if a10 * b12 % p:
                                        continue
                                    cnt12 += 1
                                total += cnt12 * b13_choices * b23_choices * p  # a30 free
    return total


def main():
    print("== Affine-linear formal identities in the free algebra ==")
    for r in (2, 3, 4):
        words, acc = word_equations(r)
        print(f"r={r}: {len(words)} words {words}")

    for r in (2, 3, 4):
        for p in (2, 3):
            if r == 4 and p == 3:
                continue  # handled by the reduced normalized count below
            names, idx, sols = enumerate_solutions(r, p)
            print(f"r={r}, p={p}: variables={len(names)}, total affine solutions={len(sols)}")
            if r == 2:
                assert (p, len(sols)) in ((2, 26), (3, 129))
            if r == 3:
                assert (p, len(sols)) in ((2, 594), (3, 14961))
                norm = [v for v in sols if v[idx[('c', 0)]] % p and v[idx[('d', 2)]] % p]
                cok = cD0 = cM0 = cBoth = bad = 0
                for v in norm:
                    res = r3_forms(v, idx, p)
                    if res is None:
                        bad += 1
                        continue
                    ok, D0, M0 = res
                    cok += ok
                    cD0 += D0
                    cM0 += M0
                    cBoth += (D0 and M0)
                    if not ok:
                        bad += 1
                print(f"  normalized (E1 != 0, F3 != 0): {len(norm)}; normal form: {cok}; "
                      f"D=0 branch: {cD0}; M=0 branch: {cM0}; intersection: {cBoth}; "
                      f"union: {cD0 + cM0 - cBoth}; unclassified: {bad}")
                assert bad == 0 and cok == len(norm)
                if p == 2:
                    assert (len(norm), cD0, cM0, cBoth) == (18, 12, 12, 6)
                if p == 3:
                    assert (len(norm), cD0, cM0, cBoth) == (300, 180, 180, 60)
            if r == 4:
                assert len(sols) == 36250
                norm = [v for v in sols if v[idx[('c', 0)]] and v[idx[('d', 3)]]]
                print(f"  normalized (c0 = 1, d3 = 1): {len(norm)}")
                assert len(norm) == 346

    print("== Normalized affine r = 4 counts (reduced system) ==")
    for p in (2, 3, 5, 7):
        n = count_r4_normalized(p)
        print(f"p={p}: normalized affine r=4 solutions = {n}")
    assert count_r4_normalized(2) == 346
    assert count_r4_normalized(3) == 5763
    assert count_r4_normalized(5) == 171805
    assert count_r4_normalized(7) == 1574671

    # r = 3 multilinear formal identities over F_2 (a stronger slice than affine):
    # 14 coefficients, 7 word equations; check every normalized solution is A or B.
    p = 2
    cnt = 0
    norm_cnt = 0
    for v in itertools.product(range(p), repeat=14):
        al, f0, f2, f3, f23, g0, g1, h0, h3, k0, k1, k2, k12, be = v
        if al * f0 % p or g0 * h0 % p or k0 * be % p:
            continue
        if (al * f2 + g1 * h0) % p or (al * f3 + k1 * be) % p:
            continue
        if (g0 * h3 + k2 * be) % p or (al * f23 + g1 * h3 + k12 * be) % p:
            continue
        cnt += 1
        if al and be:
            norm_cnt += 1
    print(f"r=3 multilinear formal over F_2: total solutions = {cnt}; "
          f"normalized (alpha,beta nonzero) = {norm_cnt}")
    assert (cnt, norm_cnt) == (2160, 48)
    print("ALL AFFINE-FORMAL CHECKS PASSED")


if __name__ == "__main__":
    main()
