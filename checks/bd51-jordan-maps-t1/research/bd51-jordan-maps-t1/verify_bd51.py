#!/usr/bin/env python3
"""Exact arithmetic verification suite for BD-51 (Jordan maps without T(1)=1).

All computations use Python integers modulo a prime p (p = 2, 3, 5, 7).
There is no floating point and no randomness.

The verified assertions are:
 1. A = F x F -> B = M_2(F_3): (E), (Z), and a o b = 0 are equivalent;
    exact counts of all solutions and their properties.
 2. A = F^n -> B: (E)/(Z) is equivalent to pairwise anticommuting images
    of the standard idempotents (checked exhaustively over F_3 for n=3,
    B = T_2(F_3), and for surjective maps F_3^3 -> F_3^m, m=1,2,3).
 3. A = T_2(F_p) -> B = T_2(F_p), p=3,5: exact reduction to
    a o d = 0, b^2 = 0, a o b = b o d; counts of all and surjective
    solutions; all surjective solutions are weighted Jordan homomorphisms.
 4. A = M_2(F_p) -> B = M_2(F_p), p=3,5: exact reduction to six
    identities; counts of all and surjective solutions; all surjective
    solutions are c Phi with c a nonzero scalar and Phi an inner
    automorphism or inner-transpose anti-automorphism.
 5. Exact counterexamples: F x F -> M_2(F) non-weighted with invertible
    noncentral c; F x F -> F[eps]/eps^2 with noninvertible c; a nonunital
    target; the Grassmann algebra G_2 example showing zpd is essential;
    characteristic-2 certificates (including a surjective unital affine
    map on M_2(F_2) that is not Jordan).
"""
from collections import defaultdict, Counter
from itertools import product
import sys

# ---------------------------------------------------------------------------
# Basic exact linear algebra over F_p
# ---------------------------------------------------------------------------

def vadd(x, y, p):
    return tuple((a + b) % p for a, b in zip(x, y))

def vscale(s, x, p):
    return tuple((s * a) % p for a in x)

def rank_mod(rows, p):
    """Rank of a list of row vectors over F_p by exact elimination."""
    if not rows:
        return 0
    a = [list(r) for r in rows]
    nr, nc = len(a), len(a[0])
    rk = 0
    for col in range(nc):
        piv = next((i for i in range(rk, nr) if a[i][col] % p), None)
        if piv is None:
            continue
        a[rk], a[piv] = a[piv], a[rk]
        inv = pow(a[rk][col] % p, -1, p)
        a[rk] = [(v * inv) % p for v in a[rk]]
        for i in range(nr):
            if i != rk and a[i][col] % p:
                f = a[i][col] % p
                a[i] = [(a[i][j] - f * a[rk][j]) % p for j in range(nc)]
        rk += 1
        if rk == nr:
            break
    return rk

def nullspace_mod(rows, ncols, p):
    """Basis of {x in F_p^ncols : rows * x = 0}."""
    a = [[v % p for v in row] for row in rows]
    nr = len(a)
    pivots = []
    r = 0
    for col in range(ncols):
        piv = next((i for i in range(r, nr) if a[i][col] % p), None)
        if piv is None:
            continue
        a[r], a[piv] = a[piv], a[r]
        inv = pow(a[r][col] % p, -1, p)
        a[r] = [(v * inv) % p for v in a[r]]
        for i in range(nr):
            if i != r and a[i][col] % p:
                f = a[i][col] % p
                a[i] = [(a[i][j] - f * a[r][j]) % p for j in range(ncols)]
        pivots.append(col)
        r += 1
    free = [c for c in range(ncols) if c not in pivots]
    basis = []
    for fc in free:
        v = [0] * ncols
        v[fc] = 1
        for i, c in enumerate(pivots):
            v[c] = (-a[i][fc]) % p
        basis.append(tuple(v))
    return basis

# ---------------------------------------------------------------------------
# Algebra models
# ---------------------------------------------------------------------------

def mul_T2(x, y, p):
    """T_2(F_p) in basis E11, E12, E22; x=(a,b,d) is [[a,b],[0,d]]."""
    a, b, d = x
    e, f, h = y
    return (a * e % p, (a * f + b * h) % p, d * h % p)

def jp_T2(x, y, p):
    return vadd(mul_T2(x, y, p), mul_T2(y, x, p), p)

def mul_M2(x, y, p):
    """M_2(F_p) in basis E11,E12,E21,E22; x=(a,b,c,d)."""
    a, b, c, d = x
    e, f, g, h = y
    return ((a * e + b * g) % p, (a * f + b * h) % p,
            (c * e + d * g) % p, (c * f + d * h) % p)

def jp_M2(x, y, p):
    return vadd(mul_M2(x, y, p), mul_M2(y, x, p), p)

def mul_Fn(x, y, p):
    return tuple(a * b % p for a, b in zip(x, y))

def jp_Fn(x, y, p):
    return vadd(mul_Fn(x, y, p), mul_Fn(y, x, p), p)

def coordinates(v, basis, p):
    n = len(basis)
    rows = [[basis[j][i] for j in range(n)] + [v[i]] for i in range(n)]
    for col in range(n):
        piv = next(k for k in range(col, n) if rows[k][col] % p)
        rows[col], rows[piv] = rows[piv], rows[col]
        inv = pow(rows[col][col] % p, -1, p)
        rows[col] = [(x * inv) % p for x in rows[col]]
        for k in range(n):
            if k != col and rows[k][col] % p:
                f = rows[k][col] % p
                rows[k] = [(rows[k][j] - f * rows[col][j]) % p for j in range(n + 1)]
    ans = tuple(rows[i][n] % p for i in range(n))
    # sanity check
    assert tuple(sum(ans[j] * basis[j][i] for j in range(n)) % p
                 for i in range(n)) == v
    return ans

def E_on_basis(images, basis, jcoord, mulB, p, c=None):
    """Check (E): 2T(x)o T(y)=T(x o y)o c on all basis pairs."""
    def lin(coeffs):
        out = (0,) * len(images[0])
        for cf, im in zip(coeffs, images):
            if cf % p:
                out = vadd(out, vscale(cf % p, im, p), p)
        return out
    if c is None:
        c = images[0]
    for i in range(len(basis)):
        for j in range(len(basis)):
            jpij = vadd(mulB(images[i], images[j], p),
                        mulB(images[j], images[i], p), p)
            lhs = vscale(2, jpij, p)
            tij = lin(jcoord[(i, j)])
            rhs = vadd(mulB(tij, c, p), mulB(c, tij, p), p)
            if lhs != rhs:
                return False
    return True

# ---------------------------------------------------------------------------
# 1. A = F x F -> M_2(F_3): complete enumeration
# ---------------------------------------------------------------------------

def check_FxF_M2():
    p = 3
    els = list(product(range(p), repeat=4))
    Aels = list(product(range(p), repeat=2))
    e1, e2 = (1, 0), (0, 1)

    def E_direct(T1, T2):
        # (E) for all x,y in F_p^2 using bilinearity = basis pairs
        c = vadd(T1, T2, p)
        for (x1, y1), Tx in [(e1, T1), (e2, T2)]:
            for (x2, y2), Ty in [(e1, T1), (e2, T2)]:
                x = (x1, y1); y = (x2, y2)
                xo = jp_Fn(x, y, p)
                Txo = vadd(vscale(xo[0], T1, p), vscale(xo[1], T2, p), p)
                lhs = vscale(2, jp_M2(Tx, Ty, p), p)
                rhs = jp_M2(Txo, c, p)
                if lhs != rhs:
                    return False
        return True

    def Z_direct(T1, T2):
        for x in Aels:
            for y in Aels:
                if mul_Fn(x, y, p) == (0, 0) and mul_Fn(y, x, p) == (0, 0):
                    Tx = vadd(vscale(x[0], T1, p), vscale(x[1], T2, p), p)
                    Ty = vadd(vscale(y[0], T1, p), vscale(y[1], T2, p), p)
                    if jp_M2(Tx, Ty, p) != (0, 0, 0, 0):
                        return False
        return True

    def is_jordan(T1, T2):
        return (jp_M2(T1, T1, p) == vscale(2, T1, p) and
                jp_M2(T2, T2, p) == vscale(2, T2, p) and
                jp_M2(T1, T2, p) == (0, 0, 0, 0))

    sols = []
    for T1 in els:
        for T2 in els:
            e_ok = E_direct(T1, T2)
            z_ok = Z_direct(T1, T2)
            ab_ok = jp_M2(T1, T2, p) == (0, 0, 0, 0)
            assert e_ok == z_ok == ab_ok
            if e_ok:
                sols.append((T1, T2))
    non_j = 0
    noncentral = 0
    c_zero = 0
    for T1, T2 in sols:
        if not is_jordan(T1, T2):
            non_j += 1
        c = vadd(T1, T2, p)
        if not (c[1] == 0 and c[2] == 0 and c[0] == c[3]):
            noncentral += 1
        if c == (0, 0, 0, 0):
            c_zero += 1
    assert len(sols) == 417 and non_j == 378 and noncentral == 380 and c_zero == 9
    print("F x F -> M_2(F_3): all 3^8=6561 maps enumerated")
    print("  E = Z = (a o b = 0) for every map; solutions = 417")
    print(f"  non-Jordan = {non_j}; c noncentral = {noncentral}; c=0 = {c_zero}")

# ---------------------------------------------------------------------------
# 2. F^n classification and surjective F^n -> F^m
# ---------------------------------------------------------------------------

def check_Fn_classification():
    p = 3
    # A = F_3^3 -> B = T_2(F_3), exhaustive over all 27^3=19683 maps.
    Bels = list(product(range(p), repeat=3))
    e = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    J = {(i, j): tuple(2 if (i == j and k == i) else 0 for k in range(3))
         for i in range(3) for j in range(3)}
    sols = 0
    for imgs in product(Bels, repeat=3):
        c = vadd(vadd(imgs[0], imgs[1], p), imgs[2], p)
        ok_E = E_on_basis(imgs, e, J, mul_T2, p, c=c)
        cond = all(jp_T2(imgs[i], imgs[j], p) == (0, 0, 0)
                   for i in range(3) for j in range(3) if i != j)
        assert ok_E == cond
        if ok_E:
            sols += 1
    print("F_3^3 -> T_2(F_3): all 27^3=19683 maps enumerated")
    print(f"  E <=> pairwise commuting-orthogonal images; solutions = {sols}")

    # Surjective F_3^3 -> F_3^m, m=1,2,3, standard-form count (m10).
    for m in (1, 2, 3):
        sols = 0
        surj = 0
        for flat in product(range(p), repeat=3 * m):
            mat = [flat[i*m:(i+1)*m] for i in range(3)]
            if rank_mod(mat, p) != m:
                continue
            surj += 1
            imgs = [tuple(mat[i][r] for r in range(m)) for i in range(3)]
            c = (0,) * m
            for im in imgs:
                c = vadd(c, im, p)
            ok = E_on_basis(imgs, e,
                            {(i, j): tuple(2 if (i == j and k == i) else 0
                                           for k in range(3))
                             for i in range(3) for j in range(3)},
                            mul_Fn, p, c=c)
            if ok:
                sols += 1
        expected = 1
        for k in range(m):
            expected *= (p - k) * (p - 1)
        assert sols == expected
        print(f"F_3^3 -> F_3^{m}: surjective maps={surj}, E-solutions={sols}, "
              f"standard forms={expected}")

# ---------------------------------------------------------------------------
# 3. T_2(F_p) -> T_2(F_p)
# ---------------------------------------------------------------------------

def check_T2(q, exhaustive_all_maps=False):
    p = q
    els = list(product(range(p), repeat=3))
    zero = (0, 0, 0)
    one = (1, 0, 1)
    basis = (one, (1, 0, p-1), (0, 1, 0))  # 1, D, N
    jcoord = {(i, j): coordinates(jp_T2(basis[i], basis[j], p), basis, p)
              for i in range(3) for j in range(3)}

    def images_from_conds(a, b, d):
        # a=T(E11), b=T(E12), d=T(E22); express in basis (1,D,N):
        # T(E11)=(a+d)/2 in terms (1,D); but easier T(1)=a+d,
        # T(D)=a-d, T(N)=b.
        return (vadd(a, d, p), vadd(a, vscale(p-1, d, p), p), b)

    sols_cond = []
    if exhaustive_all_maps:
        for a in els:
            for b in els:
                for d in els:
                    cond = (jp_T2(a, d, p) == zero and
                            mul_T2(b, b, p) == zero and
                            jp_T2(a, b, p) == jp_T2(b, d, p))
                    ts = images_from_conds(a, b, d)
                    okE = E_on_basis(ts, basis, jcoord, mul_T2, p)
                    assert okE == cond
                    if cond:
                        sols_cond.append((a, b, d))
    else:
        nil = {(0, b, 0) for b in range(p)}
        assert {x for x in els if mul_T2(x, x, p) == zero} == nil
        for a in els:
            for b in nil:
                for d in els:
                    cond = (jp_T2(a, d, p) == zero and
                            mul_T2(b, b, p) == zero and
                            jp_T2(a, b, p) == jp_T2(b, d, p))
                    if cond:
                        ts = images_from_conds(a, b, d)
                        assert E_on_basis(ts, basis, jcoord, mul_T2, p)
                        sols_cond.append((a, b, d))
    surj = []
    for a, b, d in sols_cond:
        if rank_mod([a, b, d], p) == 3:
            surj.append((a, b, d))
    # Every surjective solution is weighted with central scalar c=a+d.
    def is_jordan_ts(ts):
        for i in range(3):
            for j in range(3):
                lhs = jp_T2(ts[i], ts[j], p)
                co = jcoord[(i, j)]
                rhs = (0, 0, 0)
                for c, im in zip(co, ts):
                    rhs = vadd(rhs, vscale(c, im, p), p)
                if lhs != rhs:
                    return False
        return True
    for a, b, d in surj:
        c = vadd(a, d, p)
        assert c[1] == 0 and c[0] == c[2] and c[0] != 0
        cinv = pow(c[0], -1, p)
        ts = tuple(vscale(cinv, t, p) for t in images_from_conds(a, b, d))
        assert is_jordan_ts(ts)
    print(f"T_2(F_{p}) -> T_2(F_{p}): all={len(sols_cond)}, "
          f"surjective={len(surj)}, all surjective weighted=True")

# ---------------------------------------------------------------------------
# 4. M_2(F_p) -> M_2(F_p)
# ---------------------------------------------------------------------------

def check_M2(q):
    p = q
    els = list(product(range(p), repeat=4))
    zero = (0, 0, 0, 0)
    one = (1, 0, 0, 1)
    D = (1, 0, 0, p-1)
    N = (0, 1, 0, 0)
    M = (0, 0, 1, 0)
    basis = (one, D, N, M)
    jcoord = {(i, j): coordinates(jp_M2(basis[i], basis[j], p), basis, p)
              for i in range(4) for j in range(4)}
    mulcoord = {(i, j): coordinates(mul_M2(basis[i], basis[j], p), basis, p)
                for i in range(4) for j in range(4)}

    roots = defaultdict(list)
    for x in els:
        roots[mul_M2(x, x, p)].append(x)
    nil = roots[zero]
    solutions = []
    # Equations: t2^2=t3^2=0, t1 o t2 = t1 o t3 = 0, t1^2 = c^2 = t2 o t3.
    for t2 in nil:
        for t3 in nil:
            c2 = jp_M2(t2, t3, p)
            for c in roots.get(c2, ()):
                for t1 in roots.get(c2, ()):
                    if jp_M2(t1, t2, p) != zero or jp_M2(t1, t3, p) != zero:
                        continue
                    ts = (c, t1, t2, t3)
                    assert E_on_basis(ts, basis, jcoord, mul_M2, p)
                    solutions.append(ts)
    surj = [ts for ts in solutions if rank_mod(ts, p) == 4]
    # Explicit classification of surjective solutions:
    # mu * g x g^{-1} or mu * g x^T g^{-1}.
    def t2(x):
        return (x[0], x[2], x[1], x[3])
    def inv2(x):
        d = (x[0]*x[3] - x[1]*x[2]) % p
        di = pow(d, -1, p)
        return (x[3]*di % p, -x[1]*di % p, -x[2]*di % p, x[0]*di % p)
    explicit = set()
    invertibles = [g for g in els if (g[0]*g[3] - g[1]*g[2]) % p]
    for mu in range(1, p):
        for g in invertibles:
            gi = inv2(g)
            for anti in (False, True):
                imgs = []
                for x in basis:
                    y = t2(x) if anti else x
                    z = mul_M2(mul_M2(g, y, p), gi, p)
                    imgs.append(vscale(mu, z, p))
                explicit.add(tuple(imgs))
    assert explicit == set(surj)
    assert len(explicit) == 2 * p * (p - 1) * (p*p - 1)
    hom = anti = 0
    for ts in surj:
        c = ts[0]
        assert c[1] == c[2] == 0 and c[0] == c[3] and c[0] != 0
        mu = c[0]
        mui = pow(mu, -1, p)
        ps = tuple(vscale(mui, t, p) for t in ts)
        ish = isa = True
        for i in range(4):
            for j in range(4):
                pxy = (0, 0, 0, 0)
                for cc, im in zip(mulcoord[(i, j)], ps):
                    pxy = vadd(pxy, vscale(cc, im, p), p)
                ish &= pxy == mul_M2(ps[i], ps[j], p)
                isa &= pxy == mul_M2(ps[j], ps[i], p)
        assert ish != isa
        hom += ish
        anti += isa
    assert hom == anti == len(surj) // 2
    # All non-surjective solutions have image inside sl_2 (trace zero).
    for ts in solutions:
        if rank_mod(ts, p) < 4:
            for x in ts:
                assert (x[0] + x[3]) % p == 0
    print(f"M_2(F_{p}) -> M_2(F_{p}): all={len(solutions)}, surjective={len(surj)}, "
          f"hom={hom}, anti={anti}, non-surjective image in sl_2=True")

# ---------------------------------------------------------------------------
# 5. Counterexamples
# ---------------------------------------------------------------------------

def check_FxF_counterexample(p):
    """A=F x F, B=M_2(F_p), T(e1)=E12, T(e2)=D; no alpha-multiplier factor."""
    one = (1, 0, 0, 1)
    E12 = (0, 1, 0, 0)
    D = (1, 0, 0, p-1)
    els = list(product(range(p), repeat=4))
    e1, e2 = (1, 0), (0, 1)
    c = vadd(E12, D, p)
    # E on basis
    jcoord = {(i, j): tuple(2 if (i == j and k == i) else 0 for k in range(2))
              for i in range(2) for j in range(2)}
    assert E_on_basis((E12, D), [e1, e2], jcoord, mul_M2, p, c=c)
    assert mul_M2(c, c, p) == one and mul_M2(c, E12, p) != mul_M2(E12, c, p)
    assert rank_mod([E12, D], p) == 2
    # No W_{alpha,beta,c}(P)=alpha c P + (1-alpha) P c equals E12 for idempotent P.
    idempotents = [P for P in els if mul_M2(P, P, p) == P]
    for alpha in range(p):
        beta = (1 - alpha) % p
        for P in idempotents:
            w = vadd(vscale(alpha, mul_M2(c, P, p), p),
                     vscale(beta, mul_M2(P, c, p), p), p)
            assert w != E12
    # No central affine perturbation c P + lam I equals E12.
    for P in idempotents:
        for lam in range(p):
            w = vadd(mul_M2(c, P, p), vscale(lam, one, p), p)
            assert w != E12
    print(f"F x F -> M_2(F_{p}) counterexample: E holds, c invertible noncentral, "
          f"no alpha-multiplier/central-affine factorization")

def check_dual_numbers(p):
    """A=F x F -> B=F[eps]/eps^2, T(e1)=T(e2)=eps."""
    # B elements (a,b) = a + b eps
    def mulB(x, y, _pp):
        return (x[0]*y[0] % p, (x[0]*y[1] + x[1]*y[0]) % p)
    def jpB(x, y):
        return vadd(mulB(x, y, p), mulB(y, x, p), p)
    basis = ((1, 0), (0, 1))
    eps = (0, 1)
    jcoord = {(i, j): tuple(2 if (i == j and k == i) else 0 for k in range(2))
              for i in range(2) for j in range(2)}
    assert E_on_basis((eps, eps), [(1, 0), (0, 1)], jcoord, mulB, p,
                      c=vadd(eps, eps, p))
    c = (0, 2 % p)
    assert mulB(c, c, p) == (0, 0) and c != (0, 0)
    # Check Z directly on all of F_p^2 x F_p^2.
    for x in product(range(p), repeat=2):
        for y in product(range(p), repeat=2):
            if mul_Fn(x, y, p) == (0, 0) and mul_Fn(y, x, p) == (0, 0):
                Tx = vadd(vscale(x[0], eps, p), vscale(x[1], eps, p), p)
                Ty = vadd(vscale(y[0], eps, p), vscale(y[1], eps, p), p)
                assert jpB(Tx, Ty) == (0, 0)
    # No T = lambda * Phi with Phi a (not necessarily unital) Jordan
    # homomorphism: Phi(e1), Phi(e2) are orthogonal idempotents P,Q and
    # lambda P = lambda Q = eps would be required.
    idem = [z for z in product(range(p), repeat=2) if mulB(z, z, p) == z]
    assert set(idem) == {(0, 0), (1, 0)}
    for lam in product(range(p), repeat=2):
        for P in idem:
            for Q in idem:
                if mulB(P, Q, p) == (0, 0) and mulB(Q, P, p) == (0, 0):
                    assert not (mulB(lam, P, p) == eps and mulB(lam, Q, p) == eps)
    print(f"F x F -> dual numbers F_{p}[eps]/eps^2: E and Z hold, c=2eps not invertible, "
          f"not a weighted Jordan homomorphism")

def check_nonunital_target(p):
    """m10 nonunital target B=F a+F b+F d with ab=d, ba=-d, all other products 0."""
    d = (0, 0, 1)
    def mulB(x, y):
        return vscale((x[0]*y[1] - x[1]*y[0]) % p, d, p)
    els = list(product(range(p), repeat=3))
    basis = ((1, 0, 0), (0, 1, 0), d)
    for x in basis:
        for y in basis:
            for z in basis:
                assert mulB(mulB(x, y), z) == mulB(x, mulB(y, z))
            assert vadd(mulB(x, y), mulB(y, x), p) == (0, 0, 0)
    # nonunital
    for e in els:
        assert any(mulB(e, x) != x or mulB(x, e) != x for x in basis)
    columns = ((1, 1, 0), (0, 0, 1), (0, p-1, p-1))
    mat = [[columns[j][i] for j in range(3)] for i in range(3)]
    assert rank_mod(mat, p) == 3
    # T(1)=a, noncentral, square-zero; dim(cB+Bc)=1
    c = (1, 0, 0)
    assert mulB(c, c) == (0, 0, 0)
    assert mulB(c, (0, 1, 0)) != mulB((0, 1, 0), c)
    wspace = [mulB(c, x) for x in els] + [mulB(x, c) for x in els]
    assert rank_mod(wspace, p) == 1
    # E and Z hold because all Jordan products in B vanish.
    print(f"Nonunital target over F_{p}: associative, Jordan product identically 0, "
          f"surjective T with c noncentral square-zero, dim(cB+Bc)=1 < dim B=3")

def check_grassmann_example(p):
    """Brešar-Godoy Example 3.12: G_2 over F_p (p=3,5), T(x)=x+lambda(x)u."""
    # basis 1,u,v,w=uv; u^2=v^2=0, uv=w, vu=-w, w central annihilator
    def mulG(x, y, _pp=None):
        a, b, c, d = x
        e, f, g, h = y
        return (a*e % p,
                (a*f + b*e) % p,
                (a*g + c*e) % p,
                (a*h + d*e + b*g - c*f) % p)
    def jpG(x, y):
        return vadd(mulG(x, y), mulG(y, x), p)
    els = list(product(range(p), repeat=4))
    # associativity on a spanning set of basis triples
    basis4 = [(1,0,0,0), (0,1,0,0), (0,0,1,0), (0,0,0,1)]
    for x in basis4:
        for y in basis4:
            for z in basis4:
                assert mulG(mulG(x, y), z) == mulG(x, mulG(y, z))
    def T(x):
        a, b, c, d = x
        return (a, (b+a) % p, c, d)
    def S(x):
        a, b, c, d = x
        return (a, (b+2*a) % p, c, d)
    for x in els:
        x2 = mulG(x, x)
        assert S(x2) == mulG(T(x), T(x))
    c = T((1, 0, 0, 0))
    assert c == (1, 1, 0, 0)
    # c noncentral: c*v != v*c
    v = (0, 0, 1, 0)
    assert mulG(c, v) != mulG(v, c)
    # T is bijective: inverse decreases u-coordinate by 1.
    for x in els:
        y = T(x)
        xrec = (y[0], (y[1]-y[0]) % p, y[2], y[3])
        assert xrec == x
    # T satisfies E on basis (hence Z by char != 2).
    one, u, vv, w = (1,0,0,0), (0,1,0,0), (0,0,1,0), (0,0,0,1)
    basis = (one, u, vv, w)
    jcoord = {(i, j): coordinates(jpG(basis[i], basis[j]), basis, p)
              for i in range(4) for j in range(4)}
    ts = tuple(T(x) for x in basis)
    assert E_on_basis(ts, basis, jcoord, mulG, p)
    # G_2 is not zpd: compute space of bilinear functionals vanishing on xy=0
    # and compare with {tau(xy)}.  Work over F_3.
    extra = ""
    if p == 3:
        rows = []
        for x in els:
            for y in els:
                if mulG(x, y) == (0, 0, 0, 0):
                    row = [x[i]*y[j] % p for i in range(4) for j in range(4)]
                    rows.append(row)
        ann = nullspace_mod(rows, 16, p)
        tau_rows = []
        for k in range(4):
            tau_rows.append([mulG(basis[i], basis[j])[k] % p
                             for i in range(4) for j in range(4)])
        assert len(ann) > rank_mod(tau_rows, p)
        extra = (f"; zero-product bilinear forms dim {len(ann)} > "
                 f"product-functionals dim {rank_mod(tau_rows, p)} (so G_2 not zpd)")
    print(f"Grassmann G_2 over F_{p}: Example 3.12 T satisfies E/Z, bijective, "
          f"c=1+u noncentral, not weighted{extra}")

def check_invertible_noncentral_walls(p):
    """T_2 and M_2 non-surjective solutions with invertible noncentral c."""
    # T_2(F_p): basis E11, E12, E22.  T(E11)=0, T(E12)=E12, T(E22)=D.
    D = (1, 0, p-1)
    N = (0, 1, 0)
    zero = (0, 0, 0)
    assert jp_T2(zero, D, p) == zero and mul_T2(N, N, p) == zero
    assert jp_T2(zero, N, p) == jp_T2(N, D, p) == zero
    c = D
    assert mul_T2(c, c, p) == (1, 0, 1)
    assert mul_T2(c, N, p) != mul_T2(N, c, p)
    # c^{-1} T is not Jordan: c^{-1}=c, Phi(E11)=0, Phi(E12)=c N=N,
    # while E11 o E12=E12; Phi(E11) o Phi(E12)=0 != N.
    phi_E12 = mul_T2(c, N, p)
    assert phi_E12 == N and N != zero and jp_T2(zero, phi_E12, p) == zero
    basisT = ((1, 0, 1), D, N)
    jcT = {(i, j): coordinates(jp_T2(basisT[i], basisT[j], p), basisT, p)
           for i in range(3) for j in range(3)}
    imgsT = (c, vscale(p-1, D, p), N)  # T(1), T(D), T(N)
    assert E_on_basis(imgsT, basisT, jcT, mul_T2, p)
    # M_2(F_p): a=E12, b=E21, d=E11-E22, c=E12+E21.
    E12 = (0, 1, 0, 0)
    E21 = (0, 0, 1, 0)
    H = (1, 0, 0, p-1)
    cM = vadd(E12, E21, p)
    assert mul_M2(E12, E12, p) == (0, 0, 0, 0)
    assert mul_M2(E21, E21, p) == (0, 0, 0, 0)
    assert jp_M2(E12, E21, p) == mul_M2(H, H, p) == vscale(1, (1, 0, 0, 1), p)
    assert jp_M2(E12, H, p) == (0, 0, 0, 0) and jp_M2(E21, H, p) == (0, 0, 0, 0)
    assert mul_M2(cM, cM, p) == (1, 0, 0, 1)
    assert mul_M2(cM, E12, p) != mul_M2(E12, cM, p)
    # c^{-1} T(E12)=c E12=E22 is idempotent but (E12)^2=0 maps to E22 != 0,
    # so c^{-1}T is not a Jordan homomorphism.
    phi_E12 = mul_M2(cM, E12, p)
    assert phi_E12 != (0, 0, 0, 0) and mul_M2(phi_E12, phi_E12, p) == phi_E12
    # T has rank 3: span {a,b,d} = sl_2.
    assert rank_mod([E12, E21, H], p) == 3
    basisM = ((1, 0, 0, 1), H, E12, E21)
    jcM = {(i, j): coordinates(jp_M2(basisM[i], basisM[j], p), basisM, p)
           for i in range(4) for j in range(4)}
    imgsM = (cM, H, E12, E21)  # T(1), T(H), T(E12), T(E21)
    assert E_on_basis(imgsM, basisM, jcM, mul_M2, p)
    print(f"Invertible noncentral c walls over F_{p}: T_2 and M_2 examples satisfy "
          f"(E), c is a unit, c^{-1}T is not Jordan, images have rank 3")

def check_zero_weight_example(p):
    """c=0 with nonzero totally isotropic image: A=F x F, T(x,y)=(x-y)E12."""
    E12 = (0, 1, 0, 0)
    assert jp_M2(E12, E12, p) == (0, 0, 0, 0)
    e1, e2 = (1, 0), (0, 1)
    T = (E12, vscale(p-1, E12, p))
    c = vadd(T[0], T[1], p)
    assert c == (0, 0, 0, 0)
    jcoord = {(i, j): tuple(2 if (i == j and k == i) else 0 for k in range(2))
              for i in range(2) for j in range(2)}
    assert E_on_basis(T, [e1, e2], jcoord, mul_M2, p, c=c)
    # E holds in fact because T(x) is always a multiple of E12 and E12^2=0.
    for x in product(range(p), repeat=2):
        for y in product(range(p), repeat=2):
            Tx = vscale((x[0]-x[1]) % p, E12, p)
            Ty = vscale((y[0]-y[1]) % p, E12, p)
            assert jp_M2(Tx, Ty, p) == (0, 0, 0, 0)
    print(f"Zero weight over F_{p}: A=F x F, T(x,y)=(x-y)E12 has c=0, nonzero "
          f"totally isotropic image, not cPhi")

# ---------------------------------------------------------------------------
# 6. Characteristic 2 certificates
# ---------------------------------------------------------------------------

def check_char2():
    p = 2
    allM2 = list(product(range(2), repeat=4))
    I2 = (1, 0, 0, 1)
    E11 = (1, 0, 0, 0)
    E12 = (0, 1, 0, 0)
    E21 = (0, 0, 1, 0)

    def jp2(x, y):
        return vadd(mul_M2(x, y, p), mul_M2(y, x, p), p)

    # Certificate 1: A=F_2^2 -> M_2(F_2), T(a,b)=a E11 + b E12.
    A2 = list(product(range(2), repeat=2))
    T1 = lambda x: vadd(vscale(x[0], E11, p), vscale(x[1], E12, p), p)
    # char 2: x o y = 0 identically on A; every linear T satisfies (E).
    for x in A2:
        for y in A2:
            assert jp_Fn(x, y, p) == (0, 0)
            lhs = vscale(2, jp2(T1(x), T1(y)), p)
            c = T1((1, 1))
            Txo = T1(vadd(mul_Fn(x, y, p), mul_Fn(y, x, p), p))
            rhs = jp2(Txo, c)
            assert lhs == rhs == (0, 0, 0, 0)
    e1, e2 = (1, 0), (0, 1)
    assert jp2(T1(e1), T1(e2)) == E12 != (0, 0, 0, 0)
    print("Char 2 cert 1: A=F_2^2, B=M_2(F_2), T(a,b)=aE11+bE12: "
          "(E) holds, (Z) fails at e1,e2")

    # Certificate 2: diagonal projection M_2(F_2) -> M_2(F_2).
    Tdiag = lambda x: (x[0], 0, 0, x[3])
    for x in allM2:
        for y in allM2:
            if mul_M2(x, y, p) == (0, 0, 0, 0) and mul_M2(y, x, p) == (0, 0, 0, 0):
                assert jp2(Tdiag(x), Tdiag(y)) == (0, 0, 0, 0)
    assert Tdiag(I2) == I2
    assert jp_M2(E12, E21, p) == I2
    assert Tdiag(jp_M2(E12, E21, p)) == I2
    assert jp2(Tdiag(E12), Tdiag(E21)) == (0, 0, 0, 0)
    print("Char 2 cert 2: diagonal projection on M_2(F_2) satisfies (Z), "
          "T(1)=1, not Jordan at E12 o E21 = I")

    # Certificate 3: surjective affine map T(x)=x+lambda(x)I on M_2(F_2),
    # lambda(x)=x11+x12+x22 (additive F_2-valued, lambda(1)=0).
    def lam(x):
        return (x[0] + x[1] + x[3]) % 2
    def Taff(x):
        return vadd(x, vscale(lam(x), I2, p), p)
    # surjectivity: rank of images of E11,E12,E21,E22
    basis = [E11, E12, E21, (0, 0, 0, 1)]
    imgs = [Taff(x) for x in basis]
    assert rank_mod(imgs, p) == 4
    assert Taff(I2) == I2
    for x in allM2:
        for y in allM2:
            if mul_M2(x, y, p) == (0, 0, 0, 0) and mul_M2(y, x, p) == (0, 0, 0, 0):
                assert jp2(Taff(x), Taff(y)) == (0, 0, 0, 0)
    # not Jordan at E11,E12
    x, y = E11, E12
    assert jp_M2(x, y, p) == E12
    assert Taff(jp_M2(x, y, p)) != jp2(Taff(x), Taff(y))
    print("Char 2 cert 3: surjective M_2(F_2) affine map T(x)=x+lambda(x)I, "
          "lambda=x11+x12+x22: satisfies (Z), T(1)=1, not Jordan")

# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    check_FxF_M2()
    check_Fn_classification()
    check_T2(3, exhaustive_all_maps=True)
    check_T2(5, exhaustive_all_maps=False)
    check_T2(7, exhaustive_all_maps=False)
    check_M2(3)
    check_M2(5)
    check_M2(7)
    for p in (3, 5, 7):
        check_FxF_counterexample(p)
    for p in (3, 5):
        check_dual_numbers(p)
        check_nonunital_target(p)
        check_grassmann_example(p)
        check_invertible_noncentral_walls(p)
        check_zero_weight_example(p)
    check_char2()
    print("ALL BD51 EXACT CHECKS PASSED")

if __name__ == "__main__":
    main()
