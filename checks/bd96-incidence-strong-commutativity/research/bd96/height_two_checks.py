#!/usr/bin/env python3
"""Exact checks for the height-two four-point results (BD-96 part 2).

Sections:
  A. Symbolic over Z (sympy): the displayed commutator rows, the 2x2 and
     3x3 minors used in the T4a/T4b arbitrary-field proof, and the two
     conjugation formulas.
  B. Exact finite cross-check of the commutator rows against the incidence
     algebra multiplication for all quotient representatives over F_2,F_3.
  C. Centred enumeration for T4a/T4b (F_2,F_3) and D9a/D9b/D9c (F_3):
     all abelian 4-spaces containing Z, filtered by the centralizer spectrum;
     check the two height-two hypotheses (H1) no bad non-bridge cover
     projection, (H2) t_xv nonzero on every non-cover interval; then run
     the constructive height-two normalizer (bridge shift + inner cover
     elimination + inner non-cover elimination) and verify Ad S(E)=D.

All arithmetic in B,C is exact modulo 2 or 3.  No floating point or
randomized checks.
"""
import itertools
import os
import sys
from collections import Counter

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from spectrum_incidence import Incidence, rref, elements
from height_one import source_equations_ok
from d9_f3_scan import isotropic_containing_Z, centralizer_dim_fast

CASES = {
    "T4a": [(0, 1), (0, 2), (0, 3), (1, 2)],
    "T4b": [(0, 1), (0, 2), (1, 2), (3, 2)],
    "D9a": [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)],
    "D9b": [(0, 1), (0, 2), (0, 3), (1, 2), (3, 2)],
    "D9c": [(0, 1), (0, 2), (1, 2), (3, 1), (3, 2)],
}

# ---------------------------------------------------------------------------
# A. Symbolic T4a/T4b checks
# ---------------------------------------------------------------------------
H0, H1, H2, H3, A, B, C, D = sp.symbols("H0 H1 H2 H3 A B C D")
COLS = (H0, H1, H2, H3, A, B, C, D)
d0, d1, d2, d3, x, y, z, w = sp.symbols("d0 d1 d2 d3 x y z w")


def commutator_matrix(case):
    """Rows are outputs (01,12,leaf,02); columns are (H0,H1,H2,H3,A,B,C,D)."""
    R1 = -x*H0 + x*H1 + (d0-d1)*A
    R2 = -y*H1 + y*H2 + (d1-d2)*B
    if case == "T4a":
        R3 = -w*H0 + w*H3 + (d0-d3)*D
    else:
        R3 = w*H2 - w*H3 + (d3-d2)*D
    R4 = -z*H0 + z*H2 - y*A + x*B + (d0-d2)*C
    rows = (R1, R2, R3, R4)
    return sp.Matrix([[sp.expand(r).coeff(v) for v in COLS] for r in rows])


def minor(M, rows, cols):
    return sp.factor(M.extract(rows, cols).det())


def check_minor(M, rows, cols, expected):
    got = minor(M, rows, cols)
    assert sp.expand(got - expected) == 0, (rows, cols, got, expected)
    print("  minor", tuple(i + 1 for i in rows),
          tuple(str(COLS[i]) for i in cols), "=", got)


def symbolic_checks():
    print("== A. Symbolic T4a/T4b identities over Z ==")
    for case in ("T4a", "T4b"):
        M = commutator_matrix(case)
        a, b = d0 - d1, d1 - d2
        print(" rank-one minors", case)
        check_minor(M, (0, 3), (0, 5), -x**2)
        check_minor(M, (1, 3), (1, 4), y**2)
        check_minor(M, (0, 1), (4, 5), a*b)
        check_minor(M, (0, 3), (4, 6), a*(a+b))
        check_minor(M, (1, 3), (5, 6), b*(a+b))

        print(" bad cover (0,1) minors", case)
        M = commutator_matrix(case).subs({d1: d0, x: 1})
        check_minor(M, (0, 1, 3), (0, 1, 4), -y**2)
        if case == "T4a":
            check_minor(M, (0, 2, 3), (0, 1, 5), w)
            check_minor(M, (0, 2, 3), (0, 5, 7), d0 - d3)
        else:
            check_minor(M, (0, 2, 3), (0, 3, 5), w)
            check_minor(M, (0, 2, 3), (0, 5, 7), d3 - d2)
        check_minor(M, (0, 1, 3), (0, 5, 6), -(d0 - d2)**2)

        print(" bad cover (1,2) minors", case)
        M = commutator_matrix(case).subs({d2: d1, y: 1})
        check_minor(M, (0, 1, 3), (0, 1, 5), x**2)
        if case == "T4a":
            check_minor(M, (1, 2, 3), (0, 1, 4), w)
            check_minor(M, (1, 2, 3), (1, 4, 7), d3 - d0)
        else:
            check_minor(M, (1, 2, 3), (1, 2, 4), w)
            check_minor(M, (1, 2, 3), (1, 4, 7), d1 - d3)
        check_minor(M, (0, 1, 3), (1, 4, 6), (d1 - d0)**2)

    mu, nu, dx, dy, u = sp.symbols("mu nu dx dy u")
    v = sp.Matrix([[1, mu], [0, 1]])
    a2 = sp.Matrix([[dx, u], [0, dy]])
    got = sp.simplify(v * a2 * v.inv())
    assert sp.expand(got[0, 1] - (u - mu*(dx - dy))) == 0
    assert got[0, 0] == dx and got[1, 1] == dy
    print("  cover conjugation: u^+ = u - mu*(dx-dy), diagonal unchanged")

    d1s, z0 = sp.symbols("d1s z0")
    v = sp.Matrix([[1, 0, nu], [0, 1, 0], [0, 0, 1]])
    a3 = sp.Matrix([[d0, 0, z0], [0, d1s, 0], [0, 0, d2]])
    got = sp.simplify(v * a3 * v.inv())
    assert sp.expand(got[0, 2] - (z0 - nu*(d0 - d2))) == 0
    assert got[0, 1] == 0 and got[1, 2] == 0
    assert got[0, 0] == d0 and got[1, 1] == d1s and got[2, 2] == d2
    print("  non-cover conjugation: z^+ = z - nu*t02, covers stay zero")


def numeric_rows(case, q, Ainc):
    vals = {str(s): q[Ainc.diag[i]] for i, s in enumerate((d0, d1, d2, d3))}
    vals.update({str(x): q[Ainc.idx[(0, 1)]],
                 str(y): q[Ainc.idx[(1, 2)]],
                 str(z): q[Ainc.idx[(0, 2)]]})
    leaf = (0, 3) if case == "T4a" else (3, 2)
    vals[str(w)] = q[Ainc.idx[leaf]]
    M = commutator_matrix(case)
    return [[int(M[i, j].subs(vals)) % Ainc.p for j in range(8)]
            for i in range(4)]


def quotient_representatives(A):
    """Canonical representatives of Q=A/Z: last diagonal coordinate set to 0."""
    drop = A.diag[-1]
    keep = [k for k in range(A.N) if k != drop]
    for vals in itertools.product(range(A.p), repeat=len(keep)):
        v = [0] * A.N
        for k, c in zip(keep, vals):
            v[k] = c
        yield tuple(v)


def finite_matrix_checks():
    print("== B. Finite commutator-row rank cross-check ==")
    for case in ("T4a", "T4b"):
        for p in (2, 3):
            Ainc = Incidence(p, 4, CASES[case])
            count = 0
            for q in quotient_representatives(Ainc):
                got = len(rref(numeric_rows(case, q, Ainc), p, 8))
                # centralizer_dim_fast(A,q) = N - rank(ad_q) = N - got.
                expected = Ainc.N - centralizer_dim_fast(Ainc, q)
                assert got == expected, (case, p, q, got, expected)
                count += 1
            print("  ", case, "F_" + str(p), "quotient elements", count, "PASS")


# ---------------------------------------------------------------------------
# C. General height-two normalizer and centred finite scans
# ---------------------------------------------------------------------------
def bridge_cut(A, cover):
    """cut values for a bridge cover, or None if the cover is not a bridge."""
    adj = [[] for _ in range(A.n)]
    for u, v in A.strict:
        if (u, v) == cover:
            continue
        adj[u].append(v)
        adj[v].append(u)
    x, y = cover
    seen = {x}
    stack = [x]
    while stack:
        u = stack.pop()
        for v in adj[u]:
            if v not in seen:
                seen.add(v)
                stack.append(v)
    if y in seen:
        return None
    return [1 if z in seen else 0 for z in range(A.n)]


def height_two_normalizer(A, E):
    """Constructive normalization under hypotheses (H1),(H2) for height 2."""
    p = A.p
    zero = (0,) * A.N
    covers = [c for c in A.strict if A.is_cover(c)]
    noncovers = [c for c in A.strict if not A.is_cover(c)]
    alpha = [zero for _ in range(A.N)]
    mu = {}
    for c in covers:
        x, y = c
        b = A.idx[c]
        projections = [((a[A.diag[x]] - a[A.diag[y]]) % p, a[b] % p)
                       for a in E]
        nonzero = [v for v in projections if v != (0, 0)]
        if not nonzero:
            mu[c] = 0
            continue
        t0, u0 = nonzero[0]
        for t, u in projections:
            assert (t0 * u - t * u0) % p == 0, ("local projection dim 2", c)
        if t0:
            mu[c] = u0 * pow(t0, -1, p) % p
        else:
            cut = bridge_cut(A, c)
            assert cut is not None, ("H1 failed: bad non-bridge cover", c)
            alpha[b] = A.diagonal(cut)
            mu[c] = 1
    assert source_equations_ok(A, alpha), "constructed shift fails (5)-(9)"

    # inner elimination of all cover radical coordinates
    v0 = list(A.unit)
    for c in covers:
        v0[A.idx[c]] = mu[c] % p
    v0 = tuple(v0)
    im0 = A.inner_images(v0)
    E2 = [A.apply_linear_images(im0, A.apply_shift(alpha, a)) for a in E]
    for a in E2:
        for c in covers:
            assert a[A.idx[c]] % p == 0, ("cover coordinate remains", c, a)

    # non-cover proportionality and simultaneous inner elimination
    nu = {}
    for c in noncovers:
        x, y = c
        b = A.idx[c]

        def tc(a):
            return (a[A.diag[x]] - a[A.diag[y]]) % p

        anchor = next((a for a in E2 if tc(a)), None)
        assert anchor is not None, ("H2 failed: t vanishes on non-cover", c)
        nu[c] = anchor[b] * pow(tc(anchor), -1, p) % p
        for a in E2:
            assert (a[b] - nu[c] * tc(a)) % p == 0, ("noncover not proportional", c)
    v1 = list(A.unit)
    for c in noncovers:
        v1[A.idx[c]] = nu[c] % p
    v1 = tuple(v1)
    im1 = A.inner_images(v1)
    E3 = [A.apply_linear_images(im1, a) for a in E2]
    for a in E3:
        assert all(a[j] % p == 0 for j in A.rad), ("radical remains", a)
    assert rref(E3, p, A.N) == A.D, "normalized image is not D"
    return alpha, v0, v1


def finite_height_two_scans():
    print("== C. Centred finite scans and height-two normalization ==")
    plan = [("T4a", 2), ("T4a", 3), ("T4b", 2), ("T4b", 3),
            ("D9a", 3), ("D9b", 3), ("D9c", 3)]
    expected_candidates = {("T4a", 2): 24, ("T4a", 3): 108,
                           ("T4b", 2): 24, ("T4b", 3): 108,
                           ("D9a", 3): 243, ("D9b", 3): 243,
                           ("D9c", 3): 243}
    for name, p in plan:
        A = Incidence(p, 4, CASES[name])
        N = A.N
        keep, iso = isotropic_containing_Z(A)
        delta = A.diagonal([1] * 4)

        def lift(q):
            v = [0] * N
            for c, k in zip(q, keep):
                v[k] = c
            return tuple(v)

        cache = {a: centralizer_dim_fast(A, a)
                 for a in elements(tuple(A.basis), p, N)}
        target = tuple(sorted(cache[d] for d in elements(A.D, p, N)))
        candidates = []
        selfc = 0
        for W in iso:
            E = rref([delta] + [lift(w) for w in W], p, N)
            if N - len(rref(A.centralizer_rows(E), p, N)) != 4:
                continue
            selfc += 1
            if tuple(sorted(cache[a] for a in elements(E, p, N))) != target:
                continue
            candidates.append(E)
        assert len(candidates) == expected_candidates[(name, p)]
        normal = 0
        for E in candidates:
            height_two_normalizer(A, E)
            normal += 1
        print(f"  {name} F_{p}: centred_abelian={len(iso)} "
              f"self_centralizing={selfc} candidates={len(candidates)} "
              f"normalized={normal} blocked={len(candidates)-normal}")


def main():
    symbolic_checks()
    finite_matrix_checks()
    finite_height_two_scans()
    print("ALL HEIGHT-TWO EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
