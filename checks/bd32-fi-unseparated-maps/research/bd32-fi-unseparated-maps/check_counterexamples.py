#!/usr/bin/env python3
"""Exact certificate checks for the counterexamples and reconstruction formulas
of results/bd32-fi-unseparated-maps.md.

All computation is exact: noncommutative integer polynomials (dictionaries
word -> int), 2x2 matrices over F_2, and upper-triangular matrices over F_2
and F_3.  No floating point and no randomized checks.
"""
from collections import defaultdict
from itertools import product


# ---------- noncommutative integer polynomials ----------
class Poly:
    def __init__(self, terms=None):
        self.t = {w: c for w, c in (terms or {}).items() if c}

    def __add__(self, o):
        r = defaultdict(int, self.t)
        for w, c in o.t.items():
            r[w] += c
        return Poly(r)

    def __neg__(self):
        return Poly({w: -c for w, c in self.t.items()})

    def __sub__(self, o):
        return self + (-o)

    def __mul__(self, o):
        r = defaultdict(int)
        for w, c in self.t.items():
            for v, d in o.t.items():
                r[w + v] += c * d
        return Poly(r)

    def scale(self, c):
        return Poly({w: c * v for w, v in self.t.items()})

    def is_zero(self):
        return not self.t


def sym(s):
    return Poly({(s,): 1})


ONE = Poly({(): 1})


def variables(names):
    return [sym(s) for s in names]


def check_c4_example():
    """m11 free-algebra four-cycle example (normalized SP_4, characteristic 0)."""
    x, y, z, w, a, d, q, g, v, f = variables(list("xyzwadqgvf"))
    E1, F1 = ONE, y * v * z * w - g * y * q * z * w * d
    E2, F2 = x * g + a * x, q * z * w * d
    E3, F3 = -a * x * y * q, f * w + w * d
    E4, F4 = -x * y * v * z + a * x * y * q * z * f, ONE
    T = [E1 * x * F1, E2 * y * F2, E3 * z * F3, E4 * w * F4]
    A, B, C, D = x * y * v * z * w, x * g * y * q * z * w * d, a * x * y * q * z * w * d, a * x * y * q * z * f * w
    assert T[0].t == (A - B).t and T[1].t == (B + C).t
    assert T[2].t == (-C - D).t and T[3].t == (D - A).t
    total = T[0] + T[1] + T[2] + T[3]
    assert total.is_zero()
    words = [set(p.t) for p in (A, B, C, D)]
    assert all(len(s) == 1 for s in words)
    assert len({next(iter(s)) for s in words}) == 4
    # Atomic cancellation edges: A in T1,T4; B in T1,T2; C in T2,T3; D in T3,T4.
    edges = set()
    occ = defaultdict(list)
    for i, term in enumerate(T, 1):
        for wd, coef in term.t.items():
            occ[wd].append((i, coef))
    for wd, places in occ.items():
        assert len(places) == 2 and places[0][1] == -places[1][1]
        edges.add(tuple(sorted((places[0][0], places[1][0]))))
    assert edges == {(1, 2), (2, 3), (3, 4), (1, 4)}
    print("PASS free-algebra C4 counterexample (m11): T1=A-B, T2=B+C, T3=-C-D, T4=D-A, sum 0, graph C4")


def check_disjoint_pairs():
    """Explicit disjoint pair cancellation for normalized SP_4 over any unital ring.
    E1=1, F1=p x2 B(x3,x4), E2=-x1 p, F2=B, E3=C(x1,x2), F3=q x4, E4=-C x3 q, F4=1."""
    x1, x2, x3, x4, p, q, b, c = variables(list("xyzwpqbc"))
    B = x3 * x4 + ONE          # polynomial in (x3,x4)
    C = x1 * x2 + ONE          # polynomial in (x1,x2)
    E1, F1 = ONE, p * x2 * B
    E2, F2 = -x1 * p, B
    E3, F3 = C, q * x4
    E4, F4 = -C * x3 * q, ONE
    total = E1 * x1 * F1 + E2 * x2 * F2 + E3 * x3 * F3 + E4 * x4 * F4
    assert total.is_zero()
    # Not an endpoint star at 1: E3 has a constant term (every left-star E3 is x1*(-P)).
    assert any(len(w) == 0 or w[0] != 'x' for w in C.t)
    # Not an endpoint star at 4: F1 = p x2 (x3 x4 + 1) has a reduced word ending in x2, not x4.
    assert any(w[-1] != 'w' for w in F1.t)
    print("PASS disjoint pair cancellation for SP_4: F1 = p x2 B(x3,x4), E2 = -x1 p, F2 = B, "
          "E3 = C(x1,x2), F3 = q x4, E4 = -C x3 q, F4 = 1, sum 0")


def check_char2_path_symbolic():
    """m12 characteristic-2 path counterexample: sum over Z equals 2(A+B+C)."""
    x1, x2, x3, x4 = variables(list("xyzw"))
    E1, F1 = ONE, x3
    E2, F2 = ONE, x3 + x4
    E3, F3 = x1 + x2, ONE
    E4, F4 = x2, ONE
    T = [E1 * x1 * F1, E2 * x2 * F2, E3 * x3 * F3, E4 * x4 * F4]
    total = T[0] + T[1] + T[2] + T[3]
    A, B, C = x1 * x3, x2 * x3, x2 * x4
    assert total.t == (A + B + C).scale(2).t
    # mod 2 every coefficient is even
    assert all(c % 2 == 0 for c in total.t.values())
    print("PASS characteristic-2 path counterexample (m12): T1=A, T2=B+C, T3=A+B, T4=C, "
          "sum = 2(A+B+C), hence 0 mod 2")


# ---------- M_2(F_2) exhaustive check of the path example ----------
def m2_f2_mul_table():
    def dec(m):
        return [(m >> i) & 1 for i in range(4)]
    def enc(e):
        return sum(v << i for i, v in enumerate(e))
    T = [[0] * 16 for _ in range(16)]
    for x in range(16):
        a, b, c, d = dec(x)
        for y in range(16):
            e, f, g, h = dec(y)
            T[x][y] = enc([(a * e + b * g) % 2, (a * f + b * h) % 2,
                           (c * e + d * g) % 2, (c * f + d * h) % 2])
    return T


def check_char2_path_m2f2():
    MUL = m2_f2_mul_table()
    ZERO = 0
    failures = 0
    for xs in product(range(16), repeat=4):
        x1, x2, x3, x4 = xs
        t1 = MUL[x1][x3]
        t2 = MUL[x2][x3 ^ x4]
        t3 = MUL[x1 ^ x2][x3]
        t4 = MUL[x2][x4]
        if (t1 ^ t2 ^ t3 ^ t4) != ZERO:
            failures += 1
    assert failures == 0
    print("PASS characteristic-2 path example on M_2(F_2): all 16^4 = 65536 tuples, 0 failures")


def check_nonunit_outer_m2f2():
    """Prime ring M_2(F_2): a = E_11, b = E_22 (non-invertible),
    E1 = a, F1(x2,x3) = x3 b, E2 = 0, F2 = 0, E3(x1,x2) = -a x1, F3 = b."""
    MUL = m2_f2_mul_table()
    E11, E22 = 1, 8   # entry bits: E_11 = [[1,0],[0,0]], E_22 = [[0,0],[0,1]]
    failures = 0
    for x1, x2, x3 in product(range(16), repeat=3):
        t1 = MUL[MUL[E11][x1]][MUL[x3][E22]]
        t3 = MUL[MUL[E11][x1]][MUL[x3][E22]]   # char 2: -a x1 = a x1
        if (t1 ^ t3) != 0:
            failures += 1
    assert failures == 0
    print("PASS non-invertible outer coefficients on prime M_2(F_2): E1=E11, F3=E22, "
          "F1(x2,x3)=x3 E22, E3(x1,x2)=-E11 x1, E2=F2=0; all 16^3 = 4096 triples, 0 failures")


# ---------- T_2(F_p) upper triangular matrices ----------
def upper_tri_mul(A, B, p):
    a, q, d = A
    a2, q2, d2 = B
    return ((a * a2) % p, (a * q2 + q * d2) % p, (d * d2) % p)


def upper_tri_add(A, B, p):
    return tuple((A[i] + B[i]) % p for i in range(3))


def check_T2_m6_example(p):
    """m6 example over T_2(F_p): E1=1, F1=0, E2=e22, F2(x3)=iota(x3)e11, E3=0, F3=1."""
    elems = list(product(range(p), repeat=3))
    ONE = (1, 0, 1)
    E11 = (1, 0, 0)
    E22 = (0, 0, 1)
    ZERO = (0, 0, 0)

    def F2(x3):
        q = x3[1]                  # upper-right entry iota
        return (q % p, 0, 0)       # q * e11

    failures = 0
    for x1, x2, x3 in product(elems, repeat=3):
        # term1 = E1 x1 F1 = 0; term3 = E3 x3 F3 = 0
        t2 = upper_tri_mul(upper_tri_mul(E22, x2, p), F2(x3), p)
        if t2 != ZERO:
            failures += 1
    assert failures == 0
    # F2 is not h*x3: F2(1) = F2((1,0,1)) = 0, but F2((0,1,0)) = e11 != 0.
    assert F2(ONE) == ZERO and F2((0, 1, 0)) == E11
    # E2(0) = e22 != 0, so it is not Form A (which has E2(0) = 0).
    assert E22 != ZERO
    print(f"PASS T_2(F_{p}) non-endpoint SP_3 example (m6): all {len(elems)}^3 = "
          f"{len(elems)**3} triples, 0 failures")


def check_formA_formB_symbolic():
    """Converse of Theorem 2: symbolic verification of Forms A and B over Z."""
    x1, x2, x3, gamma, eta, g = sym('x'), sym('y'), sym('z'), sym('gamma'), sym('eta'), sym('g')
    # Form A: G(x)=x gamma, H(z)=eta z + M(z), f(x2), F=f(x2)x3 - gamma x2 M(x3),
    #         K = -x1 f(x2) - G(x1) x2 eta.
    f = x2 + ONE
    M = x3 * x3 + x3
    H = eta * x3 + M
    G = x1 * gamma
    F = f * x3 - gamma * x2 * M
    K = -x1 * f - G * x2 * eta
    totalA = x1 * F + G * x2 * H + K * x3
    assert totalA.is_zero()
    # Form B: H(z)=eta z, G(x1) arbitrary, F=f(x2)x3, K=-x1 f(x2)-G(x1)x2 eta.
    G2 = x1 * g + x1 * x1
    F2 = f * x3
    K2 = -x1 * f - G2 * x2 * eta
    H2 = eta * x3
    totalB = x1 * F2 + G2 * x2 * H2 + K2 * x3
    assert totalB.is_zero()
    print("PASS symbolic Forms A and B (Theorem 2): identity is identically zero over Z")


def check_r4_reconstruction():
    """m2/m7 reconstruction formulas for normalized SP_4; five parameter families."""
    x, y, z, w = variables(list("xyzw"))

    def build(A, Bm, M, N, c, B0, F1_0, F2_0, d):
        E1, F4 = ONE, ONE
        E2 = A + x.scale(c)
        E3 = Bm + x * B0
        F2 = M + F2_0 * w
        F3 = N + w.scale(d)
        N1 = -((y * M).scale(c) + B0 * z * N)
        F1 = N1 + F1_0 * w
        E4 = -(x * F1_0 + E2 * y * F2_0 + E3 * z.scale(d))
        return E1, F1, E2, F2, E3, F3, E4, F4

    def check(label, params):
        E1, F1, E2, F2, E3, F3, E4, F4 = build(*params)
        total = E1 * x * F1 + E2 * y * F2 + E3 * z * F3 + E4 * w * F4
        assert total.is_zero()
        print(f"PASS r=4 reconstruction family: {label}")

    Xm1 = x - ONE
    Wm1 = w - ONE
    # (v) all-nonzero reduced pair A2 y N2 + A3 z N3 = 0 with A3 = -A2 y, N2 = z N3.
    check("all-nonzero pair (v)",
          (Xm1, -(Xm1 * y), z * Wm1, Wm1, 1, y - ONE, y * z + ONE, z, 2))
    # (i) A2=0,N=0: A3 and M arbitrary.
    check("A2=0, N=0 (A3, M arbitrary)",
          (Poly(), Xm1 * (y + ONE), z * Wm1, Poly(), 1, y - ONE, y * z + ONE, z, 2))
    # (ii) A2=0,A3=0: endpoint star at 1.
    check("A2=0, A3=0 (endpoint star at 1)",
          (Poly(), Poly(), z * Wm1, Wm1, 1, y - ONE, y * z + ONE, z, 2))
    # (iii) N2=0,N3=0: endpoint star at 4.
    check("N2=0, N3=0 (endpoint star at 4)",
          (Xm1, -(Xm1 * y), Poly(), Poly(), 2, y - ONE, y * z + ONE, z, 3))
    # (iv) N2=0, A3=0.
    check("N2=0, A3=0",
          (Xm1, Poly(), Poly(), Wm1, 1, y - ONE, y * z + ONE, z, 2))


# ---------- support criterion for upper triangular matrices ----------
def tri_elements(n, p):
    """All upper triangular n x n matrices over F_p as dictionaries (i,j)->value, 0<=i<=j<n."""
    pairs = [(i, j) for i in range(n) for j in range(i, n)]
    return pairs, list(product(range(p), repeat=len(pairs)))


def tri_encode(vals, pairs):
    return tuple(vals)


def tri_mul(A, B, pairs, p):
    idx = {ab: k for k, ab in enumerate(pairs)}
    out = [0] * len(pairs)
    for (i, j) in pairs:
        s = 0
        for k in range(i, j + 1):
            s += A[idx[(i, k)]] * B[idx[(k, j)]]
        out[idx[(i, j)]] = s % p
    return tuple(out)


def active_sets(u, pairs, n):
    idx = {ab: k for k, ab in enumerate(pairs)}
    cols = {a for a in range(n) if any(u[idx[(i, a)]] != 0 for i in range(a + 1))}
    rows = {b for b in range(n) if any(u[idx[(b, l)]] != 0 for l in range(b, n))}
    return cols, rows


def check_support_criterion(n, p, full_triples):
    pairs, elems = tri_elements(n, p)
    idx = {ab: k for k, ab in enumerate(pairs)}
    ZERO = tuple([0] * len(pairs))
    # basis matrices e_{ab}
    basis = []
    for ab in pairs:
        v = [0] * len(pairs)
        v[idx[ab]] = 1
        basis.append(tuple(v))
    failures = 0
    products = 0
    for u in elems:
        cu, _ = active_sets(u, pairs, n)
        for v in elems:
            _, rv = active_sets(v, pairs, n)
            predicted = any(a <= b for a in cu for b in rv)
            if full_triples:
                ms = elems
            else:
                ms = basis
            seen = False
            for mid in ms:
                products += 1
                if tri_mul(tri_mul(u, mid, pairs, p), v, pairs, p) != ZERO:
                    seen = True
                    break
            if seen != predicted:
                failures += 1
    assert failures == 0
    print(f"PASS T_{n}(F_{p}) support criterion (3.13): {len(elems)}^2 = {len(elems)**2} pairs, "
          f"{products} products, 0 failures")


def main():
    check_c4_example()
    check_disjoint_pairs()
    check_char2_path_symbolic()
    check_char2_path_m2f2()
    check_nonunit_outer_m2f2()
    check_T2_m6_example(2)
    check_T2_m6_example(3)
    check_support_criterion(2, 3, full_triples=True)
    check_support_criterion(3, 2, full_triples=False)
    check_formA_formB_symbolic()
    check_r4_reconstruction()
    print("ALL COUNTEREXAMPLE AND RECONSTRUCTION CHECKS PASSED")


if __name__ == "__main__":
    main()
