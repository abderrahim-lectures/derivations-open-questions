#!/usr/bin/env python3
"""Exact exhaustive enumeration of all set-theoretic solutions of (SP_r)
over the fields F_2 and F_3 in the cases where the full function space is finite.

Cases:
  * R = F_2, r = 2: a x F(y) + G(x) y b = 0, all functions F, G: F_2 -> F_2,
    all outer constants a, b.  2^6 = 64 tuples.
  * R = F_3, r = 2: 3^8 = 6561 tuples.
  * R = F_2, r = 3: E1 x1 F1(x2,x3) + E2(x1) x2 F2(x3) + E3(x1,x2) x3 F3 = 0,
    all functions, all outer constants.  2^14 = 16384 tuples.

Arithmetic is exact integer arithmetic modulo 2 or 3.  No floating point and
no randomized checks.  The classification predicates are the exact ones of
Theorems 1 and 2 of results/bd32-fi-unseparated-maps.md.
"""
import itertools


def r2_all_functions(p):
    """Enumerate all solutions of a x F(y) + G(x) y b = 0 on R = F_p, r = 2."""
    R = range(p)
    tabs = list(itertools.product(R, repeat=p))
    total = 0
    by_outer = {a: {b: 0 for b in R} for a in R}
    bad = 0
    for a in R:
        for b in R:
            for F in tabs:
                for G in tabs:
                    ok = True
                    for x in R:
                        for y in R:
                            if (a * x * F[y] + G[x] * y * b) % p:
                                ok = False
                                break
                        if not ok:
                            break
                    if not ok:
                        continue
                    total += 1
                    by_outer[a][b] += 1
                    # Classification test
                    if a == 0 and b == 0:
                        good = True              # F, G arbitrary
                    elif a == 0:
                        good = all(G[x] == 0 for x in R)   # G = 0, F arbitrary
                    elif b == 0:
                        good = all(F[y] == 0 for y in R)   # F = 0, G arbitrary
                    else:
                        # unique q in F_p with G(x) = -a x q, F(y) = q y b
                        q = (-G[1] * pow(a, -1, p)) % p
                        good = (all(G[x] % p == (-a * x * q) % p for x in R)
                                and all(F[y] % p == (q * y * b) % p for y in R))
                    if not good:
                        bad += 1
    return total, by_outer, bad


def r3_f2_all_functions():
    """Enumerate all solutions of (SP_3) on R = F_2 with arbitrary maps."""
    R = (0, 1)
    F1tabs = list(itertools.product(R, repeat=4))  # index 2*x2 + x3
    E2tabs = list(itertools.product(R, repeat=2))  # index x1
    F2tabs = list(itertools.product(R, repeat=2))  # index x3
    E3tabs = list(itertools.product(R, repeat=4))  # index 2*x1 + x2
    total = 0
    by_outer = {(a, b): 0 for a in R for b in R}
    normalized = []
    for a in R:
        for b in R:
            for F1 in F1tabs:
                for E2 in E2tabs:
                    for F2 in F2tabs:
                        for E3 in E3tabs:
                            ok = True
                            for x1 in R:
                                for x2 in R:
                                    for x3 in R:
                                        v = (a * x1 * F1[2 * x2 + x3]
                                             + E2[x1] * x2 * F2[x3]
                                             + E3[2 * x1 + x2] * x3 * b)
                                        if v % 2:
                                            ok = False
                                            break
                                    if not ok:
                                        break
                                if not ok:
                                    break
                            if not ok:
                                continue
                            total += 1
                            by_outer[(a, b)] += 1
                            if a == 1 and b == 1:
                                normalized.append((F1, E2, F2, E3))

    # Classification of the normalized (a = b = 1) solutions:
    # Form A: E2(x) = x g0, F2 = H arbitrary, h0 = H(1), f(x) = F1(x, 1),
    #         F1(x2,x3) = f(x2) x3 + g0 x2 (h0 x3 - H(x3)),
    #         E3(x1,x2) = -x1 f(x2) - x1 g0 x2 h0.
    # Form B: F2(x3) = h0 x3, F1(x2,x3) = f(x2) x3,
    #         E3(x1,x2) = -x1 f(x2) - E2(x1) x2 h0.
    def form_A(F1, E2, F2, E3):
        g0 = E2[1]
        if E2[0] != 0:
            return False
        h0 = F2[1]
        f = [F1[2 * x + 1] for x in R]
        for x in R:
            for y in R:
                predF = (f[x] * y + g0 * x * ((h0 * y - F2[y]) % 2)) % 2
                predE = (-x * f[y] - x * g0 * y * h0) % 2
                if F1[2 * x + y] != predF or E3[2 * x + y] != predE:
                    return False
        return True

    def form_B(F1, E2, F2, E3):
        h0 = F2[1]
        if F2[0] != 0:
            return False
        f = [F1[2 * x + 1] for x in R]
        for x in R:
            for y in R:
                predF = (f[x] * y) % 2
                predE = (-x * f[y] - E2[x] * y * h0) % 2
                if F1[2 * x + y] != predF or E3[2 * x + y] != predE:
                    return False
        return True

    cntA = sum(1 for s in normalized if form_A(*s))
    cntB = sum(1 for s in normalized if form_B(*s))
    cntAB = sum(1 for s in normalized if form_A(*s) and form_B(*s))
    unclassified = sum(1 for s in normalized if not (form_A(*s) or form_B(*s)))
    return total, by_outer, len(normalized), cntA, cntB, cntAB, unclassified


def main():
    print("== Exact all-function enumerations ==")
    for p in (2, 3):
        total, by_outer, bad = r2_all_functions(p)
        print(f"r=2, R=F_{p}, all functions: total solutions = {total}; "
              f"classification failures = {bad}")
        print("  counts by (a,b): " + ", ".join(
            f"({a},{b}):{by_outer[a][b]}" for a in range(p) for b in range(p)))
        assert bad == 0
        if p == 2:
            assert total == 26
            assert by_outer[1][1] == 2  # q in F_2
        if p == 3:
            assert total == 849
            assert by_outer[0][0] == 729
            for a in range(3):
                for b in range(3):
                    if (a, b) == (0, 0):
                        continue
                    if a == 0 or b == 0:
                        assert by_outer[a][b] == 27
                    else:
                        assert by_outer[a][b] == 3

    total, by_outer, nnorm, cA, cB, cAB, uncl = r3_f2_all_functions()
    print(f"r=3, R=F_2, all functions: total solutions = {total}")
    print("  counts by (E1,F3): " + ", ".join(
        f"({a},{b}):{by_outer[(a,b)]}" for a in (0, 1) for b in (0, 1)))
    print(f"  normalized (1,1): {nnorm}; form A: {cA}; form B: {cB}; "
          f"intersection: {cAB}; union: {cA + cB - cAB}; unclassified: {uncl}")
    assert total == 2160
    assert by_outer == {(0, 0): 1792, (0, 1): 160, (1, 0): 160, (1, 1): 48}
    assert (nnorm, cA, cB, cAB, uncl) == (48, 32, 32, 16, 0)
    print("ALL ALL-FUNCTION CHECKS PASSED")


if __name__ == "__main__":
    main()
