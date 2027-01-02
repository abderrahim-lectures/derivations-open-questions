#!/usr/bin/env python3
"""Exact finite-field verification of the 4-dimensional classification.

For p in {2,3,5,7,11}, loops over ALL parameter values in F_p for the
parameterized normal forms (g1,g2,g3,r3,lambda,g8), and checks:
  * expected zpd status from the characteristic-0 theorem (with the explicit
    small-characteristic exceptions g6 at p=2 and g5 not defined at p=3,
    g8(0) vs g8(nonzero));
  * for every non-zpd case, extracts an explicit alternating form phi in the
    annihilator of span K' that is not a coboundary, and checks exact rank
    and orthogonality certificates.

No randomness, no floating point.
"""

from itertools import product
from zpd import (mprime_basis, span_K_prime, rank_rows, rref_rows,
                 nullspace_matrix, mprime_matrix, certificate_finite)
from classify4 import (C4, n3C, r2C2, r3C, r3lamC, r2r2, sl2C, n4,
                       g1, g2, g3, g4, g5, g6, g7, g8, jacobi_ok)


def decide(mult, p):
    Mp = mprime_basis(mult, p)
    K = span_K_prime(mult, p, projective=True, fast=True)
    ok_subset = rank_rows(Mp + K, p) == len(Mp)
    return ((len(K) == len(Mp)) and ok_subset), len(Mp), len(K)


def check_non_zpd_cert(mult, p):
    status, phi, dm, dk = certificate_finite(mult, p)
    assert status == "nonzpd", (status, dm, dk)
    Mp = mprime_basis(mult, p)
    K = span_K_prime(mult, p, projective=True, fast=True)
    # phi vanishes on span K':
    N = len(phi)
    for row in K:
        assert sum(phi[t] * row[t] for t in range(N)) % p == 0
    # phi is not a coboundary:
    B = rref_rows(mprime_matrix(mult, p), p)
    assert rank_rows(B + [phi], p) > len(B)
    # phi is nonzero on some element of M':
    # since W = (span K')^\perp and B = (M')^\perp, separation means
    # there is m in M' with phi(m) != 0; find one explicitly from Mp.
    found = False
    for m in Mp:
        if sum(phi[t] * m[t] for t in range(N)) % p != 0:
            found = True
            break
    assert found
    return phi


def main():
    total = 0
    zpd_count = 0
    non_count = 0
    for p in [2, 3, 5, 7, 11]:
        print(f"==== GF({p}) ====")
        cases = []
        # Fixed families with expected zpd = True always
        cases += [
            ("C4", C4(p), True),
            ("n3+C", n3C(p), True),
            ("r2+C2", r2C2(p), True),
            ("r3+C", r3C(p), True),
            ("r2+r2", r2r2(p), True),
            ("sl2+C", sl2C(p), True),
            ("n4", n4(p), True),
            ("g4", g4(p), True),
            ("g7", g7(p), True),
        ]
        if p != 3:
            cases.append(("g5", g5(p), True))
        # r3,lambda+C and g1(alpha)
        for lam in range(p):
            cases.append((f"r3,{lam}+C", r3lamC(lam, p), True))
        for a in range(p):
            cases.append((f"g1({a})", g1(a, p), True))
        # g2(alpha,beta)
        for a in range(p):
            for b in range(p):
                cases.append((f"g2({a},{b})", g2(a, b, p), True))
        # g3(alpha)
        for a in range(p):
            cases.append((f"g3({a})", g3(a, p), True))
        # g6: non-zpd for p != 2, zpd for p = 2
        cases.append(("g6", g6(p), p == 2))
        # g8(alpha): non-zpd iff alpha != 0
        for a in range(p):
            cases.append((f"g8({a})", g8(a, p), a == 0))

        for name, mult, expected in cases:
            assert jacobi_ok(mult, p), (p, name, "Jacobi")
            got, dm, dk = decide(mult, p)
            assert got == expected, (p, name, got, expected, dm, dk)
            total += 1
            if got:
                zpd_count += 1
            else:
                non_count += 1
                phi = check_non_zpd_cert(mult, p)
                # print only one representative line per non-zpd family/class
                if name in ("g6", "g8(1)") or name.startswith("g8(") and name == f"g8({1 % p})":
                    print(f"  {name:10s} non-zpd certified phi={phi} dimM={dm} dimK={dk}")
        print(f"  checked {len(cases)} algebras; cumulative total={total}, zpd={zpd_count}, nonzpd={non_count}")

    print("ALL FINITE-FIELD CHECKS PASSED")


if __name__ == "__main__":
    main()
