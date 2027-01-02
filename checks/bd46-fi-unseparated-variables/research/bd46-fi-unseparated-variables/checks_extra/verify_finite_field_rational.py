#!/usr/bin/env python3
"""Exact finite-field exceptions to the noncommutative rational-FI theorem.

For f=g=id on F_p and n=2+k*(p-1), Fermat's little theorem gives
x^n*g(x^{-1}) = x^2*x^{-1} = x for every nonzero x.  All arithmetic is modular
integer arithmetic; there is no floating point or randomness.
"""

CASES = ((2, 1), (3, 1), (5, 1), (5, 2), (7, 1), (7, 3))

for p, k in CASES:
    n = 2 + k*(p-1)
    checks = 0
    for x in range(1, p):
        xinv = pow(x, -1, p)
        lhs = (pow(x, n, p) * xinv) % p  # x^n*g(x^{-1}), g=id
        assert lhs == x, (p, k, n, x, lhs)
        checks += 1
    print(f"p={p}, k={k}, n={n}; nonzero_identity_checks={checks}; all passed")

print("ALL EXACT FINITE-FIELD CHECKS PASSED")
