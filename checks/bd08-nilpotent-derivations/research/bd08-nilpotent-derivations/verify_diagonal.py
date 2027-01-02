"""Exact symbolic certificates for the diagonalizable-outer-A BD-08 theorem.

Five indices suffice to include every local configuration used in the proof.
All matrices and coefficients are symbolic; there is no numerical sampling.
"""
import sympy as sp

n = 5
lam = sp.symbols("l0:5")
A = sp.diag(*lam)
b = sp.symbols("b0:25")
B = sp.Matrix(n, n, b)
u, v, s0, s1, s2 = sp.symbols("u v s0 s1 s2")


def E(i, j, scale=1):
    M = sp.zeros(n)
    M[i, j] = scale
    return M


def C(T):
    U = T * B - B * T
    return U * A - A * U


def cubic_coefficient(T, entry, monomial):
    value = sp.expand((C(T) ** 3)[entry])
    return sp.factor(sp.Poly(value, u, v).coeff_monomial(monomial))


def quadratic_coefficient(T, variables, monomial):
    value = sp.expand(sp.trace(C(T) * C(T)))
    return sp.factor(sp.Poly(value, *variables).coeff_monomial(monomial))


checks = []


def check(name, got, expected):
    ok = sp.expand(got - expected) == 0
    checks.append(ok)
    print(f"{name}: {'PASS' if ok else 'FAIL'}")
    print(f"  {got}")
    if not ok:
        print(f"  expected: {expected}")


# (O) Opposite off-diagonal entries: coefficient of t_i t_j when T is diagonal.
t = sp.symbols("t0:5")
T = sp.diag(*t)
got = quadratic_coefficient(T, t, t[0] * t[1])
expected = -4 * b[1] * b[5] * (lam[0] - lam[1]) ** 2
check("O opposite-pair coefficient", got, expected)

# (S) Two edges with a common source i=0 and targets j=1,k=2.
T = E(1, 0, u) + E(2, 0, v)
got = cubic_coefficient(T, (1, 2), u**2 * v)
expected = b[1] * b[2] ** 2 * (lam[1] - lam[2]) ** 3
check("S common-source coefficient", got, expected)

# (T) Two edges with a common target 0 and sources 1,2.
T = E(0, 1, u) + E(0, 2, v)
got = cubic_coefficient(T, (2, 1), u**2 * v)
expected = b[5] * b[10] ** 2 * (lam[1] - lam[2]) ** 3
check("T common-target coefficient", got, expected)

# (D1,D2) Disjoint edges (0,1) and (2,3).
T = E(1, 2, u) + E(3, 0, v)
got = cubic_coefficient(T, (1, 3), u**2 * v)
expected = b[1] * b[13] ** 2 * (lam[1] - lam[3]) ** 3
check("D1 disjoint-target coefficient", got, expected)
got = cubic_coefficient(T, (2, 0), u * v**2)
expected = b[1] * b[13] ** 2 * (lam[0] - lam[2]) ** 3
check("D2 disjoint-source coefficient", got, expected)

# (P1,P2) A directed path (0,1),(1,2).
T = E(2, 0, u) + E(0, 0, s0) + E(1, 1, s1) + E(2, 2, s2)
got = quadratic_coefficient(T, (u, s0, s1, s2), u * s1)
expected = -2 * b[1] * b[7] * ((lam[0] - lam[1]) ** 2 + (lam[1] - lam[2]) ** 2)
check("P1 path trace coefficient", got, expected)

T = E(0, 1, u) + E(2, 0, v)
got = cubic_coefficient(T, (1, 1), u * v**2)
expected = b[1] * b[7] ** 2 * (lam[0] - lam[1]) * (lam[0] - lam[2]) * (lam[1] - lam[2])
check("P2 path cubic coefficient", got, expected)

# (Q) General coefficient used to prove that the diagonal of B is scalar.
# For T=u E_01+v E_10, this is the coefficient of uv in tr(C(T)^2).
T = E(0, 1, u) + E(1, 0, v)
got = quadratic_coefficient(T, (u, v), u * v)
terms = (b[0] - b[6]) ** 2 * (lam[0] - lam[1]) ** 2
for k in range(2, 5):
    terms += b[k * 5] * b[k] * (lam[1] - lam[k]) ** 2
    terms += b[k * 5 + 1] * b[5 + k] * (lam[0] - lam[k]) ** 2
expected = 2 * terms
check("Q diagonal/reverse-pair coefficient", got, expected)

print(f"Passed {sum(checks)} of {len(checks)} exact symbolic identities.")
if not all(checks):
    raise SystemExit(1)
print("ALL DIAGONAL-A CERTIFICATES PASSED")
