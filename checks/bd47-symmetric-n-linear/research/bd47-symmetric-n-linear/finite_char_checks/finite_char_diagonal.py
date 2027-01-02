#!/usr/bin/env python3
"""Exact finite-characteristic checks for diagonals of symmetric forms.

All arithmetic is in Z or Z/pZ.  There is no randomness and no floating point.
Run: python3 finite_char_diagonal.py
"""
from itertools import product
from math import comb, factorial


def multiindices(d, n):
    if d == 1:
        return [(n,)]
    return [(i,) + rest for i in range(n + 1)
            for rest in multiindices(d - 1, n - i)]


def multinomial(n, alpha):
    ans = factorial(n)
    for a in alpha:
        ans //= factorial(a)
    return ans


def rank_mod(matrix, p):
    """Rank over F_p by deterministic exact Gaussian elimination."""
    if not matrix:
        return 0
    a = [[v % p for v in row] for row in matrix]
    rows, cols = len(a), len(a[0])
    r = 0
    for c in range(cols):
        pivot = next((i for i in range(r, rows) if a[i][c] % p), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        inv = pow(a[r][c], -1, p)
        a[r] = [(v * inv) % p for v in a[r]]
        for i in range(r + 1, rows):
            if a[i][c] % p:
                q = a[i][c] % p
                a[i] = [(u - q * v) % p for u, v in zip(a[i], a[r])]
        r += 1
        if r == rows:
            break
    return r


def diagonal_matrix(p, d, n):
    """Rows are x in F_p^d; columns are symmetric-form coefficients a_alpha.

    Entry (x,alpha) is multinomial(n;alpha) * x^alpha modulo p.
    """
    alphas = multiindices(d, n)
    xs = list(product(range(p), repeat=d))
    matrix = []
    for x in xs:
        row = []
        for alpha in alphas:
            monomial = 1
            for xi, ai in zip(x, alpha):
                monomial = (monomial * pow(xi, ai, p)) % p
            row.append((multinomial(n, alpha) * monomial) % p)
        matrix.append(row)
    return alphas, xs, matrix


def prime_power_exponent(n, p):
    r = 0
    while n % p == 0:
        n //= p
        r += 1
    return r if n == 1 and r >= 1 else None


def diagonal_rank_checks():
    print("=== Diagonal ranks: exact evaluation over F_p ===")
    print("p n d | N | infinite-char-p formal rank/kern | F_p function rank/kern")
    cases = [(2, 2, d) for d in range(1, 5)]
    cases += [(2, 4, d) for d in range(1, 4)]
    cases += [(3, 3, d) for d in range(1, 4)]
    cases += [(3, 9, 2), (2, 3, 2), (2, 3, 3), (3, 4, 2), (3, 4, 3)]
    for p, n, d in cases:
        alphas, xs, matrix = diagonal_matrix(p, d, n)
        N = len(alphas)
        assert N == comb(d + n - 1, n)
        formal_rank = sum(multinomial(n, a) % p != 0 for a in alphas)
        function_rank = rank_mod(matrix, p)
        r = prime_power_exponent(n, p)
        if r is not None:
            assert formal_rank == d
            assert function_rank == d
        print(f"{p} {n} {d} | {N} | {formal_rank}/{N-formal_rank} | "
              f"{function_rank}/{N-function_rank}")


def mat_vec(matrix, vector, p):
    return tuple(sum(a * b for a, b in zip(row, vector)) % p
                 for row in matrix)


def algebra_checks(p, n, kind):
    """Exhaust all symmetric forms and all tau for a 2-d commutative algebra."""
    d = 2
    alphas, xs, matrix = diagonal_matrix(p, d, n)
    N = len(alphas)

    def mul(x, y):
        if kind == "dual":
            # F_p[e]/(e^2), x=(constant,e-coefficient)
            return ((x[0] * y[0]) % p,
                    (x[0] * y[1] + x[1] * y[0]) % p)
        if kind == "product":
            return ((x[0] * y[0]) % p, (x[1] * y[1]) % p)
        raise ValueError(kind)

    def power(x, n):
        ans = (1, 0) if kind == "dual" else (1, 1)
        for _ in range(n):
            ans = mul(ans, x)
        return ans

    powers = [power(x, n) for x in xs]
    basis = [(1, 0), (0, 1)]
    f_matrix = [[power(basis[j], n)[i] for j in range(d)] for i in range(d)]
    rank_f = rank_mod(f_matrix, p)

    factorizable_diagonals = set()
    for tau in product(range(p), repeat=d):
        factorizable_diagonals.add(tuple(
            sum(tau[k] * powers[row][k] for k in range(d)) % p
            for row in range(len(xs))))

    all_diagonals = set()
    factorable_forms = 0
    total_forms = 0
    for coefficients in product(range(p), repeat=N):
        total_forms += 1
        diagonal = mat_vec(matrix, coefficients, p)
        all_diagonals.add(diagonal)
        if diagonal in factorizable_diagonals:
            factorable_forms += 1

    expected_factorable = p ** (N - d + rank_f)
    assert len(all_diagonals) == p ** d
    assert len(factorizable_diagonals) == p ** rank_f
    assert factorable_forms == expected_factorable
    print(f"=== {kind}, p={p}, n={n} ===")
    print(f"N={N}, rank(x^n)={rank_f}, total forms={total_forms}")
    print(f"distinct diagonals={len(all_diagonals)}, "
          f"factorizable diagonals={len(factorizable_diagonals)}")
    print(f"forms with factorizable diagonal={factorable_forms}, "
          f"nonfactorizable={total_forms-factorable_forms}")


def explicit_dual_number_counterexample(p, n):
    """phi picks out the product of all epsilon-coordinates."""
    alphas, xs, matrix = diagonal_matrix(p, 2, n)
    pure_epsilon = (0, n)
    coefficients = tuple(1 if a == pure_epsilon else 0 for a in alphas)
    diagonal = mat_vec(matrix, coefficients, p)
    epsilon_index = xs.index((0, 1))
    assert diagonal[epsilon_index] == 1 % p
    # In F_p[e]/(e^2), (u+v e)^(p^r) = u, so epsilon^n = 0.
    assert prime_power_exponent(n, p) is not None
    print(f"dual-number counterexample p={p}, n={n}: "
          f"P(epsilon)=1 but epsilon^{n}=0; coefficient index={pure_epsilon}")


def explicit_full_form_counterexamples():
    print("=== P factors through x^n, but phi does not factor through the product ===")
    # p=2, n=2, A=F_2^2. phi=phi0+kappa, kappa has zero diagonal.
    p = 2
    xs = list(product(range(p), repeat=2))

    def mul(x, y):
        return (x[0] * y[0] % p, x[1] * y[1] % p)

    def phi(x, y):
        return (x[0]*y[0] + x[1]*y[1] + x[0]*y[1] + x[1]*y[0]) % p

    def power(x, n):
        ans = (1, 1)
        for _ in range(n):
            ans = mul(ans, x)
        return ans

    assert all(phi(x, x) == sum(power(x, 2)) % p for x in xs)
    assert phi((1, 0), (0, 1)) == 1
    assert mul((1, 0), (0, 1)) == (0, 0)
    assert not any(all(phi(x, y) == sum(tau[k] * mul(x, y)[k] for k in range(2)) % p
                       for x in xs for y in xs)
                   for tau in product(range(p), repeat=2))
    print("p=2,n=2: phi(x,y)=(x1+x2)(y1+y2), P(x)=x1^2+x2^2; exhaustive tau check failed as required")

    # p=3, n=3, A=F_3^2. kappa is the symmetrization of x1*y1*z2.
    p = 3
    xs = list(product(range(p), repeat=2))

    def mul3(x, y):
        return (x[0] * y[0] % p, x[1] * y[1] % p)

    def power3(x, n):
        ans = (1, 1)
        for _ in range(n):
            ans = mul3(ans, x)
        return ans

    def phi3(x, y, z):
        phi0 = x[0]*y[0]*z[0] + x[1]*y[1]*z[1]
        kappa = x[0]*y[0]*z[1] + x[0]*y[1]*z[0] + x[1]*y[0]*z[0]
        return (phi0 + kappa) % p

    assert all(phi3(x, x, x) == sum(power3(x, 3)) % p for x in xs)
    assert phi3((1, 0), (1, 0), (0, 1)) == 1
    assert power3((1, 0), 1) == (1, 0)
    assert mul3(mul3((1, 0), (1, 0)), (0, 1)) == (0, 0)
    def product3(x, y, z):
        return mul3(mul3(x, y), z)
    assert not any(all(phi3(x, y, z) == sum(tau[k] * product3(x, y, z)[k] for k in range(2)) % p
                       for x in xs for y in xs for z in xs)
                   for tau in product(range(p), repeat=2))
    print("p=3,n=3: P(x)=x1^3+x2^3; phi(e1,e1,e2)=1 while e1*e1*e2=0; exhaustive tau check failed as required")


def extra_finite_field_kernel_examples():
    print("=== Extra kernel over finite fields (not formal polynomial kernel) ===")
    # p=2,n=3,d=2: a_(2,1)=a_(1,2)=1, all other coefficients zero.
    p, n, d = 2, 3, 2
    alphas, xs, matrix = diagonal_matrix(p, d, n)
    coefficients = tuple(1 if a in {(2, 1), (1, 2)} else 0 for a in alphas)
    assert all(multinomial(n, a) % p == 1 for a in {(2, 1), (1, 2)})
    assert all(v == 0 for v in mat_vec(matrix, coefficients, p))
    print("p=2,n=3,d=2: a_(2,1)=a_(1,2)=1 gives zero function on F_2^2, although both multinomial coefficients are odd")

    # p=3,n=4,d=2: a_(3,1)=1,a_(1,3)=2, all other coefficients zero.
    p, n, d = 3, 4, 2
    alphas, xs, matrix = diagonal_matrix(p, d, n)
    coefficients = tuple(1 if a == (3, 1) else 2 if a == (1, 3) else 0
                         for a in alphas)
    assert multinomial(n, (3, 1)) % p == 1
    assert multinomial(n, (1, 3)) % p == 1
    assert all(v == 0 for v in mat_vec(matrix, coefficients, p))
    print("p=3,n=4,d=2: a_(3,1)=1,a_(1,3)=2 gives zero function on F_3^2, although both multinomial coefficients are nonzero mod 3")


def main():
    diagonal_rank_checks()
    for p, n in [(2, 2), (2, 4), (3, 3)]:
        algebra_checks(p, n, "dual")
        algebra_checks(p, n, "product")
        explicit_dual_number_counterexample(p, n)
    explicit_full_form_counterexamples()
    extra_finite_field_kernel_examples()
    print("ALL EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
