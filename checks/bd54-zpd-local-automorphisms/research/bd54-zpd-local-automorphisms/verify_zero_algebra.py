#!/usr/bin/env python3
"""Exact finite checks for BD-54 direction d7.

Only integer arithmetic modulo the primes 2 and 3 is used.  There is no
randomness and no floating point.  Run from any directory:

    python3 research/bd54-zero-algebras/checks/recompute.py

Part 1 exhaustively enumerates linear maps on zero-multiplication F_q^n and
uses the explicitly enumerated group GL(n,q) to test the local condition.
Part 2 verifies the explicit admissible bilinear form on F_q ⋉ F_q^n and
exhaustively excludes every scalar linear factorization through multiplication.
"""

from itertools import product


def vectors(q, n):
    return list(product(range(q), repeat=n))


def matrices(q, n):
    """Row-major n by n matrices, as flat tuples."""
    return list(product(range(q), repeat=n * n))


def mat_vec(matrix, vector, q, n):
    return tuple(
        sum(matrix[i * n + j] * vector[j] for j in range(n)) % q
        for i in range(n)
    )


def rank(matrix, q, n):
    """Exact row reduction over the prime field F_q."""
    a = [list(matrix[i * n:(i + 1) * n]) for i in range(n)]
    row = 0
    for col in range(n):
        pivot = next((r for r in range(row, n) if a[r][col] % q), None)
        if pivot is None:
            continue
        a[row], a[pivot] = a[pivot], a[row]
        inverse = pow(a[row][col], -1, q)
        a[row] = [(x * inverse) % q for x in a[row]]
        for r in range(n):
            if r != row and a[r][col] % q:
                factor = a[r][col] % q
                a[r] = [(a[r][c] - factor * a[row][c]) % q
                        for c in range(n)]
        row += 1
        if row == n:
            break
    return row


def check_zero_algebras(q, n):
    zero = (0,) * n
    vecs = vectors(q, n)
    nonzero = [x for x in vecs if x != zero]
    mats = matrices(q, n)
    gl = [m for m in mats if rank(m, q, n) == n]
    expected_gl = 1
    for i in range(n):
        expected_gl *= q ** n - q ** i
    assert len(gl) == expected_gl, (q, n, len(gl), expected_gl)

    # Compute each pointwise automorphism orbit directly from enumerated GL
    # matrices; this does not assume the transitivity proof being checked.
    orbits = {x: {mat_vec(p, x, q, n) for p in gl} for x in vecs}
    assert orbits[zero] == {zero}
    for x in nonzero:
        assert orbits[x] == set(nonzero), (q, n, x)

    local_count = 0
    injective_count = 0
    for t in mats:
        images = {x: mat_vec(t, x, q, n) for x in vecs}
        is_local = all(images[x] in orbits[x] for x in vecs)
        is_injective = all(images[x] != zero for x in nonzero)
        is_invertible = rank(t, q, n) == n
        assert is_local == is_injective, (q, n, t, "local/injective")
        assert is_invertible == is_injective, (q, n, t, "finite-dimensional")
        # Every product in the source algebra is zero, so every linear map
        # has zero multiplication defect.  Check the two required identities
        # explicitly rather than iterating a redundant cubic loop.
        assert mat_vec(t, zero, q, n) == zero
        local_count += is_local
        injective_count += is_injective

    assert local_count == len(gl)
    assert injective_count == len(gl)
    print(f"zero q={q} n={n}: linear={len(mats)} GL={len(gl)} "
          f"local={local_count} injective={injective_count}; "
          "all local maps are automorphisms; all defects vanish")


def unit_mul(a, b, q):
    """Multiplication in F_q ⋉ V, where V has zero multiplication."""
    lam, mu = a[0], b[0]
    v, w = a[1:], b[1:]
    return ((lam * mu) % q,) + tuple(
        (lam * w[i] + mu * v[i]) % q for i in range(len(v))
    )


def phi(a, b, q):
    """phi((lambda,v),(mu,w)) = lambda*ell(w), ell=first coordinate."""
    return (a[0] * b[1]) % q


def check_unitization(q, n):
    assert n >= 1
    elements = vectors(q, n + 1)
    zero = (0,) * (n + 1)
    one = (1,) + (0,) * n

    for a in elements:
        assert unit_mul(one, a, q) == a
        assert unit_mul(a, one, q) == a
    for a in elements:
        for b in elements:
            assert unit_mul(a, b, q) == unit_mul(b, a, q)
            if a[0] == 0 and b[0] == 0:
                assert unit_mul(a, b, q) == zero

    zero_product_pairs = 0
    for a in elements:
        for b in elements:
            if unit_mul(a, b, q) == zero:
                zero_product_pairs += 1
                assert phi(a, b, q) == 0, (q, n, a, b, "not admissible")

    # A linear psi:A->F_q is exactly a coefficient tuple c, with
    # psi(a)=sum_i c_i*a_i.  Exhaustively test the factorization identity.
    functionals = vectors(q, n + 1)
    factoring = []
    for c in functionals:
        def psi(a):
            return sum(c[i] * a[i] for i in range(n + 1)) % q

        if all(phi(a, b, q) == psi(unit_mul(a, b, q))
               for a in elements for b in elements):
            factoring.append(c)
    assert not factoring, (q, n, factoring)

    # Display the two evaluations that obstruct every possible psi.
    w = (0, 1) + (0,) * (n - 1)
    assert unit_mul(one, w, q) == w and unit_mul(w, one, q) == w
    assert phi(one, w, q) == 1 and phi(w, one, q) == 0
    print(f"unitization q={q} n={n}: elements={len(elements)} "
          f"zero-product-pairs={zero_product_pairs}; phi admissible; "
          f"functionals-tested={len(functionals)} factoring=0; "
          "phi(1,w)=1, phi(w,1)=0")


def main():
    for q in (2, 3):
        for n in (1, 2, 3):
            check_zero_algebras(q, n)
    for q in (2, 3):
        for n in (1, 2, 3):
            check_unitization(q, n)
    print("PASS: all exhaustive exact checks succeeded")


if __name__ == "__main__":
    main()
