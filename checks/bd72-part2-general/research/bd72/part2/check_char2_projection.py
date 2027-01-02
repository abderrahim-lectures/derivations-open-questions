#!/usr/bin/env python3
"""Exact mod-2 certificates for the universal degree-3 corner projection.

Run through reproduce.sh.  All arithmetic is integer arithmetic modulo 2.
Basis tuples suffice for the f-derivation identity because both sides are
multilinear in the three inputs and every map involved is linear.
"""
from itertools import permutations, product
import os
import sys

# reproduce.sh supplies the project root on PYTHONPATH.  This fallback also
# permits `python3 verify.py` from this member directory.
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from research.bd72.exact_linear import span_basis, in_span
from research.bd72.algebras import upper_triangular, block_upper

PERMS = list(permutations(range(3)))
VECTORS = list(product(range(2), repeat=6))
ALPHA0 = [v for v in VECTORS if sum(v) % 2 == 0]
NONZERO_ALPHA0 = [v for v in ALPHA0 if any(v)]
assert len(VECTORS) == 64
assert len(ALPHA0) == 32
assert len(NONZERO_ALPHA0) == 31


def add(al, x, y):
    return tuple((a + b) % 2 for a, b in zip(x, y))


def apply_flat(al, D, x):
    out = [0] * al.dim
    for i, xi in enumerate(x):
        if xi:
            for j in range(al.dim):
                out[j] = (out[j] + xi * D[i * al.dim + j]) % 2
    return tuple(out)


def poly_eval(al, coeffs, xs):
    acc = (0,) * al.dim
    for sigma, c in coeffs.items():
        if not c:
            continue
        cur = xs[sigma[0]]
        for pos in range(1, 3):
            cur = al.mul(cur, xs[sigma[pos]])
        acc = add(al, acc, cur)
    return acc


def projection_flat(al, e):
    """Flatten pi(x)=exe+(1-e)x(1-e), with input-basis-major indexing."""
    f = tuple((al.unit[i] - e[i]) % 2 for i in range(al.dim))
    D = []
    for x in al.basis():
        y = al.mul(al.mul(e, x), e)
        z = al.mul(al.mul(f, x), f)
        D.extend((y[i] + z[i]) % 2 for i in range(al.dim))
    return D


def check_f_derivation(al, D, coeffs, tuples):
    for xs in tuples:
        lhs = apply_flat(al, D, poly_eval(al, coeffs, xs))
        rhs = (0,) * al.dim
        for pos in range(3):
            args = list(xs)
            args[pos] = apply_flat(al, D, args[pos])
            rhs = add(al, rhs, poly_eval(al, coeffs, tuple(args)))
        if lhs != rhs:
            return False, xs, lhs, rhs
    return True, None, None, None


def upper_with_e(n, cut):
    al = upper_triangular(n, 2)
    pairs = [(i, j) for i in range(n) for j in range(i, n)]
    assert len(pairs) == al.dim
    e = tuple(1 if i == j and i < cut else 0 for i, j in pairs)
    return al, e


def block_with_e(middle_dim):
    al = block_upper(middle_dim, 2)
    e = (1,) + (0,) * (al.dim - 1)
    return al, e


def check_algebra(al, e):
    p = 2
    d = al.dim
    zero = (0,) * d
    basis = al.basis()
    D = projection_flat(al, e)
    pi = lambda x: apply_flat(al, D, x)

    assert pi(e) == e
    # pi is multiplicative on all basis pairs.
    pair_count = 0
    for x in basis:
        for y in basis:
            assert pi(al.mul(x, y)) == al.mul(pi(x), pi(y))
            pair_count += 1

    # For these aligned matrix-unit bases, ker(pi) is spanned by the listed
    # basis vectors in M=eA(1-e).  Check MAM=0 on all such basis triples.
    M_basis = [x for x in basis if pi(x) == zero]
    assert M_basis, "M must be nonzero"
    mam_count = 0
    for m in M_basis:
        for a in basis:
            for n in M_basis:
                assert al.mul(al.mul(m, a), n) == zero
                mam_count += 1

    # Every derivation sends e into ker(pi)=M; every central element has zero
    # M-component, equivalently is fixed by pi.
    der = al.derivation_space_vectors()
    for delta in der:
        assert pi(apply_flat(al, delta, e)) == zero
    center = al.center_basis()
    for z in center:
        z = tuple(z)
        assert pi(z) == z
    assert any(al.mul(e, m) != al.mul(m, e) for m in M_basis)

    # Stronger than nonmembership in Std_f: pi is outside Der + ALL
    # central-valued linear maps, independently of f and of Gamma_f.
    all_central_maps = al.gamma_every_space()
    all_standard = span_basis(der + all_central_maps, p, d * d)
    pi_in_all_standard = in_span(D, all_standard, p, d * d)
    assert not pi_in_all_standard

    tuples = list(product(basis, repeat=3))
    for vec in VECTORS:
        coeffs = dict(zip(PERMS, vec))
        ok, bad, lhs, rhs = check_f_derivation(al, D, coeffs, tuples)
        if not ok:
            raise AssertionError((al.name, vec, bad, lhs, rhs))

    print(f"{al.name}: dim={d}, |M basis|={len(M_basis)}, dimDer={len(der)}, "
          f"dimZ={len(center)}, dim(Der+all central maps)={len(all_standard)}")
    print(f"  pi multiplicative on {pair_count} basis pairs; MAM=0 on {mam_count} basis triples")
    print(f"  derivation/central Peirce checks passed; pi(e)=e; e noncentral; "
          f"pi in Der+ALL central maps={pi_in_all_standard}")
    print(f"  pi is an f-derivation for all {len(VECTORS)} coefficient vectors "
          f"on all {len(tuples)} basis triples per vector")


def main():
    print("BD-72 d4 exact characteristic-2 certificate")
    print(f"coefficient vectors: all={len(VECTORS)}, alpha=0={len(ALPHA0)}, "
          f"nonzero alpha=0={len(NONZERO_ALPHA0)}")
    cases = [upper_with_e(2, 1), upper_with_e(3, 1),
             upper_with_e(4, 2), block_with_e(3)]
    for al, e in cases:
        check_algebra(al, e)
    print("ALL EXACT CHECKS PASSED")
    print("Scope: these are representative finite certificates; the universal")
    print("theorem and its nonstandardness proof are in proof.md.")


if __name__ == "__main__":
    main()
