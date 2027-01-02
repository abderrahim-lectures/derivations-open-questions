#!/usr/bin/env python3
"""Exact certificates for the alternating degree-3 obstruction on triangular algebras.

Run from the project root:
    python3 research/bd72/part2/check_alternating_s3.py

The general identity is expanded with SymPy noncommutative symbols.  Finite
certificates use only integer arithmetic modulo primes; basis tuples suffice
by multilinearity.  Nonstandardness is checked against Der + ALL central-valued
linear maps, which is stronger than the required admissible-central sum.
"""
from __future__ import annotations

from itertools import permutations, product
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import sympy as sp  # noqa: E402

from research.bd72.exact_linear import in_span, span_basis  # noqa: E402
from research.bd72.algebras import (  # noqa: E402
    upper_triangular, block_upper, star3_min, diamond4,
)
from t2_corner import t2_over_corner  # noqa: E402

ORDER3 = [(0, 1, 2), (0, 2, 1), (1, 0, 2),
          (1, 2, 0), (2, 0, 1), (2, 1, 0)]
ALT = [1, -1, -1, 1, 1, -1]


def alternating(p: int):
    return {ORDER3[i]: ALT[i] % p for i in range(6)}


def apply_map(al, D, x):
    return tuple(sum(x[i] * D[i * al.dim + j] for i in range(al.dim)) % al.p
                 for j in range(al.dim))


def poly_eval(al, coeffs, xs):
    out = [0] * al.dim
    for sigma, coeff in coeffs.items():
        cur = xs[sigma[0]]
        for pos in range(1, 3):
            cur = al.mul(cur, xs[sigma[pos]])
        for j in range(al.dim):
            out[j] = (out[j] + coeff * cur[j]) % al.p
    return tuple(out)


def f_derivation_failure(al, D, coeffs):
    """Return the first failing basis triple, or None if all pass."""
    for xs in product(al.basis(), repeat=3):
        lhs = apply_map(al, D, poly_eval(al, coeffs, xs))
        rhs = [0] * al.dim
        for pos in range(3):
            args = list(xs)
            args[pos] = apply_map(al, D, args[pos])
            term = poly_eval(al, coeffs, tuple(args))
            for j in range(al.dim):
                rhs[j] = (rhs[j] + term[j]) % al.p
        if lhs != tuple(rhs):
            return xs, lhs, tuple(rhs)
    return None


def single_entry_map(al, input_index: int, output_index: int):
    D = [0] * (al.dim * al.dim)
    D[input_index * al.dim + output_index] = 1
    return D


def check_case(al, D, label: str):
    coeffs = alternating(al.p)
    failure = f_derivation_failure(al, D, coeffs)
    assert failure is None, (label, failure)
    der = al.derivation_space_vectors()
    all_central = al.center_valued_gamma_space(coeffs, 3, False)
    standard_all = span_basis(der + all_central, al.p, al.dim * al.dim)
    assert not in_span(D, standard_all, al.p, al.dim * al.dim), label
    print(f"{label}: {al.dim**3} basis triples pass; outside Der+all central maps")


def triangular_pairs(n: int):
    pairs = [(i, j) for i in range(n) for j in range(i, n)]
    return pairs, {pair: i for i, pair in enumerate(pairs)}


def poset_pairs(elems, rel):
    pairs = [(x, y) for x in elems for y in elems if (x, y) in rel]
    return pairs, {pair: i for i, pair in enumerate(pairs)}


def left_corner_map(A, B, u):
    """D_u(b,m,c)=(0,b*u,0) on T_2(B), basis L_i,M_i,R_i."""
    d = B.dim
    D = [0] * (A.dim * A.dim)
    for i, b in enumerate(B.basis()):
        image = B.mul(b, u)
        for j, coeff in enumerate(image):
            D[i * A.dim + (d + j)] = coeff % A.p
    return D


def check_symbolic_expansion():
    """Prove the displayed six-term expansion in the outer-block model."""
    x = sp.symbols('x1:4', commutative=False)
    y = sp.symbols('y1:4', commutative=False)
    z = sp.symbols('z1:4', commutative=False)
    u = sp.Symbol('u', commutative=False)
    zero = sp.Integer(0)

    def add(a, b):
        return tuple(sp.expand(a[i] + b[i]) for i in range(3))

    def mul(a, b):
        return (sp.expand(a[0] * b[0]),
                sp.expand(a[0] * b[1] + a[1] * b[2]),
                sp.expand(a[2] * b[2]))

    def s3(a, b, c):
        out = (zero, zero, zero)
        for sigma in permutations(range(3)):
            args = (a, b, c)
            term = args[sigma[0]]
            for k in sigma[1:]:
                term = mul(term, args[k])
            sign = (-1) ** sum(sigma[i] > sigma[j]
                               for i in range(3) for j in range(i + 1, 3))
            out = add(out, tuple(sign * v for v in term))
        return out

    def D(a):
        return (zero, sp.expand(a[0] * u), zero)

    lhs = D(s3(x, y, z))
    rhs = (zero, zero, zero)
    for args in ((D(x), y, z), (x, D(y), z), (x, y, D(z))):
        rhs = add(rhs, s3(*args))

    def comm(a, b):
        return sp.expand(a * b - b * a)

    grouped = (
        -x[0] * u * comm(y[2], z[2])
        + y[0] * u * comm(x[2], z[2])
        - z[0] * u * comm(x[2], y[2])
        - comm(x[0], y[0]) * u * z[2]
        + comm(x[0], z[0]) * u * y[2]
        - comm(y[0], z[0]) * u * x[2]
    )
    assert sp.expand(lhs[0] - rhs[0]) == 0
    assert sp.expand(lhs[2] - rhs[2]) == 0
    assert sp.expand(lhs[1] - rhs[1] - grouped) == 0
    print("symbolic outer-block expansion: exact match; corner components zero")


def run_selected_form_dimensions():
    """Contrast the scalar z[x,y] witness with s3 on noncommutative corners."""
    p = 3
    B = upper_triangular(2, p)
    A = t2_over_corner(B)
    der = A.derivation_space_vectors()
    assert len(der) == 8 and len(A.center_basis()) == 1
    forms = {
        "z[x,y]": [0, 0, 0, 0, 1, -1],
        "s3": ALT,
        "[[x,y],z]": [1, 0, -1, 0, -1, 1],
        "[[x,z],y]": [0, 1, -1, 1, -1, 0],
    }
    for name, vector in forms.items():
        coeffs = {ORDER3[i]: vector[i] % p for i in range(6)}
        V = A.f_derivation_space(coeffs, 3)
        gamma = A.center_valued_gamma_space(coeffs, 3, True)
        std = span_basis(der + gamma, p, A.dim * A.dim)
        V_rref = span_basis(V, p, A.dim * A.dim)
        vin = all(in_span(v, std, p, A.dim * A.dim) for v in V)
        std_in_v = all(in_span(v, V_rref, p, A.dim * A.dim) for v in std)
        print(f"T_2(T_2(F_3)), {name}: dimV={len(V)}, dimDer={len(der)}, "
              f"dimGamma={len(gamma)}, dimStd={len(std)}, VsubsetStd={vin}, "
              f"StdsubsetV={std_in_v}")
        if name == "z[x,y]":
            assert len(V) == len(der) and vin
        elif name == "s3":
            assert len(V) == 9 and not vin
        else:
            assert len(V) == len(std) == 12 and vin and std_in_v


def run_triangular_matrices():
    for p in (2, 3, 5):
        for n in (2, 3, 4):
            al = upper_triangular(n, p)
            _, idx = triangular_pairs(n)
            # D(X)=x_11 E_1n.
            D = single_entry_map(al, idx[(0, 0)], idx[(0, n - 1)])
            check_case(al, D, f"T_{n}(F_{p}), D(X)=x11*E_1{n}")
    al = upper_triangular(5, 3)
    _, idx = triangular_pairs(5)
    D = single_entry_map(al, idx[(0, 0)], idx[(0, 4)])
    check_case(al, D, "T_5(F_3), D(X)=x11*E_15")


def run_split_noncommutative_corners():
    for p in (2, 3, 5):
        B = upper_triangular(2, p)
        A = t2_over_corner(B)
        # Validate the constructed finite algebra and the theorem's hypotheses.
        assert all(A.mul(A.unit, x) == x and A.mul(x, A.unit) == x
                   for x in A.basis())
        assert all(A.mul(A.mul(x, y), z) == A.mul(x, A.mul(y, z))
                   for x, y, z in product(A.basis(), repeat=3))
        u = B.basis()[1]  # inner E_12; [B,B]u=u[B,B]=0.
        for b, c in product(B.basis(), repeat=2):
            bc = B.mul(b, c)
            cb = B.mul(c, b)
            comm = tuple((bc[i] - cb[i]) % p for i in range(B.dim))
            assert all(v == 0 for v in B.mul(comm, u))
            assert all(v == 0 for v in B.mul(u, comm))
        D = left_corner_map(A, B, u)
        check_case(A, D, f"T_2(T_2(F_{p})), u=inner E12")
        print(f"T_2(T_2(F_{p})): unit, associativity, and commutator annihilation pass")

    # Negative control: the same formula with u=E11 does not satisfy the identity.
    p = 3
    B = upper_triangular(2, p)
    A = t2_over_corner(B)
    D = left_corner_map(A, B, B.basis()[0])
    failure = f_derivation_failure(A, D, alternating(p))
    assert failure is not None
    print("negative control T_2(T_2(F_3)), u=inner E11: identity fails as expected")


def run_commutative_corners():
    for p in (2, 3, 5):
        for m in (1, 2, 3):
            al = block_upper(m, p)
            # B=C=F_p, u is the first module basis vector.
            D = single_entry_map(al, 0, 2)
            check_case(al, D, f"BlockUpper({m},F_{p}), commutative corners")


def run_incidence_with_minimum():
    for p in (2, 3):
        al = star3_min(p)
        elems = [0, 1, 2, 3]
        rel = {(0, 0), (0, 1), (0, 2), (0, 3),
               (1, 1), (2, 2), (3, 3)}
        _, idx = poset_pairs(elems, rel)
        D = single_entry_map(al, idx[(0, 0)], idx[(0, 1)])
        check_case(al, D, f"Star3Min(F_{p}), maximal u=E_01")

        al = diamond4(p)
        rel = {(0, 0), (0, 1), (0, 2), (0, 3), (1, 1),
               (1, 3), (2, 2), (2, 3), (3, 3)}
        _, idx = poset_pairs(elems, rel)
        D = single_entry_map(al, idx[(0, 0)], idx[(0, 3)])
        check_case(al, D, f"Diamond4(F_{p}), maximal u=E_03")


def main():
    check_symbolic_expansion()
    run_selected_form_dimensions()
    run_triangular_matrices()
    run_split_noncommutative_corners()
    run_commutative_corners()
    run_incidence_with_minimum()
    print("ALL ALTERNATING-OBSTRUCTION CHECKS PASSED")


if __name__ == "__main__":
    main()
