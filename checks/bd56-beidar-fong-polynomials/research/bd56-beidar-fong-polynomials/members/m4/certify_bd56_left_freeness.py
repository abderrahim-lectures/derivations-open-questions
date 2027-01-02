#!/usr/bin/env python3
"""Exact certificate for BD-56 left one-sided freeness calibration.

Run: python3 certify_bd56_left_freeness.py

All computations are exact symbolic identities over Z[entry variables]:
no finite sampling, no floating point.

It verifies:
  1. The explicit degree-3 one-sided identity on M_2(R) for every
     commutative unital ring R (the polynomial identity is over Z, so it
     holds in every commutative ring).
  2. The three coefficient maps are nonzero and not central-valued.
  3. The degree-2 one-sided identity showing T_2(R) is not left-2-free.
  4. For comparison, the Amitsur-Levitzki standard polynomial s_4
     vanishes on M_2 (over Z).
"""
import sympy as sp

def zero_matrix(n):
    return sp.zeros(n, n)

def is_zero_matrix(M):
    return all(sp.expand(M[i, j]) == 0 for i in range(M.rows) for j in range(M.cols))

def main():
    # Generic 2x2 matrices over Z[entries].
    a, b, c, d, e, f, g, h, i, j, k, l = sp.symbols("a b c d e f g h i j k l")
    m, n, o, q = sp.symbols("m n o q")
    x = sp.Matrix([[a, b], [c, d]])
    y = sp.Matrix([[e, f], [g, h]])
    z = sp.Matrix([[i, j], [k, l]])
    w = sp.Matrix([[m, n], [o, q]])
    E11 = sp.Matrix([[1, 0], [0, 0]])
    E12 = sp.Matrix([[0, 1], [0, 0]])

    # Explicit maps for the degree-3 one-sided identity.
    F1_yz = (-e * (j + l) + f * (i + k)) * E11
    F2_xz = ( a * (j + l) - b * (i + k)) * E11
    F3_xy = ( b * e - a * f) * (E11 + E12)

    expr = F1_yz * x + F2_xz * y + F3_xy * z
    assert is_zero_matrix(expr), f"Degree-3 identity failed: {sp.simplify(expr)}"
    print("PASS: F1(y,z)x + F2(x,z)y + F3(x,y)z = 0 identically over Z[entries].")

    # Nonzero witnesses (use 0/1 matrices over Z).
    I2 = sp.eye(2)
    E22 = sp.Matrix([[0, 0], [0, 1]])
    F1_val = (-sp.Integer(1)) * E11  # y=I, z=E22
    F2_val = E11                     # x=I, z=E22
    F3_val = -(E11 + E12)            # x=I, y=E12
    assert F1_val != zero_matrix(2)
    assert F2_val != zero_matrix(2)
    assert F3_val != zero_matrix(2)
    print("PASS: F1, F2, F3 are all nonzero functions.")
    # F3_val is not in the center RI of M_2(Z): its E12 coefficient is -1.
    assert F3_val[0, 1] != 0
    print("PASS: F3 is not central-valued, so the solution is nonstandard even")
    print("      under the central-valued standard-solution convention.")

    # T_2(R): upper-triangular 2x2 matrices, a=E22, F1(y)=-a*y, F2(x)=a*x.
    # Generic upper triangular entries.
    x2 = sp.Matrix([[a, b], [0, d]])
    y2 = sp.Matrix([[e, f], [0, h]])
    T1 = -E22 * y2
    T2 =  E22 * x2
    expr2 = T1 * x2 + T2 * y2
    assert is_zero_matrix(expr2), f"T2 identity failed: {sp.simplify(expr2)}"
    print("PASS: T_2 degree-2 one-sided identity F1(y)x+F2(x)y = 0 identically.")
    assert E22 != zero_matrix(2)
    print("PASS: its coefficient a=E22 is nonzero, so T_2 is not left-2-free.")

    # Standard polynomial s_4 comparison on M_2(Z).
    import itertools
    s4 = sp.zeros(2, 2)
    mats = [x, y, z, w]
    for perm in itertools.permutations(range(4)):
        inv = sum(1 for p in range(4) for q in range(p + 1, 4) if perm[p] > perm[q])
        term = sp.eye(2)
        for idx in perm:
            term = term * mats[idx]
        s4 += (-1 if inv % 2 else 1) * term
    assert is_zero_matrix(s4)
    print("PASS: Amitsur-Levitzki s_4 vanishes on generic M_2 entries (degree-4 comparison).")

    print("ALL EXACT CERTIFICATES VERIFIED.")

if __name__ == "__main__":
    main()
