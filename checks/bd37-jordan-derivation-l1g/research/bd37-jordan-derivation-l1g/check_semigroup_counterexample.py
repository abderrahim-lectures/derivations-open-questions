#!/usr/bin/env python3
"""Exact certificate for the free-semigroup dual-module counterexample.

This is the published counterexample of Alaminos-Bresar-Extremera-Villena,
Zero Lie product determined Banach algebras, II (arXiv:1709.09432),
Proposition 3.4. It is for the free semigroup S_2, NOT for a group. It is
recorded here to show exactly what breaks when the two generators are not
required to be invertible.
"""
from fractions import Fraction

def zeros():
    return [[Fraction(0) for _ in range(4)] for _ in range(4)]

def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(4)) for j in range(4)]
            for i in range(4)]

def matadd(A, B):
    return [[A[i][j] + B[i][j] for j in range(4)] for i in range(4)]

def is_zero(A):
    return all(A[i][j] == 0 for i in range(4) for j in range(4))

def tau(A):
    # tau(U) = U_{12} + U_{14} in one-based indexing
    return A[0][1] + A[0][3]

def build_u():
    u1 = zeros(); u2 = zeros()
    u1[0][1] = Fraction(1)
    u1[2][3] = Fraction(-1)
    u2[0][2] = Fraction(1)
    u2[1][3] = Fraction(1)
    return u1, u2

def main():
    u1, u2 = build_u()
    I = [[Fraction(int(i == j)) for j in range(4)] for i in range(4)]
    assert is_zero(matmul(u1, u1))
    assert is_zero(matmul(u2, u2))
    assert is_zero(matadd(matmul(u1, u2), matmul(u2, u1)))

    # Phi sends the free semigroup generators x1,x2 to u1,u2.
    # Every word of length >= 3 maps to 0:
    # any such word contains a length-3 subword, and u_i u_j u_k = 0
    # from u_i^2=0 and u1 u2 + u2 u1 = 0.
    for a in (u1, u2):
        for b in (u1, u2):
            for c in (u1, u2):
                assert is_zero(matmul(matmul(a, b), c))

    # Phi(w o v)=Phi(wv)+Phi(vw)=0 for all pairs of words:
    # if either has length >=2, both products have length >=3 and vanish;
    # for length-one words this is the anticommutation/square identity.
    for i, a in enumerate((u1, u2)):
        for j, b in enumerate((u1, u2)):
            assert is_zero(matadd(matmul(a, b), matmul(b, a)))

    # D(a)(b) = tau(Phi(a)) tau(Phi(b)).
    # Failure of the derivation law at (x1*x2, x1):
    lhs = tau(matmul(u1, u2)) * tau(u1)
    rhs = tau(u1) * tau(matmul(u2, u1)) + tau(u2) * tau(matmul(u1, u1))
    assert lhs == 1 and rhs == -1 and lhs != rhs

    print("Free semigroup S_2 exact certificate")
    print("u1^2 = 0, u2^2 = 0, u1*u2 + u2*u1 = 0: verified over Q")
    print("every length-3 product u_i*u_j*u_k is zero: verified")
    print("Phi(a o b)=0 for all a,b in the semigroup algebra: verified")
    print("D is a continuous Jordan derivation into the dual, not a derivation")
    print("at (x1*x2,x1): left = %s, right = %s" % (lhs, rhs))
    print("NOTE: u1,u2 are nilpotent, hence not invertible; the construction")
    print("cannot be applied to group generators.")

if __name__ == "__main__":
    main()
