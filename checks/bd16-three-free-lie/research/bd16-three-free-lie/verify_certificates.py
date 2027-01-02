#!/usr/bin/env python3
"""Exact integer certificates for BD-16 counterexamples and algebraic identities.

All matrices have integer entries; all identities are checked over Z, hence in every
field.  No floating point and no randomness.
"""
from fractions import Fraction

def Aij(n, i, j):
    return [[1 if (a, b) == (i, j) else 0 for b in range(n)] for a in range(n)]

def add(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A))] for i in range(len(A))]

def scale(c, A):
    return [[c * A[i][j] for j in range(len(A))] for i in range(len(A))]

def sub(A, B):
    return add(A, scale(-1, B))

def mm(A, B):
    n = len(A)
    return [[sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]

def zero(A):
    return all(x == 0 for row in A for x in row)

def is_scalar(A):
    n = len(A)
    c = A[0][0]
    return c, all(A[i][j] == (c if i == j else 0) for i in range(n) for j in range(n))

def matstr(A):
    return '[' + ','.join(''.join(str(x) for x in row) if all(0 <= x < 10 for x in row) else str(row) for row in A) + ']'

def skew(n, i, j):
    return sub(Aij(n, i, j), Aij(n, j, i))

def check_sl2():
    print("1. sl_2 in its 3-dimensional irreducible matrix envelope M_3(F)")
    H = [[1, 0, 0], [0, 0, 0], [0, 0, -1]]
    E = add(Aij(3, 0, 1), Aij(3, 1, 2))
    F = add(Aij(3, 1, 0), Aij(3, 2, 1))
    basis = [H, E, F]
    T = [Aij(3, 1, 0), scale(-1, Aij(3, 0, 0)), Aij(3, 2, 0)]
    print("   basis: H=E00-E22, E=E01+E12, F=E10+E21")
    print("   T(H)=E10, T(E)=-E00, T(F)=E20")
    for i in range(3):
        for j in range(3):
            assert zero(add(mm(basis[i], T[j]), mm(basis[j], T[i])))
    assert not all(zero(X) for X in T)
    # Lie algebra check [H,E]=E, [H,F]=-F, [E,F]=H
    assert zero(sub(sub(mm(H, E), mm(E, H)), E))
    assert zero(add(sub(mm(H, F), mm(F, H)), F))
    assert zero(sub(sub(mm(E, F), mm(F, E)), H))
    print("   checked [H,E]=E, [H,F]=-F, [E,F]=H and xT(y)+yT(x)=0 on all 9 basis pairs")
    print("   T != 0; hence an =0 basic FI at m=2, I=empty, J={1,2} has non-standard solution (F_1=F_2=T)")
    print("   PASS sl_2 fails condition (a) in M_3 over every field")

def check_so3():
    print("2. so_3 in M_3(F): skew-symmetric 3x3 matrices")
    A = skew(3, 0, 1); B = skew(3, 0, 2); C = skew(3, 1, 2)
    basis = [A, B, C]
    T = [Aij(3, 2, 0), scale(-1, Aij(3, 1, 0)), Aij(3, 0, 0)]
    print("   basis: A01=E01-E10, A02=E02-E20, A12=E12-E21")
    print("   T(A01)=E20, T(A02)=-E10, T(A12)=E00")
    for i in range(3):
        for j in range(3):
            assert zero(add(mm(basis[i], T[j]), mm(basis[j], T[i])))
    assert not all(zero(X) for X in T)
    print("   checked xT(y)+yT(x)=0 on all 9 basis pairs; T != 0")
    print("   PASS so_3 fails condition (a) in M_3 over every field")

def check_so4():
    print("3. so_4 in M_4(F): skew-symmetric 4x4 matrices")
    pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    basis = [skew(4, i, j) for (i, j) in pairs]
    # T(A01)=-A23, T(A02)=A13, T(A03)=-A12, T(A12)=-A03, T(A13)=A02, T(A23)=-A01
    T = [scale(-1, skew(4, 2, 3)), skew(4, 1, 3), scale(-1, skew(4, 1, 2)),
         scale(-1, skew(4, 0, 3)), skew(4, 0, 2), scale(-1, skew(4, 0, 1))]
    print("   T(A01)=-A23, T(A02)=A13, T(A03)=-A12, T(A12)=-A03, T(A13)=A02, T(A23)=-A01")
    scalar_pairs = 0; nonzero_pairs = []
    for i in range(6):
        for j in range(6):
            X = add(mm(basis[i], T[j]), mm(basis[j], T[i]))
            c, ok = is_scalar(X)
            assert ok, (i, j, X)
            scalar_pairs += 1
            if c != 0:
                nonzero_pairs.append((pairs[i], pairs[j], c))
    print("   checked %d basis pairs: xT(y)+yT(x) is a scalar matrix in every case" % scalar_pairs)
    print("   nonzero scalar witnesses: %s" % (nonzero_pairs,))
    print("   PASS so_4 fails condition (b) in M_4 over every field")

def check_triangular_identity():
    print("4. T_n(F) (scalar upper triangular matrices), Example 3.33 of Bresar 2023 survey")
    for n in range(2, 7):
        # basis E_ij, i <= j
        basis = [Aij(n, i, j) for i in range(n) for j in range(i, n)]
        e1n = Aij(n, 0, n - 1)
        # E(x) = e1n x ; check E(x1)x2 - E(x2)x1 = 0 for all basis pairs
        for X in basis:
            for Y in basis:
                EX = mm(e1n, X); EY = mm(e1n, Y)
                assert zero(sub(mm(EX, Y), mm(EY, X)))
        assert not zero(e1n)
        print("   n=%d: checked %d basis pairs, E(x)=e_{1n}x nonzero, E(x1)x2-E(x2)x1=0" % (n, len(basis) ** 2))
    print("   PASS T_n(F) fails condition (a) at m=2, I={1,2}, J=empty over every field")

def check_orthogonal_generation():
    print("5. Algebraic identity for so_n(F)+F I_n generation and centrality (n=3..10)")
    checks = 0
    for n in range(3, 11):
        for i in range(n):
            for j in range(n):
                if i == j:
                    continue
                for k in range(n):
                    if k in (i, j):
                        continue
                    Sij = skew(n, i, j); Sjk = skew(n, j, k)
                    assert zero(sub(mm(Sij, Sjk), Aij(n, i, k)))
                    checks += 1
        for i in range(n):
            for j in range(n):
                if i != j:
                    assert zero(sub(mm(Aij(n, i, j), Aij(n, j, i)), Aij(n, i, i)))
                    checks += 1
    print("   checked %d matrix-unit product identities for n=3..10" % checks)
    print("   PASS so_n(F) generates M_n(F) associatively for n>=3, all characteristics")

if __name__ == '__main__':
    print("=== BD-16 exact algebraic certificates (integer arithmetic) ===")
    check_sl2()
    check_so3()
    check_so4()
    check_triangular_identity()
    check_orthogonal_generation()
    print("ALL BD-16 ALGEBRAIC CERTIFICATES PASSED")
