#!/usr/bin/env python3
"""Exact integer verifier for the BD-14 part-5 degree-8 counterexample (m2, d12).

Checks:
  * c_terms.tsv (repo research/bd14/c_terms.tsv) at the witness A* gives I_3;
  * r_terms.tsv gives r(A*) = diag(-1,0,1), traceless;
  * r is the commutator [x8 x4 x6 x5, x7 x3 x2 x1];
  * I_3 and r(A*) are linearly independent;
  * f=c+r and g=c+2r at A* are linearly independent (alpha=1,beta=2).

The symbolic zero-set proof Z(f)=Z(g)=Z(c) cap Z(r) over char F != 3 is in proof.md
and uses the already verified centrality of c (research/bd14/verify_m3_central.py).
"""
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]   # .../repo/.ultramath/smycr0uz8/m2 -> repo


def read_terms(path):
    d = {}
    for line in open(path):
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        p = line.split()
        coef = int(p[0])
        word = tuple(map(int, p[1:]))
        assert word not in d
        d[word] = coef
    return d


def zero():
    return [[0, 0, 0], [0, 0, 0], [0, 0, 0]]


def E(i, j):  # 1-based matrix units for readability
    M = zero()
    M[i - 1][j - 1] = 1
    return M


def mul(A, B):
    C = zero()
    for i in range(3):
        for k in range(3):
            if A[i][k]:
                for j in range(3):
                    C[i][j] += A[i][k] * B[k][j]
    return C


def add(A, B):
    return [[A[i][j] + B[i][j] for j in range(3)] for i in range(3)]


def scale(a, A):
    return [[a * A[i][j] for j in range(3)] for i in range(3)]


def ev(poly, mats):
    out = zero()
    for w, coef in poly.items():
        P = mats[w[0]]
        for x in w[1:]:
            P = mul(P, mats[x])
        out = add(out, scale(coef, P))
    return out


def main():
    cpath = REPO / 'research' / 'bd14' / 'c_terms.tsv'
    c = read_terms(cpath)
    r = read_terms(HERE / 'r_terms.tsv')
    assert len(c) == 1440 and set(c.values()) <= {-1, 1}
    assert len(r) == 2
    # zero-based variable convention of c_terms.tsv:
    # x1..x8 -> symbols 0..7
    A = [E(1, 3), E(1, 1), E(2, 1), E(3, 1),
         E(1, 1), E(1, 1), E(1, 2), E(3, 3)]
    I3 = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    R = [[-1, 0, 0], [0, 0, 0], [0, 0, 1]]
    cA = ev(c, A)
    rA = ev(r, A)
    assert cA == I3, cA
    assert rA == R, rA
    assert rA[0][0] + rA[1][1] + rA[2][2] == 0

    # check r = [U,V], U word 7,3,5,4 ; V word 6,2,1,0 (zero-based)
    U = [7, 3, 5, 4]
    V = [6, 2, 1, 0]
    def wordval(w):
        P = A[w[0]]
        for x in w[1:]:
            P = mul(P, A[x])
        return P
    UV = mul(wordval(U), wordval(V))
    VU = mul(wordval(V), wordval(U))
    commute = [[UV[i][j] - VU[i][j] for j in range(3)] for i in range(3)]
    assert commute == rA
    assert r == {tuple(U + V): 1, tuple(V + U): -1}

    # independence of I3 and R (e.g. 2x2 minor rows (2,2),(1,1))
    assert I3[1][1] * R[0][0] - I3[0][0] * R[1][1] == -1

    # alpha=1, beta=2 witness values
    fA = add(I3, scale(1, R))
    gA = add(I3, scale(2, R))
    assert fA == [[0, 0, 0], [0, 1, 0], [0, 0, 2]]
    assert gA == [[-1, 0, 0], [0, 1, 0], [0, 0, 3]]
    # f(A*), g(A*) independent: 2x2 minor using entries (1,1),(3,3) is nonzero
    assert fA[0][0] * gA[2][2] - fA[2][2] * gA[0][0] != 0

    # exact certificate for the first minor above:
    # (1,1),(2,2) submatrix of I,R: [[1,1],[0,-1]] det -1
    print('PASS c_terms.tsv has 1440 terms, coefficients +-1')
    print('PASS c(A*) = I_3 exactly over Z')
    print('PASS r has two terms and r(A*) = diag(-1,0,1), trace 0')
    print('PASS r = [x8x4x6x5, x7x3x2x1] (zero-based 7354 / 6210)')
    print('PASS I_3 and r(A*) are linearly independent (minor -1 / I3,R independent)')
    print('PASS f(A*) = diag(0,1,2), g(A*) = diag(-1,1,3) for alpha=1,beta=2; independent')
    print('ALL DEGREE-8 COUNTEREXAMPLE CHECKS PASSED')


if __name__ == '__main__':
    main()
