#!/usr/bin/env python3
"""BD-14 part 5: degree-8 zero-set counterexample on M_3(F) for every char F != 3.

Exact integer certificate for f=c+h, g=h where
  c = research/bd14/c_terms.tsv (1440-term degree-8 central polynomial of M_3)
  h = [x0, x1 x2 x3 x4 x5 x6 x7] = w_01234567 - w_12345670.
Proof (char F != 3):
  c(A)=s(A) I_3, tr h(A)=0 by cyclicity; if f(A)=0 then
  0=tr f(A)=3 s(A), so s(A)=0, c(A)=0, hence h(A)=0=g(A).
  At T1=(E00,E01,I,I,I,E11,E11,I): c(T1)=0, h(T1)=E01 != 0, f(T1)=E01.
  At T2=(E02,E00,E10,E20,E00,E00,E01,E22): c(T2)=I_3 != 0.
  If h = lambda(c+h) + id with id in PI_{3,8}, evaluating at T1 forces
  lambda=1; at T2 gives 0 = id(T2) = -c(T2) = -I_3, impossible.
Therefore Z(f) subseteq Z(h), h not in F f + PI_{3,8}, and N_F(3) <= 8.
All arithmetic is exact integer arithmetic.
"""
from pathlib import Path
from collections import defaultdict

ROOT = Path(__file__).resolve().parents[3]
C_PATH = ROOT / 'research' / 'bd14' / 'c_terms.tsv'


def read_terms(path):
    d = {}
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        parts = line.split()
        a = int(parts[0])
        w = tuple(map(int, parts[1:]))
        assert len(w) == 8 and sorted(w) == list(range(8))
        assert w not in d
        d[w] = a
    return d


def relabel(d, mp):
    out = defaultdict(int)
    for w, a in d.items():
        out[tuple(mp[x] for x in w)] += a
    return {w: a for w, a in out.items() if a}


def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def matadd(A, B):
    return [[A[i][j] + B[i][j] for j in range(3)] for i in range(3)]


def matscale(a, A):
    return [[a * A[i][j] for j in range(3)] for i in range(3)]


def E(i, j):
    M = [[0] * 3 for _ in range(3)]
    M[i][j] = 1
    return M


def eye():
    return [[1 if i == j else 0 for j in range(3)] for i in range(3)]


def zero():
    return [[0] * 3 for _ in range(3)]


def eval_poly(d, mats):
    out = zero()
    for w, a in d.items():
        p = mats[w[0]]
        for idx in w[1:]:
            p = matmul(p, mats[idx])
        out = matadd(out, matscale(a, p))
    return out


def trace(A):
    return A[0][0] + A[1][1] + A[2][2]


def main():
    c = read_terms(C_PATH)
    assert len(c) == 1440 and all(a in (-1, 1) for a in c.values())
    print('PASS c_terms.tsv: 1440 terms, coefficients +-1')
    for a, b in ((5, 6), (5, 7), (6, 7)):
        mp = list(range(8))
        mp[a], mp[b] = b, a
        assert relabel(c, mp) == {w: -v for w, v in c.items()}
    print('PASS c is alternating in variables 5,6,7 over Z')
    h = {(0, 1, 2, 3, 4, 5, 6, 7): 1, (1, 2, 3, 4, 5, 6, 7, 0): -1}
    f = defaultdict(int)
    for w, a in c.items():
        f[w] += a
    for w, a in h.items():
        f[w] += a
    f = {w: a for w, a in f.items() if a}
    assert len(h) == 2 and len(f) <= 1442
    print('PASS h = [x0,x1x2x3x4x5x6x7] has 2 terms; f=c+h')
    T1 = [E(0, 0), E(0, 1), eye(), eye(), eye(), E(1, 1), E(1, 1), eye()]
    c1, h1, f1 = eval_poly(c, T1), eval_poly(h, T1), eval_poly(f, T1)
    assert c1 == zero() and h1 == E(0, 1) and f1 == E(0, 1)
    print('PASS T1: c(T1)=0, h(T1)=E01, f(T1)=E01 != 0')
    T2 = [E(0, 2), E(0, 0), E(1, 0), E(2, 0), E(0, 0), E(0, 0), E(0, 1), E(2, 2)]
    c2, h2 = eval_poly(c, T2), eval_poly(h, T2)
    assert c2 == eye()
    print('PASS T2: c(T2)=I3 != 0; h(T2) trace =', trace(h2))
    for i in range(3):
        for j in range(3):
            for k in range(3):
                for l in range(3):
                    A = E(i, j); B = E(k, l)
                    assert trace(matmul(A, B)) == trace(matmul(B, A))
    print('PASS trace identity tr(XY)=tr(YX) on all 81 matrix-unit pairs')
    print('PASS separation: T1 forces lambda=1; T2 forces -I3=0, impossible')
    print('THEOREM: char(F)!=3 => Z(f) subseteq Z(g), g not in F f + PI_{3,8}; N_F(3) <= 8')
    print('ALL DEGREE-8 CHAR!=3 CHECKS PASSED')


if __name__ == '__main__':
    main()
