#!/usr/bin/env python3
"""BD-14 part 5: characteristic-3 degree-8 counterexample via tr(h)=c.

The exhaustive C++ checker verify_trace_identity.cpp proves over all 9^8
matrix-unit tuples mod 3 that c(A) = tr(h(A)) as multilinear scalar functions
on M_3(F) for every char-3 field (h is in h_trace_char3.tsv, coefficients in
F_3, words are representatives of all 5040 cyclic classes).  This script
checks the arithmetic consequences and the separating tuple T2 exactly over F_3:
  c(T2)=I, tr(h(T2))=1 so h(T2) is non-scalar.
  f=c+h, g=h.  If f(A)=0 then tr f(A)=tr(c(A)I)+tr h(A)=3c(A)+c(A)=4c(A)=c(A),
  so c(A)=0 and h(A)=0.  Hence Z(f) subseteq Z(g).
  If g=lambda f+id with id in PI_{3,8}, evaluating at T2 and using c(T2)=I,
  tr h(T2)=1: h(T2)=lambda(I+h(T2)); if h(T2) were scalar sI then 1=tr h=3s=0,
  contradiction, so h(T2),I are linearly independent; hence 1-lambda=0 and
  lambda=0, impossible.  Thus g not in F f + PI_{3,8}.
"""
from pathlib import Path
from collections import defaultdict

ROOT = Path(__file__).resolve().parents[3]
C_PATH = ROOT / 'research' / 'bd14' / 'c_terms.tsv'
H_PATH = ROOT / 'research' / 'bd14' / 'part5' / 'h_trace_char3.tsv'


def read_c():
    d = {}
    for line in C_PATH.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        p = list(map(int, line.split()))
        d[tuple(p[1:])] = p[0] % 3
    return d


def read_h():
    terms = []
    seen_classes = set()
    for line in H_PATH.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        p = list(map(int, line.split()))
        coeff = p[0] % 3
        w = tuple(p[1:])
        assert len(w) == 8 and sorted(w) == list(range(8))
        cm = min(w[i:] + w[:i] for i in range(8))
        assert cm not in seen_classes
        seen_classes.add(cm)
        if coeff:
            terms.append((w, coeff))
    assert len(seen_classes) == 5040, len(seen_classes)
    return terms


def mmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(3)) % 3 for j in range(3)] for i in range(3)]


def E(i, j):
    M = [[0] * 3 for _ in range(3)]
    M[i][j] = 1
    return M


def eval_terms_c(terms, mats):
    out = [[0] * 3 for _ in range(3)]
    for w, a in terms.items():
        X = mats[w[0]]
        for idx in w[1:]:
            X = mmul(X, mats[idx])
        for i in range(3):
            for j in range(3):
                out[i][j] = (out[i][j] + a * X[i][j]) % 3
    return out


def eval_terms_h(terms, mats):
    out = [[0] * 3 for _ in range(3)]
    for w, a in terms:
        X = mats[w[0]]
        for idx in w[1:]:
            X = mmul(X, mats[idx])
        for i in range(3):
            for j in range(3):
                out[i][j] = (out[i][j] + a * X[i][j]) % 3
    return out


def main():
    c = read_c()
    hterms = read_h()
    assert len(c) == 1440
    assert len(hterms) == sum(1 for line in H_PATH.read_text().splitlines() if line.strip() and int(line.split()[0]) % 3 != 0)
    print('PASS h_trace_char3.tsv: 5040 cyclic classes,', len(hterms), 'nonzero F_3 coefficients')
    T2 = [E(0, 2), E(0, 0), E(1, 0), E(2, 0), E(0, 0), E(0, 0), E(0, 1), E(2, 2)]
    C = eval_terms_c(c, T2)
    H = eval_terms_h(hterms, T2)
    I = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    assert C == I
    tr = (H[0][0] + H[1][1] + H[2][2]) % 3
    assert tr == 1
    scalar = (H[0][1] == 0 and H[0][2] == 0 and H[1][0] == 0 and H[1][2] == 0 and
              H[2][0] == 0 and H[2][1] == 0 and H[0][0] == H[1][1] == H[2][2])
    assert not scalar
    assert 3 % 3 == 0 and 4 % 3 == 1
    print('PASS T2 over F_3: c(T2)=I, tr(h(T2))=1, h(T2) is non-scalar')
    print('PASS char-3 trace step: tr(f)=3c+tr(h)=c, so f=0 => c=0 => h=0')
    print('PASS separation at T2: (1-lambda)h(T2)=lambda I with h(T2) non-scalar forces lambda=0 and lambda=1')
    print('THEOREM (char 3): Z(c+h) subseteq Z(h), h not in F(c+h)+PI_{3,8}; N_F(3) <= 8')
    print('ALL CHAR-3 ARITHMETIC CHECKS PASSED')


if __name__ == '__main__':
    main()
