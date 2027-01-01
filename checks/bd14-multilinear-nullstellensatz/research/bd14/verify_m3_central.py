#!/usr/bin/env python3
"""Exact verification for BD-14 M_3 degree-8 central polynomial and degree-9 counterexample.

All arithmetic is exact integer arithmetic (int64; bounds are far below overflow).
No randomized checks are used for the proved assertions.  The only finite
enumeration is the deterministic basis check of the 3-weak identity w.
"""
from pathlib import Path
from collections import defaultdict
from itertools import product, combinations
import hashlib
import numpy as np

HERE = Path(__file__).resolve().parent


def read_terms(fn, length):
    d = {}
    with open(HERE / fn) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split()
            coef = int(parts[0])
            word = tuple(map(int, parts[1:]))
            assert len(word) == length
            assert word not in d
            d[word] = coef
    return d


def relabel(d, mp):
    out = defaultdict(int)
    for w, a in d.items():
        out[tuple(mp[x] for x in w)] += a
    return {w: a for w, a in out.items() if a}


def sha256(fn):
    return hashlib.sha256((HERE / fn).read_bytes()).hexdigest()


def eval_poly(d, mats, dim=3):
    out = np.zeros((dim, dim), dtype=np.int64)
    for w, a in d.items():
        p = mats[w[0]]
        for j in w[1:]:
            p = p @ mats[j]
        out += a * p
    return out


def main():
    print('BD-14 M_3 degree-8 central polynomial verification')
    print('w_terms.tsv sha256', sha256('w_terms.tsv'))
    print('c_terms.tsv sha256', sha256('c_terms.tsv'))

    w = read_terms('w_terms.tsv', 6)
    c_file = read_terms('c_terms.tsv', 8)
    assert len(w) == 360 and set(w.values()) <= {-1, 1}
    assert len(c_file) == 1440 and set(c_file.values()) <= {-1, 1}
    print('PASS term files: |supp(w)|=360, |supp(c)|=1440, coefficients in {+1,-1}')

    # ---- symmetry checks on w (exact coefficient identities over Z) ----
    for a, b in ((3, 4), (3, 5), (4, 5)):
        mp = list(range(6))
        mp[a], mp[b] = b, a
        r = relabel(w, mp)
        assert all(r.get(k, 0) == -v for k, v in w.items())
        assert all(v == 0 for k, v in r.items() if k not in w)
    mp = list(range(6))
    mp[4] = 3  # identify y1 and y2
    r = relabel(w, mp)
    assert not r
    for cyc in ((1, 2, 0, 3, 4, 5), (2, 0, 1, 3, 4, 5)):
        r = relabel(w, cyc)
        assert r == w
    print('PASS w symmetries: alternating in y1,y2,y3 over Z (hence zero on repeated y in every char); cyclic in x0,x1,x2')

    # ---- construct f by x1 -> [u,v], x2 -> [s,t] ----
    # Old symbols of w: 0=x0 (weak), 1=x1, 2=x2, 3=y1, 4=y2, 5=y3.
    # New symbols of f: 0=x0 weak; 1=u,2=v; 3=s,4=t; 5=y1,6=y2,7=y3.
    f = defaultdict(int)
    def expand(pos, ww, acc, coef):
        if pos == 6:
            f[tuple(acc)] += coef
            return
        s = ww[pos]
        if s == 0:
            expand(pos + 1, ww, acc + [0], coef)
        elif s == 1:
            expand(pos + 1, ww, acc + [1, 2], coef)
            expand(pos + 1, ww, acc + [2, 1], -coef)
        elif s == 2:
            expand(pos + 1, ww, acc + [3, 4], coef)
            expand(pos + 1, ww, acc + [4, 3], -coef)
        else:
            expand(pos + 1, ww, acc + [s + 2], coef)
    for ww, a in w.items():
        expand(0, ww, [], a)
    f = {k: v for k, v in f.items() if v}
    assert len(f) == 1440 and set(f.values()) <= {-1, 1}
    assert all(len(ww) == 8 and sorted(ww) == list(range(8)) and ww.count(0) == 1 for ww in f)
    print('PASS f construction: multilinear degree 8, |supp(f)|=1440, linear in weak variable x0')

    # ---- Razmyslov transform f* around x0 (reverse each word around 0) ----
    c = defaultdict(int)
    for ww, a in f.items():
        i = ww.index(0)
        left, right = ww[:i], ww[i + 1:]
        c[right + (0,) + left] += a
    c = {k: v for k, v in c.items() if v}
    assert c == c_file
    print('PASS c = f* (Razmyslov transform around x0) equals c_terms.tsv term-by-term')

    # ---- deterministic basis check that w is a 3-weak identity over Z ----
    # sl_3 basis (8 matrices):
    sl = []
    def zero():
        return np.zeros((3, 3), dtype=np.int64)
    m = zero(); m[0, 0] = 1; m[1, 1] = -1; sl.append(m)
    m = zero(); m[1, 1] = 1; m[2, 2] = -1; sl.append(m)
    for i, j in ((0, 1), (1, 0), (0, 2), (2, 0), (1, 2), (2, 1)):
        m = zero(); m[i, j] = 1; sl.append(m)
    assert len(sl) == 8
    # full M_3 basis e_ij, row-major index 3*i+j
    E = []
    for i in range(3):
        for j in range(3):
            m = zero(); m[i, j] = 1; E.append(m)
    # Sanity: sl entries all have trace zero; trace pairing check optional.
    tuples = []
    for a, b, cc in product(range(8), repeat=3):
        for i, j, k in combinations(range(9), 3):
            tuples.append((a, b, cc, i, j, k))
    N = len(tuples)
    assert N == 8**3 * (9 * 8 * 7 // 6) == 43008
    mats_pos = []
    for pos in range(6):
        arr = np.empty((N, 3, 3), dtype=np.int64)
        for t, tup in enumerate(tuples):
            idx = tup[pos]
            arr[t] = sl[idx] if pos < 3 else E[idx]
        mats_pos.append(arr)
    out = np.zeros((N, 3, 3), dtype=np.int64)
    for ww, a in w.items():
        p = mats_pos[ww[0]]
        for j in ww[1:]:
            p = p @ mats_pos[j]
        out += a * p
    assert not np.any(out)
    print(f'PASS w basis check: {N} deterministic tuples (8^3 sl_3 basis x 9-choose-3 M_3 basis; alternation gives the rest), all evaluations zero over Z')

    # In characteristic 3, I_3 is also traceless (tr(I_3)=3=0).  It already
    # lies in the F_3-span of the 8 basis matrices above (I_3 =
    # (e11-e22) + 2(e22-e33)); as an independent completion audit, adjoin I_3
    # and check that every evaluation on the resulting 9^3 * C(9,3) tuples is
    # divisible by 3, hence zero in F_3.  The preceding 8^3 integer check
    # already suffices for every characteristic.
    weak9 = sl + [np.eye(3, dtype=np.int64)]
    tuples9 = [(a, b, cc, i, j, k)
               for a, b, cc in product(range(9), repeat=3)
               for i, j, k in combinations(range(9), 3)]
    N9 = len(tuples9)
    assert N9 == 9**3 * (9 * 8 * 7 // 6) == 61236
    mats_pos9 = []
    for pos in range(6):
        arr = np.empty((N9, 3, 3), dtype=np.int64)
        for t, tup in enumerate(tuples9):
            idx = tup[pos]
            arr[t] = weak9[idx] if pos < 3 else E[idx]
        mats_pos9.append(arr)
    out9 = np.zeros((N9, 3, 3), dtype=np.int64)
    for ww, a in w.items():
        p = mats_pos9[ww[0]]
        for j in ww[1:]:
            p = p @ mats_pos9[j]
        out9 += a * p
    assert not np.any(out9 % 3)
    print(f'PASS extra characteristic-3 I_3 audit: {N9} tuples give values divisible by 3 (zero in F_3)')

    # ---- explicit nonzero evaluation and non-proportionality witness ----
    # A1..A7 = e02,e00,e10,e20,e00,e00,e01; A8=e22 (flat 8), A9=e11 (flat 4)
    A_idx = [2, 0, 3, 6, 0, 0, 1]
    I3 = np.eye(3, dtype=np.int64)
    val8 = eval_poly(c, [E[i] for i in A_idx] + [E[8]])
    val9 = eval_poly(c, [E[i] for i in A_idx] + [E[4]])
    assert np.array_equal(val8, I3)
    assert np.array_equal(val9, -I3)
    h1 = val8 @ E[4]   # c(A1..A8) A9 = e11
    h2 = val9 @ E[8]   # c(A1..A7,A9) A8 = -e22
    assert np.array_equal(h1, E[4]) and np.array_equal(h2, -E[8])
    mat = np.vstack([h1.reshape(9), h2.reshape(9)])
    assert np.linalg.matrix_rank(mat) == 2
    print('PASS nonzero witness: c(E13,E11,E21,E31,E11,E11,E12,E33)=I, c(E13,E11,E21,E31,E11,E11,E12,E22)=-I')
    print('PASS separation witness: h1=E22, h2=-E33 are linearly independent over every field')

    # ---- explicit degree-9 pair for alpha=1, beta=2 (valid over Q and char p != 2,3) ----
    f9 = read_terms('f9_Q_a1_b2.tsv', 9)
    g9 = read_terms('g9_Q_a1_b2.tsv', 9)
    h1t = defaultdict(int)
    h2t = defaultdict(int)
    for ww, a in c.items():
        h1t[ww + (8,)] += a
        h2t[tuple(8 if x == 7 else x for x in ww) + (7,)] += a
    f9_build = defaultdict(int)
    g9_build = defaultdict(int)
    for ww, a in h1t.items():
        f9_build[ww] += a
        g9_build[ww] += a
    for ww, a in h2t.items():
        f9_build[ww] += a       # alpha = 1
        g9_build[ww] += 2 * a   # beta = 2
    f9_build = {k: v for k, v in f9_build.items() if v}
    g9_build = {k: v for k, v in g9_build.items() if v}
    assert f9 == f9_build and g9 == g9_build
    assert len(f9) == 2880 and len(g9) == 2880
    assert all(len(ww) == 9 and sorted(ww) == list(range(9)) for ww in f9)
    assert all(len(ww) == 9 and sorted(ww) == list(range(9)) for ww in g9)
    print('PASS degree-9 pair: f9_Q_a1_b2.tsv and g9_Q_a1_b2.tsv equal h1+h2 and h1+2h2 term-by-term')
    mats9 = [E[i] for i in A_idx] + [E[8], E[4]]
    fval = eval_poly(f9, mats9)
    gval = eval_poly(g9, mats9)
    assert np.array_equal(fval, E[4] - E[8])
    assert np.array_equal(gval, E[4] - 2 * E[8])
    print('PASS degree-9 witness: f(A)=E22-E33 and g(A)=E22-2E33; hence g-lambda f=(1-lambda)E22-(2-lambda)E33 is nonzero for every lambda (even in every characteristic)')

    # ---- sanity: c is scalar on deterministic spillover tuples (not used as proof) ----
    # Deterministic pseudo-random-looking integer tuples only as a regression check.
    rng = np.random.default_rng(314159)
    for _ in range(20):
        mats = [rng.integers(-2, 3, size=(3, 3), dtype=np.int64) for _ in range(8)]
        M = eval_poly(c, mats)
        assert np.array_equal(M, M[0, 0] * I3)
    print('PASS regression: c scalar on 20 deterministic integer tuples (secondary check only)')

    print('ALL BD-14 M3 CENTRAL POLYNOMIAL CHECKS PASSED')


if __name__ == '__main__':
    main()
