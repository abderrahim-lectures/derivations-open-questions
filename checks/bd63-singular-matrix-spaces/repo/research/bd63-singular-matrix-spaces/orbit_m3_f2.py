#!/usr/bin/env python3
"""Orbit decomposition and representative checks for maximal singular subspaces of M_3(F_2).

Reads f2_max_spaces.txt produced by enum_m3_f2.cpp. Exact F_2 and F_4 arithmetic.
"""
from collections import deque, defaultdict, Counter
from itertools import product
import os

HERE = os.path.dirname(os.path.abspath(__file__))

def mat_mul3_bits(A, B):
    C = [0, 0, 0]
    for i in range(3):
        val = 0
        for k in range(3):
            if (A[i] >> k) & 1:
                val ^= B[k]
        C[i] = val
    return C

def key_from_vecs(vecs):
    rows = list(vecs)
    r = 0
    for c in range(9):
        p = None
        for i in range(r, len(rows)):
            if (rows[i] >> c) & 1:
                p = i
                break
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        for i in range(len(rows)):
            if i != r and ((rows[i] >> c) & 1):
                rows[i] ^= rows[r]
        r += 1
        if r == len(rows):
            break
    rows = rows[:r]
    rows.sort(key=lambda x: (x & -x).bit_length())
    key = 0
    sh = 0
    for row in rows:
        key |= row << sh
        sh += 9
    return key

def decode_key(key):
    rows = []
    x = key
    while x:
        rows.append(x & 511)
        x >>= 9
    return rows

def parse_mat(v):
    return [(v >> (3 * i)) & 7 for i in range(3)]

def pack_mat(rows):
    return rows[0] | (rows[1] << 3) | (rows[2] << 6)

def transform_vec(v, P, Q):
    A = parse_mat(v)
    return pack_mat(mat_mul3_bits(mat_mul3_bits(P, A), Q))

# GL_3(F_2)
GL = []
PERMS = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]
for rows in product(range(8), repeat=3):
    A = [[(rows[i] >> j) & 1 for j in range(3)] for i in range(3)]
    det = 0
    for perm in PERMS:
        prod = 1
        for i in range(3):
            prod &= A[i][perm[i]]
        det ^= prod
    if det:
        GL.append(rows)
assert len(GL) == 168
I = (1, 2, 4)

def closure(gens):
    seen = {I}
    dq = deque([I])
    while dq:
        x = dq.popleft()
        for g in gens:
            y = tuple(mat_mul3_bits(list(x), list(g)))
            if y not in seen:
                seen.add(y)
                dq.append(y)
    return seen

# Two fixed generators of GL_3(F_2) (checked by closure size 168).
gens = [(5, 1, 6), (5, 3, 7)]
assert len(closure(gens)) == 168

def main():
    path = os.path.join(HERE, 'f2_max_spaces.txt')
    keys = []
    geo = {}
    for line in open(path):
        kh, g = line.split()
        k = int(kh, 16)
        keys.append(k)
        geo[k] = int(g)
    assert len(keys) == 1848 and len(set(keys)) == 1848
    assert sum(geo.values()) == 231
    key_set = set(keys)

    def apply_subspace(key, P, Q):
        return key_from_vecs([transform_vec(v, P, Q) for v in decode_key(key)])

    gens_pairs = []
    for g in gens:
        gens_pairs.append((g, list(I)))
        gens_pairs.append((list(I), g))

    visited = set()
    orbits = []
    for k in keys:
        if k in visited:
            continue
        orb = []
        dq = deque([k])
        visited.add(k)
        while dq:
            x = dq.popleft()
            orb.append(x)
            for P, Q in gens_pairs:
                y = apply_subspace(x, P, Q)
                assert y in key_set, "orbit left maximal singular set"
                if y not in visited:
                    visited.add(y)
                    dq.append(y)
        orbits.append(orb)

    sig = defaultdict(int)
    for orb in orbits:
        dim = len(decode_key(orb[0]))
        g = geo[orb[0]]
        sig[(dim, g)] += 1
    expected_sizes = Counter({7: 2, 168: 1, 1176: 1, 441: 1, 49: 1})
    assert Counter(len(o) for o in orbits) == expected_sizes
    assert sum(len(o) for o in orbits) == 1848
    assert sig == {(3, 1): 1, (4, 0): 1, (5, 0): 1, (5, 1): 1, (6, 1): 2}
    print("F_2 maximal singular subspaces: 1848 total, 6 left-right orbits")
    print("orbit signatures (dimension, geometric flag): count:")
    for s in sorted(sig):
        print(f"  {s}: {sig[s]}")
    print("orbit sizes:", dict(sorted(expected_sizes.items())))

    # Explicit representatives, keyed by (dim, geometric flag)
    reps = []
    for orb in orbits:
        rep = min(orb)
        reps.append((len(decode_key(rep)), geo[rep], len(orb), rep))
    reps.sort()
    print("orbit representatives (rows are 3-bit binary matrices):")
    for d, g, sz, rep in reps:
        rows = decode_key(rep)
        print(f"  dim={d} geo={g} size={sz} key={rep:x}")
        for v in rows:
            M = [[(v >> (3 * i + j)) & 1 for j in range(3)] for i in range(3)]
            print("    " + "/".join("".join(str(x) for x in row) for row in M))

    # F_4 arithmetic: elements 0,1,w,w+1 with w^2=w+1; integer 2 is w, 3 is w+1.
    def add4(a, b):
        return a ^ b
    def mul4(a, b):
        a0, a1 = a & 1, (a >> 1) & 1
        b0, b1 = b & 1, (b >> 1) & 1
        c0 = (a0 * b0) & 1
        c1 = (a0 * b1 + a1 * b0) & 1
        c2 = (a1 * b1) & 1
        return (c0 ^ c2) | ((c1 ^ c2) << 1)
    def inv4(a):
        for b in (1, 2, 3):
            if mul4(a, b) == 1:
                return b
        return 0
    def det3_4(M):
        A = [row[:] for row in M]
        det = 1
        for c in range(3):
            piv = None
            for i in range(c, 3):
                if A[i][c]:
                    piv = i
                    break
            if piv is None:
                return 0
            if piv != c:
                A[c], A[piv] = A[piv], A[c]
            det = mul4(det, A[c][c])
            iv = inv4(A[c][c])
            for i in range(c + 1, 3):
                if A[i][c]:
                    fac = mul4(A[i][c], iv)
                    for j in range(c, 3):
                        A[i][j] = add4(A[i][j], mul4(fac, A[c][j]))
        return det

    def reconstruct(rep):
        B = []
        for v in decode_key(rep):
            B.append([[(v >> (3 * i + j)) & 1 for j in range(3)] for i in range(3)])
        return B

    def eval_F4(B, coeffs):
        M = [[0] * 3 for _ in range(3)]
        for c, Bm in zip(coeffs, B):
            if c:
                for i in range(3):
                    for j in range(3):
                        if Bm[i][j]:
                            M[i][j] = add4(M[i][j], c)
        return M

    # Non-geometric orbit representatives: all F_2 points singular, F_4 witness nonzero.
    non_geo_witness = {
        (4, 0): [0, 0, 1, 2],
        (5, 0): [0, 0, 1, 2, 0],
    }
    for d, g, sz, rep in reps:
        if g == 1:
            continue
        B = reconstruct(rep)
        for coeffs in product(range(2), repeat=d):
            assert det3_4(eval_F4(B, coeffs)) == 0
        coeffs = non_geo_witness[(d, 0)]
        M = eval_F4(B, coeffs)
        assert det3_4(M) != 0
        # For safety, also confirm boxed non-geometricity over F_4 exhaustively in the
        # two cases by exhibiting the single nonzero determinant above.
        print(f"non-geometric orbit dim={d}: all {2**d} F_2 points singular; "
              f"F_4 witness coeffs {coeffs} has det {det3_4(M)} != 0")

    # The exceptional J_3(F_2) of de Seguins Pazzis lies in the dim-5 non-geometric orbit.
    def pack(entries):
        M = [[0] * 3 for _ in range(3)]
        for (i, j), val in entries.items():
            M[i][j] = val % 2
        return pack_mat([M[0][0] | (M[0][1] << 1) | (M[0][2] << 2),
                         M[1][0] | (M[1][1] << 1) | (M[1][2] << 2),
                         M[2][0] | (M[2][1] << 1) | (M[2][2] << 2)])
    basisJ = [pack({(0, 0): 1, (2, 2): 1}), pack({(1, 1): 1, (2, 2): 1}),
              pack({(1, 0): 1}), pack({(2, 0): 1}), pack({(2, 1): 1})]
    kJ = key_from_vecs(basisJ)
    assert kJ in key_set and geo[kJ] == 0 and len(decode_key(kJ)) == 5
    print("J_3(F_2) belongs to the dim-5 non-geometric orbit")
    print("ALL M_3(F_2) CENSUS AND ORBIT CHECKS PASSED")

if __name__ == '__main__':
    main()
