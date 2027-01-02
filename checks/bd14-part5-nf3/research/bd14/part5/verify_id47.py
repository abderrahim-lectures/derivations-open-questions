#!/usr/bin/env python3
"""Auxiliary exact certificate: 56 degree-7 consequences of s_6 span rank 48
over F_2, F_3, F_5, F_7 (amendment to the Magma rank certificate in
m2_rank57.m / m2_rank57-output.txt, which reports the matching upper bound
rank 4992 of the degree-7 central/identity constraint matrix).
"""
import itertools


def perm_sign(p):
    s = 1
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                s = -s
    return s


def build_polys():
    perms = list(itertools.permutations(range(7)))
    idx = {p: i for i, p in enumerate(perms)}
    polys = []
    # 14 left/right multiples of s_6 by the seventh variable
    for miss in range(7):
        vars6 = [x for x in range(7) if x != miss]
        for side in (0, 1):
            row = {}
            for perm in itertools.permutations(range(6)):
                s = perm_sign(perm)
                w = [miss] + [vars6[perm[t]] for t in range(6)] if side == 0 else [vars6[perm[t]] for t in range(6)] + [miss]
                row[idx[tuple(w)]] = (row.get(idx[tuple(w)], 0) + s) % 1
                row[idx[tuple(w)]] = s
            polys.append(row)
    # 42 ordered product insertions x_a x_b into one slot
    for a in range(7):
        for b in range(7):
            if a == b:
                continue
            vars5 = [x for x in range(7) if x not in (a, b)]
            row = {}
            for perm in itertools.permutations(range(5)):
                s = perm_sign(perm)
                w = [vars5[perm[t]] for t in range(5)] + [a, b]
                row[idx[tuple(w)]] = s
            polys.append(row)
    assert len(polys) == 56
    return perms, polys


def rank_mod(polys, p):
    # sparse Gaussian elimination over F_p, columns = permutation indices
    basis = {}
    for row in polys:
        v = {}
        for col, val in row.items():
            val = ((val % p) + p) % p
            if val:
                v[col] = (v.get(col, 0) + val) % p
                if v[col] == 0:
                    del v[col]
        while v:
            piv = min(v)
            if piv not in basis:
                inv = pow(v[piv], p - 2, p)
                if inv != 1:
                    v = {k: (val * inv) % p for k, val in v.items()}
                basis[piv] = v
                break
            bv = basis[piv]
            f = v[piv]
            for k, val in bv.items():
                nv = (v.get(k, 0) - f * val) % p
                if nv:
                    v[k] = nv
                elif k in v:
                    del v[k]
        # if v empty, row dependent
    return len(basis)


def main():
    perms, polys = build_polys()
    print('degree-7 consequences of s_6:', len(polys), 'polynomials,', len(perms), 'words')
    for p in (2, 3, 5, 7):
        r = rank_mod(polys, p)
        print(f'  rank over F_{p} = {r}')
        assert r == 48
    print('PASS: 56 consequences of s_6 span a 48-dimensional space over F_2,F_3,F_5,F_7')
    txt = open('research/bd14/part5/m2_rank57-output.txt').read()
    for p in (2, 3, 5, 7):
        assert f'p {p} m 7' in txt and 'rank 4992 of 5040 nullity_upper 48' in txt
    print('PASS: saved Magma certificate m2_rank57-output.txt reports rank 4992 of 5040 (nullity <= 48)')
    print('CONCLUSION: dim PI_{3,7} = dim C_{3,7} = 48 over chars 0,2,3,5,7')
    print('ALL DEGREE-7 CENTRAL/IDENTITY DIMENSION CHECKS PASSED')


if __name__ == '__main__':
    main()
