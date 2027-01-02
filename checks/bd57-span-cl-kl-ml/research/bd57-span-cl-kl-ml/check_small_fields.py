#!/usr/bin/env python3
"""BD-57 exact enumeration of all labeled Lie algebra tables of dimensions
1, 2, 3 over F_2 and F_3.

Every alternating structure-constant table is tested for the Jacobi identity;
for every Lie table the exact BD-57 invariants are computed.  For dimension 3
the fields F_2 and F_3 have at most n+1 = 4 elements and so the grid spanning
lemma uses the whole field; the check is exhaustive over all labeled tables.
Run from the repository root:
    python3 research/bd57-span-cl-kl-ml/check_small_fields.py
"""
import itertools
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from bd57_core import Field, LieAlgebra

PAIRS3 = [(0, 1), (0, 2), (1, 2)]


def all_tables(p, n):
    """Yield Lie algebras for all alternating tables on F_p^n."""
    F = Field(p)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    ncoord = len(pairs) * n
    total = 0
    lies = 0
    for code in itertools.product(range(p), repeat=ncoord):
        total += 1
        br = [[[F.zero()] * n for _ in range(n)] for __ in range(n)]
        idx = 0
        for (i, j) in pairs:
            for k in range(n):
                v = code[idx]
                idx += 1
                if v:
                    br[i][j][k] = v
                    br[j][i][k] = (-v) % p
        # Jacobi on basis triples (only n choose 3 distinct triples; repeats trivial)
        ok = True
        for i in range(n):
            for j in range(i + 1, n):
                for l in range(j + 1, n):
                    for k in range(n):
                        s = 0
                        for (a, b, c) in ((i, j, l), (j, l, i), (l, i, j)):
                            for t in range(n):
                                v = br[a][b][t]
                                if v:
                                    s = (s + v * br[t][c][k]) % p
                        if s % p:
                            ok = False
                            break
                    if not ok:
                        break
                if not ok:
                    break
            if not ok:
                break
        if ok:
            lies += 1
            yield LieAlgebra(F, n, br)
    yield ('total', total, lies)


def main():
    print("=== BD-57 exhaustive labeled-table checks in dimension <= 3 ===")
    for p in (2, 3):
        for n in (1, 2, 3):
            pats = {}
            lies = 0
            total = None
            zpd_count = 0
            delta_pos = 0
            for obj in all_tables(p, n):
                if isinstance(obj, tuple):
                    total, lies_reported = obj[1], obj[2]
                    assert lies_reported == lies
                    continue
                L = obj
                assert L.is_lie()
                lies += 1
                inv = L.invariants()
                assert inv['dim_Sym2'] == n * (n + 1) // 2
                assert inv['dim_M'] == n * n - inv['dim_derived']
                assert inv['dim_Z2'] == n * (n - 1) // 2 - inv['dim_derived']
                assert inv['dim_spanK'] == inv['dim_Sym2'] + inv['dim_Kprime']
                assert inv['dim_Cplus'] == inv['dim_Sym2'] + inv['dim_B2']
                assert inv['dim_M'] == inv['dim_Sym2'] + inv['dim_Z2']
                assert inv['dim_H2'] == inv['dim_Z2'] - inv['dim_B2']
                assert inv['dim_Cplus_plus_spanK'] == inv['dim_Sym2'] + inv['dim_B2_plus_Kprime']
                # Theorem: every Lie algebra of dimension <= 3 is zpd.
                assert inv['zpd']
                assert inv['dim_Kprime'] == inv['dim_Z2']
                assert inv['dim_B2'] <= inv['dim_Kprime']
                assert inv['codim_B2_plus_Kprime_in_Z2'] == 0
                zpd_count += int(inv['zpd'])
                delta_pos += int(inv['codim_B2_plus_Kprime_in_Z2'] > 0)
                key = (inv['dim_Z2'], inv['dim_B2'], inv['dim_Kprime'],
                       inv['dim_B2_intersect_Kprime'], inv['dim_H2'],
                       int(inv['zpd']), int(inv['centrally_closed']))
                pats[key] = pats.get(key, 0) + 1
            assert total is not None and lies == zpd_count and delta_pos == 0
            print(f"F_{p}, dim {n}: total tables={total}, Lie tables={lies}, "
                  f"zpd={zpd_count}, delta>0={delta_pos}")
            for key in sorted(pats):
                Z, B, K, inter, H2, zpd, cc = key
                print(f"    (Z={Z}, B={B}, K'={K}, B cap K'={inter}, H2={H2}, "
                      f"zpd={zpd}, cc={cc}): {pats[key]} tables")
    print("All labeled Lie tables of dimension <= 3 over F_2 and F_3 are zpd "
          "(B_2 subset K' = Z_2) and have delta=0.")
    print("=== ALL BD-57 SMALL-FIELD CHECKS PASSED ===")


if __name__ == '__main__':
    main()
