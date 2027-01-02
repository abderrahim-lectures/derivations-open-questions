#!/usr/bin/env python3
"""BD-57 exact audit of all 23 GL_4(F_2)-orbits of 4-dimensional Lie algebras.

The orbit representatives come from results/bd34-f2-dim4-census.json
(BD-34 exhaustive census, SHA-256 checked below).  This script decodes each
orbit representative, verifies it is a Lie algebra over F_2, recomputes all
BD-57 invariants exactly, and compares with the BD-34 census fields.
Run from the repository root:
    python3 research/bd57-span-cl-kl-ml/check_f2_dim4_census.py
"""
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)

from bd57_core import Field, LieAlgebra, nullspace, rank_matrix

EXPECTED_SHA = '7493bffead1a81e4374edbb84a7fe1e2f8aadcafea0ce2c9132d5100531fc9aa'
PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]


def decode_f2_table(code):
    F = Field(2)
    n = 4
    br = [[[F.zero()] * n for _ in range(n)] for __ in range(n)]
    for idx, (i, j) in enumerate(PAIRS):
        v = (code >> (4 * idx)) & 15
        for k in range(4):
            if (v >> k) & 1:
                br[i][j][k] = F.one()
                br[j][i][k] = F.sub(F.zero(), F.one())
    return LieAlgebra(F, n, br)


def center_dim(L):
    """Dimension of the center: {x : [x,e_j]=0 for all j}."""
    F = L.F
    n = L.n
    rows = []
    for j in range(n):
        for k in range(n):
            row = [F.zero()] * n
            for i in range(n):
                row[i] = L.br[i][j][k]
            rows.append(row)
    return len(nullspace(F, rows, n))


def pattern(inv):
    Z, B, K = inv['dim_Z2'], inv['dim_B2'], inv['dim_Kprime']
    if B == 0:
        return 'B=0' + ('<K\'=Z' if K == Z else '<K\'<Z')
    if K == 0:
        return 'K\'=0<B' + ('=Z' if B == Z else '<Z')
    if B == Z and K == Z:
        return 'B=K\'=Z'
    if B == Z and K < Z:
        return 'K\'<B=Z'
    if K == Z and B < Z:
        return 'B<K\'=Z'
    if B == K and B < Z:
        return "B=K'<Z"
    if B < K and K < Z:
        return "B<K'<Z"
    if K < B and B < Z:
        return "K'<B<Z"
    return 'incomparable'


def main():
    csv = os.path.join(ROOT, 'results', 'bd34-f2-dim4-census.json')
    raw = open(csv, 'rb').read()
    sha = hashlib.sha256(raw).hexdigest()
    assert sha == EXPECTED_SHA, sha
    data = json.loads(raw)
    assert data['field'] == 2 and data['dimension'] == 4
    assert data['alternating_tables'] == 1 << 24
    assert data['jacobi_survivors'] == 34336
    assert data['sum_orbit_sizes'] == 34336
    assert data['gl4_order'] == 20160
    classes = data['classes']
    assert len(classes) == data['isomorphism_classes'] == 23
    assert len({c['orbit_rep_code'] for c in classes}) == 23
    assert sum(c['orbit_size'] for c in classes) == 34336

    print("=== BD-57 F_2 4-dimensional census audit ===")
    print(f"census SHA-256: {sha}")
    print(f"23 GL_4(F_2)-orbits, orbit sizes sum to 34336 = number of Jacobi tables")
    header = ("code   names         M  K  C C+  Z  B K' int sum H2 delta "
              "zpd cc B<=K' K'<=B pattern")
    print(header)
    zpd_count = cc_count = both_count = delta_positive = 0
    for c in sorted(classes, key=lambda x: x['orbit_rep_code']):
        code = c['orbit_rep_code']
        L = decode_f2_table(code)
        assert L.is_lie(), code
        inv = L.invariants()
        # cross-check BD-34 census fields
        assert c['dim_M_prime'] == inv['dim_Z2'], code
        assert c['dim_span_K_prime'] == inv['dim_Kprime'], code
        assert c['zpd'] == inv['zpd'], code
        assert c['dim_derived'] == inv['dim_derived'], code
        assert c['dim_center'] == center_dim(L), code
        # BD-57 identities
        assert inv['dim_Sym2'] == 10
        assert inv['dim_M'] == 16 - inv['dim_derived']
        assert inv['dim_spanK'] == 10 + inv['dim_Kprime']
        assert inv['dim_Cplus'] == 10 + inv['dim_B2']
        assert inv['dim_M'] == 10 + inv['dim_Z2']
        assert inv['dim_H2'] == inv['dim_Z2'] - inv['dim_B2']
        assert inv['dim_Cplus_plus_spanK'] == 10 + inv['dim_B2_plus_Kprime']
        assert inv['codim_B2_plus_Kprime_in_Z2'] <= min(
            inv['dim_H2'], inv['dim_M_minus_spanK'])
        names = ','.join(c['names']) if c['names'] else '-'
        print(f"{code:6d} {names:13s} "
              f"{inv['dim_M']:2d} {inv['dim_spanK']:2d} {inv['dim_C']:2d} "
              f"{inv['dim_Cplus']:2d} {inv['dim_Z2']:2d} {inv['dim_B2']:2d} "
              f"{inv['dim_Kprime']:2d} {inv['dim_B2_intersect_Kprime']:2d} "
              f"{inv['dim_B2_plus_Kprime']:2d} {inv['dim_H2']:2d} "
              f"{inv['codim_B2_plus_Kprime_in_Z2']:2d} "
              f"{int(inv['zpd']):2d} {int(inv['centrally_closed']):2d} "
              f"{int(inv['B2_subset_Kprime']):2d} {int(inv['Kprime_subset_B2']):2d} "
              f"{pattern(inv)}")
        zpd_count += int(inv['zpd'])
        cc_count += int(inv['centrally_closed'])
        both_count += int(inv['zpd'] and inv['centrally_closed'])
        delta_positive += int(inv['codim_B2_plus_Kprime_in_Z2'] > 0)
        # In dimension 4 over F_2 all realized cases have K' subset B or
        # B subset K'; no incomparable pair occurs, and delta is always zero.
        assert (inv['B2_subset_Kprime'] or inv['Kprime_subset_B2'])
        assert inv['codim_B2_plus_Kprime_in_Z2'] == 0
        if inv['zpd']:
            assert inv['dim_Kprime'] == inv['dim_Z2']
        else:
            # all three non-zpd classes are centrally closed in dimension 4
            assert inv['centrally_closed']
            assert inv['dim_B2'] == inv['dim_Z2']
            assert inv['dim_Kprime'] < inv['dim_B2']
            assert inv['dim_C'] == 10 and inv['dim_Cplus'] == 13
    assert zpd_count == 20 and cc_count == 9 and both_count == 6
    assert delta_positive == 0
    print(f"summary: zpd={zpd_count}, centrally_closed={cc_count}, "
          f"both={both_count}, delta>0 classes={delta_positive}")
    print("all 23 orbits are Lie algebras; census fields match; all delta=0; "
          "non-zpd classes are exactly the 3 centrally closed K'<B=Z classes.")
    print("=== ALL BD-57 F2 DIM-4 CENSUS CHECKS PASSED ===")


if __name__ == '__main__':
    main()
