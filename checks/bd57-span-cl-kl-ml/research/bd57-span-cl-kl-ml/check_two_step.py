#!/usr/bin/env python3
"""BD-57 exact check of the two-step construction realizing codimension r=1
in dimension 9 over F_2 (m=2, S=<u1^w2+u2^w1> inside Lambda^2(V)).

This is a compact independent implementation of the construction in
direction d6 (m5).  The general proof that every r is attained over every
field is in results/bd57-span-cl-kl-ml.md; this script records one exact
finite certificate.  Only exact F_2 arithmetic is used.
Run from the repository root:
    python3 research/bd57-span-cl-kl-ml/check_two_step.py
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from bd57_core import make_lie


def main():
    # V has basis u1=0,u2=1,w1=2,w2=3.  In Lambda^2 V use pair order
    # [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)] and quotient by
    # s = (0,3) + (1,2); Z has basis [p01,p02,p03,p13,p23].
    pair_to_z = {
        (0, 1): 4,
        (0, 2): 5,
        (0, 3): 6,
        (1, 2): 6,   # p12 = p03 in the quotient
        (1, 3): 7,
        (2, 3): 8,
    }
    brackets = []
    for (i, j), z in pair_to_z.items():
        brackets.append((i, j, z, 1))
    # all Z-L brackets are zero (Z is central)
    L = make_lie(9, brackets, 2)
    assert L.is_lie()
    inv = L.invariants()
    print("two-step algebra m=2,r=1 over F_2: dim=9, "
          f"dim[L,L]={inv['dim_derived']}, dimZ2={inv['dim_Z2']}, "
          f"dimB2={inv['dim_B2']}, dimK'={inv['dim_Kprime']}, "
          f"dim(B2+K')={inv['dim_B2_plus_Kprime']}, "
          f"codim={inv['codim_B2_plus_Kprime_in_Z2']}")
    assert inv['dim_Z2'] == 31
    assert inv['dim_B2'] == 14
    assert inv['dim_Kprime'] == 30
    assert inv['dim_B2_plus_Kprime'] == 30
    assert inv['codim_B2_plus_Kprime_in_Z2'] == 1
    assert inv['B2_subset_Kprime']
    assert inv['dim_M'] == 81 - inv['dim_derived']
    assert inv['dim_Cplus'] == 45 + inv['dim_B2']
    assert inv['dim_spanK'] == 45 + inv['dim_Kprime']
    assert not inv['zpd'] and not inv['centrally_closed']
    print("=== BD-57 TWO-STEP CODIMENSION CHECK PASSED ===")


if __name__ == '__main__':
    main()
