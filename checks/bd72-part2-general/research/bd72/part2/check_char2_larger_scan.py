#!/usr/bin/env python3
"""Exact GF(2) scans on larger triangular algebras absent from Part 1.

For A = T_4(F_2), block-upper [[F_2,F_2^m],[0,F_2]] m=4,5,6, the 5-point
star and fork incidence algebras, all 31 nonzero projective degree-3 forms
with coefficient sum zero over F_2 are checked: every form has
V_f not contained in Std_f.  Bit-packed exact GF(2) row reduction only.
"""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from research.bd72.algebras import upper_triangular, block_upper, incidence_algebra
from research.bd72.part2.gf2_engine import scan_gf2, coeff_vectors_gf2

def star5():
    elems = [0,1,2,3,4]
    rel = {(0,0),(0,1),(0,2),(0,3),(0,4)} | {(i,i) for i in range(1,5)}
    return incidence_algebra(elems, lambda x,y: (x,y) in rel, 2, "Star5(F_2)")

def fork5():
    elems = [0,1,2,3,4]
    rel = {(0,0),(0,1),(0,2),(0,3),(0,4),(1,1),(1,2),(2,2),(3,3),(4,4)}
    return incidence_algebra(elems, lambda x,y: (x,y) in rel, 2, "Fork5(F_2)")

def main():
    polys = coeff_vectors_gf2()
    assert len(polys) == 31
    cases = [
        (upper_triangular(4, 2), "T_4(F_2)"),
        (block_upper(4, 2), "BlockUpper(4,F_2)"),
        (block_upper(5, 2), "BlockUpper(5,F_2)"),
        (block_upper(6, 2), "BlockUpper(6,F_2)"),
        (star5(), "Star5(F_2)"),
        (fork5(), "Fork5(F_2)"),
    ]
    for al, name in cases:
        stats = scan_gf2(al.dim, al.mult, al.unit, name, polys)
        assert all(k[5] is False for k in stats), (name, stats)
        print(f"  {name}: all {len(polys)} forms have V_f not subset Std_f; patterns={len(stats)}")
    print("ALL LARGER CHARACTERISTIC-2 SCANS PASSED")

if __name__ == "__main__":
    main()
