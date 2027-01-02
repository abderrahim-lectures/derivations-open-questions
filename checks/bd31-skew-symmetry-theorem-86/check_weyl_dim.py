#!/usr/bin/env python3
"""Exact characteristic-0 dimension of Hom_{sl_m}(Q^{tensor n}, Q), Q=M_m,
via Weyl's character formula (integer Laurent-polynomial arithmetic).
For m >= n+1 the values (n+1)! equal the dimensions of the explicit
quasi-polynomial solution spaces (2, 6, 24 for n=1,2,3)."""
import sys
sys.path.insert(0, 'research/bd31-skew-symmetry-theorem-86')
from weyl_hom_dim import hom_dim

def main():
    print("char-0 Hom_{sl_m}(M_m^{tensor n}, M_m) dimensions (exact Weyl character formula):")
    for m in [2,3,4,5]:
        vals=[hom_dim(m,n) for n in [1,2,3]]
        print(f"  m={m}: n=1 -> {vals[0]}, n=2 -> {vals[1]}, n=3 -> {vals[2]}", flush=True)

if __name__=='__main__':
    main()
