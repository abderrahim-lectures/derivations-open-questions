#!/usr/bin/env python3
"""Exact integer certificate for the degree-4 identity of Ke-Chebotar (2003):
   for p(x,y,z)=[f(x,y),z]+[f(y,z),x]+[f(z,x),y] with f biadditive satisfying (8.25)_2,
   [p(x1,x2,x3),x4]-[p(x2,x3,x4),x1]+[p(x3,x4,x1),x2]-[p(x4,x1,x2),x3]=0.
The identity is expanded formally in the multilinear free Lie algebra on four generators,
using (8.25)_2 to remove all outer commutators of f.  All arithmetic is over Z.
"""
import itertools, sys
sys.path.insert(0, 'research/bd31-skew-symmetry-theorem-86')
from expand_Cn import expand_Tc_of_Cn

def main():
    n = 2
    labels = list(range(4))
    perms = list(itertools.permutations(labels))
    idx = {t: i for i, t in enumerate(perms)}
    cols = {}
    for ti, tau in enumerate(perms):
        exp = expand_Tc_of_Cn(n, tau, 0)
        for key, coef in exp.items():
            coef = int(coef)
            cols.setdefault(key, {})
            cols[key][ti] = cols[key].get(ti, 0) + coef
    import numpy as np
    R = np.zeros((len(cols), len(perms)), dtype=np.int64)
    for ri, (key, d) in enumerate(cols.items()):
        for ti, coef in d.items():
            R[ri, ti] = coef
    c = np.zeros(len(perms), dtype=np.int64)
    for t, coef in [((0,1,2,3),1), ((1,2,3,0),-1), ((2,3,0,1),1), ((3,0,1,2),-1)]:
        c[idx[t]] = coef
    residual = R @ c
    assert int(np.max(np.abs(R))) == 1, "unexpected coefficient size"
    assert not np.any(residual), "degree-4 identity residual is nonzero"
    print(f"Ke-Chebotar degree-4 identity: {R.shape[0]} canonical free-Lie monomials, "
          f"integer coefficients in {{-1,0,1}}, residual 0 (exact over Z)")

if __name__ == '__main__':
    main()
