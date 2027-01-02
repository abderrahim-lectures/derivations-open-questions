#!/usr/bin/env python3
"""Exact free-Lie expansion test for cyclic-curl identities.
For n=2, p=C_2(f) satisfies Ke-Chebotar's degree-4 identity (structured candidates exist).
For n=3, p=C_3(f) has no degree-5 permutation-sum identity T_c(p)=0 with c supported
on at most one cyclic orbit per last variable (exhaustive over F_7, all choices).
"""
import sys
sys.path.insert(0, 'research/bd31-skew-symmetry-theorem-86')
import numpy as np
from bd31_reduce import nullspace_mod
from expand_Cn import build_star_system, find_structured, canon_cycle

def main():
    p=7
    for n in [2,3]:
        R,perms,keys=build_star_system(n,p,verbose=False)
        ns=nullspace_mod(R,p)
        print(f"n={n}: S_{n+2} coefficients=({len(perms)}), free-Lie slot equations={R.shape[0]}, nullity={len(ns)}", flush=True)
        if n==2:
            c=np.zeros(len(perms),dtype=np.int64)
            idx={t:i for i,t in enumerate(perms)}
            for t,coef in [((0,1,2,3),1),((1,2,3,0),-1),((2,3,0,1),1),((3,0,1,2),-1)]:
                c[idx[t]]=coef%p
            assert not np.any((R@c)%p), "Ke-Chebotar coefficients not in kernel"
            print("  Ke-Chebotar alternating coefficients lie in the kernel: yes", flush=True)
        found=find_structured(R,perms,n,p,limit=0)
        print(f"  structured (at most one cyclic orbit per last variable) identities: {len(found)}", flush=True)
        if n==2: assert len(found)>0
        if n==3: assert len(found)==0

if __name__=='__main__':
    main()
