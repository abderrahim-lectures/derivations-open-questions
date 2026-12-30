#!/usr/bin/env python3
"""Exhaustive projective degree-3 scan on one or more small algebras."""
from itertools import permutations, product
from collections import Counter, defaultdict
import sys, time
from research.bd72.exact_linear import *
from research.bd72.scan_t2_d3 import coeff_vectors

def scan(al, max_polys=None, verbose=True):
    p=al.p; d=al.dim; nvar=d*d
    polys=coeff_vectors(p,3)
    if max_polys is not None: polys=polys[:max_polys]
    der=al.derivation_space_vectors()
    stats=Counter(); examples=defaultdict(list)
    t0=time.time()
    for idx,co in enumerate(polys):
        V=al.f_derivation_space(co,3)
        gam=al.center_valued_gamma_space(co,3,True)
        std=span_basis(der+gam,p,nvar)
        V_r=span_basis(V,p,nvar)
        sum_dim=span_dimension(V+std,p,nvar)
        V_in_std=all(in_span(v,std,p,nvar) for v in V)
        std_in_V=all(in_span(v,V_r,p,nvar) for v in std)
        eq=(len(V)==len(std) and V_in_std and std_in_V)
        key=(len(V),len(std),sum_dim,len(der),len(gam),V_in_std,std_in_V,eq)
        stats[key]+=1
        if len(examples[key])<3: examples[key].append(format_f(co,p))
        if verbose and (idx+1)%20==0:
            print(f"  ... {idx+1}/{len(polys)} elapsed {time.time()-t0:.1f}s", file=sys.stderr)
    print(f"=== {al.name}, dim={d}, Der={len(der)}, center={len(al.center_basis())}, projective polys={len(polys)} ({time.time()-t0:.1f}s) ===")
    for key,cnt in sorted(stats.items()):
        print(f"  count={cnt:4d} dimV={key[0]:2d} dimStd={key[1]:2d} dimSum={key[2]:2d} Der={key[3]} gam={key[4]} V⊆Std={key[5]} Std⊆V={key[6]} equal={key[7]}")
        for ex in examples[key]:
            print("       e.g.", ex)
    return stats, examples

if __name__=='__main__':
    from research.bd72.algebras import upper_triangular, block_upper, chain, v3, star3_min, fork4_min, two_chain_plus_top, diamond4
    which=sys.argv[1] if len(sys.argv)>1 else 'T3'
    p=int(sys.argv[2]) if len(sys.argv)>2 else 2
    if which=='T3': al=upper_triangular(3,p)
    elif which=='B2': al=block_upper(2,p)
    elif which=='B3': al=block_upper(3,p)
    elif which=='V3': al=v3(p)
    elif which=='star4': al=star3_min(p)
    elif which=='fork4': al=fork4_min(p)
    elif which=='V-above': al=two_chain_plus_top(p)
    elif which=='diamond4': al=diamond4(p)
    elif which=='chain4': al=chain(4,p)
    else: raise SystemExit('unknown')
    scan(al)
