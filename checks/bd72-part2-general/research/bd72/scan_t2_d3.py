#!/usr/bin/env python3
from itertools import permutations, product
from collections import Counter, defaultdict
from research.bd72.exact_linear import *
from research.bd72.algebras import upper_triangular

def coeff_vectors(p, degree):
    perms = list(permutations(range(degree)))
    # alpha = sum coefficients = 0; free first degree!-1
    k = len(perms)
    out=[]
    for free in product(range(p), repeat=k-1):
        last = (-sum(free)) % p
        vec = list(free)+[last]
        if all(x==0 for x in vec): continue
        # projective canonical: first nonzero = 1
        fn = next(x for x in vec if x)
        if fn != 1: continue
        # ensure first nonzero actually is 1: multiply inverse
        invfn = inv(fn,p)
        vec = [(x*invfn)%p for x in vec]
        if next(x for x in vec if x) != 1: continue
        out.append(dict(zip(perms, vec)))
    return out

def main():
    for p in (2,3):
        al=upper_triangular(2,p)
        polys=coeff_vectors(p,3)
        print(f"=== T2(F_{p}), projective nonzero degree-3 f with alpha=0: {len(polys)} ===")
        der=al.derivation_space_vectors()
        zb=al.center_basis()
        print("dim algebra",al.dim,"dim Der",len(der),"dim center",len(zb))
        stats=Counter()
        examples=defaultdict(list)
        for idx,co in enumerate(polys):
            V=al.f_derivation_space(co,3)
            std,dd,gd,inter=standard_space(al,co,3,True)
            allg=al.center_valued_gamma_space(co,3,False)
            # dimensions
            sumV_dim=span_dimension(V+std,p,al.dim*al.dim)
            V_in_std = all(in_span(v,span_basis(std,p,al.dim*al.dim),p,al.dim*al.dim) for v in V)
            std_in_V = all(in_span(v,span_basis(V,p,al.dim*al.dim),p,al.dim*al.dim) for v in std)
            key=(len(V),len(std),sumV_dim,len(der),dd,gd,inter,len(allg),V_in_std,std_in_V)
            stats[key]+=1
            if len(examples[key])<4:
                examples[key].append(format_f(co,p))
        for key,cnt in sorted(stats.items(), key=lambda kv:(kv[0], kv[1])):
            print("count",cnt,"key(dimV,dimStd,dimSum,derRaw,der,gamma,inter,allGamma,V⊆Std,Std⊆V)=",key)
            for ex in examples[key]:
                print("   e.g.",ex)

if __name__=="__main__":
    main()
