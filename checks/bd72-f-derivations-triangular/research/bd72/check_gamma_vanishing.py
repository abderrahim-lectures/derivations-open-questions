#!/usr/bin/env python3
from itertools import product
from research.bd72.exact_linear import *
from research.bd72.algebras import upper_triangular, block_upper, chain, diamond4
from research.bd72.scan_t2_d3 import coeff_vectors

def check_one(al, co, deg, max_combos=1000000):
    p,d,nvar=al.p,al.dim,al.dim*al.dim
    V=al.f_derivation_space(co,deg); Vr=span_basis(V,p,nvar)
    der=al.derivation_space_vectors()
    gam=al.center_valued_gamma_space(co,deg,require_vanishing=False)
    fspan=al.f_value_span(co,deg)
    # gamma images on fspan: for each gamma basis map, compute gamma(w) for w in fspan; collect coefficient vector to test nonzero
    gam_on_f=[]
    for g in gam:
        imgs=[]
        for w in fspan:
            out=[0]*d
            # g matrix: var input i, output j; gamma(w)=sum_i w_i g(col i)
            for i,wi in enumerate(w):
                if wi:
                    for j in range(d): out[j]=(out[j]+wi*g[i*d+j])%p
            imgs.extend(out)
        gam_on_f.append(imgs)
    # enumerate coefficients der and gam if p^(len(der)+len(gam)) manageable
    total=len(der)+len(gam)
    if p**total>max_combos:
        return None
    found_suff_fail=None # gamma image 0 but d not f-deriv (should not happen by logic? if gamma vanishes on fvals but RHS nonzero, d fails)
    found_not_necessarily=None # d is f-deriv with gamma image nonzero
    for cs in product(range(p),repeat=total):
        dvec=[0]*nvar
        for c,v in zip(cs[:len(der)],der):
            for j in range(nvar): dvec[j]=(dvec[j]+c*v[j])%p
        gamma_combo=[0]*len(gam_on_f[0]) if gam_on_f else []
        for c,gb,im in zip(cs[len(der):],gam,[] if not gam_on_f else gam_on_f):
            for j in range(nvar): dvec[j]=(dvec[j]+c*gb[j])%p
            for j in range(len(gamma_combo)): gamma_combo[j]=(gamma_combo[j]+c*im[j])%p
        if not any(dvec): continue
        isfd=in_span(dvec,Vr,p,nvar)
        gzero=all(x%p==0 for x in gamma_combo)
        if isfd and not gzero and found_not_necessarily is None:
            found_not_necessarily=(cs,dvec,gamma_combo)
        if isfd and gzero and found_not_necessarily and found_suff_fail: pass
        if not isfd and gzero:
            found_suff_fail=(cs,dvec,gamma_combo)
        if found_not_necessarily and found_suff_fail: break
    return found_suff_fail,found_not_necessarily

def main():
    for p in (2,3):
        al=upper_triangular(2,p)
        polys=coeff_vectors(p,3)
        cnt_suff_fail=0; cnt_nec_fail=0; examples_s=[]; examples_n=[]
        for co in polys:
            res=check_one(al,co,3)
            fs,fn=res
            if fs: cnt_suff_fail+=1; examples_s.append((format_f(co,p),fs[0]))
            if fn: cnt_nec_fail+=1; examples_n.append((format_f(co,p),fn[0]))
        print(f"=== T2 F{p}, projective polys {len(polys)} ===")
        print("f that have gamma vanishing on f(A...) nonzero with delta+gamma NOT f-deriv:",cnt_suff_fail)
        for x in examples_s[:5]: print('  ',x)
        print("f that have an f-derivation delta+gamma with gamma(f(A...))!=0:",cnt_nec_fail)
        for x in examples_n[:5]: print('  ',x)
if __name__=='__main__': main()
