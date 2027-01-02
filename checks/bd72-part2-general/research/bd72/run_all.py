#!/usr/bin/env python3
"""BD-72 exact reproduction suite.

All computations use exact integer arithmetic modulo a prime or SymPy exact
rational algebra in the companion symbolic_equations.py.  No floating point and
no randomized choices are used.
"""
from __future__ import annotations
from itertools import permutations, product
from collections import Counter
import sys, time

from research.bd72.exact_linear import *
from research.bd72.algebras import (
    upper_triangular, block_upper, chain, v3, star3_min, fork4_min,
    two_chain_plus_top, diamond4,
)
from research.bd72.scan_t2_d3 import coeff_vectors
from research.bd72.selected_polys import selected_all, check_direct_all_elements, deg2_lie
from research.bd72.degree4_selected import polys4

PERMS3 = list(permutations(range(3)))
ORDER3 = [(0,1,2),(0,2,1),(1,0,2),(1,2,0),(2,0,1),(2,1,0)]

def flatten_apply(al, D, x):
    p,d = al.p, al.dim
    out=[0]*d
    for i,xi in enumerate(x):
        if xi:
            for j in range(d): out[j]=(out[j]+xi*D[i*d+j])%p
    return tuple(out)

def poly_eval(al, coeffs, degree, xs):
    p,d=al.p,al.dim
    acc=[0]*d
    for sig,c in coeffs.items():
        c%=p
        if not c: continue
        cur=xs[sig[0]]
        for pos in range(1,degree):
            cur=al.mul(cur,xs[sig[pos]])
        for k in range(d): acc[k]=(acc[k]+c*cur[k])%p
    return tuple(acc)

def check_f_derivation_tuples(al, D, coeffs, degree, tuples):
    p,d=al.p,al.dim
    for xs in tuples:
        lhs=flatten_apply(al,D,poly_eval(al,coeffs,degree,xs))
        rhs=[0]*d
        for pos in range(degree):
            args=list(xs); old=args[pos]; args[pos]=flatten_apply(al,D,old)
            term=poly_eval(al,coeffs,degree,tuple(args)); args[pos]=old
            for k in range(d): rhs[k]=(rhs[k]+term[k])%p
        if lhs!=tuple(rhs):
            return False,xs,lhs,tuple(rhs)
    return True,None,None,None

def all_elements(al):
    return list(product(range(al.p),repeat=al.dim))

def section(title):
    print("\n"+"="*78)
    print(title)
    print("="*78)

def run_uniform_witness():
    section("1. Uniform T_2(R) degree-3 counterexample f=x3[x1,x2]")
    # coefficient order 123,132,213,231,312,321
    # c312=1, c321=-1
    for p in (2,3,5,7):
        al=upper_triangular(2,p)
        co={ORDER3[i]:v%p for i,v in enumerate([0,0,0,0,1,-1])}
        Dflat=[]
        # D(E11)=-E11-2E22, D(E12)=0, D(E22)=E22
        Dflat += [(-1)%p,0,(-2)%p, 0,0,0, 0,0,1%p]
        tuples = all_elements(al) if p in (2,3) else al.basis()
        ok,tuple_bad,lhs,rhs=check_f_derivation_tuples(al,Dflat,co,3,
            list(product(tuples,repeat=3)) if p in (2,3) else list(product(al.basis(),repeat=3)))
        der=al.derivation_space_vectors()
        allg=al.center_valued_gamma_space(co,3,False)
        allstd=span_basis(der+allg,p,al.dim*al.dim)
        in_allstd=in_span(Dflat,allstd,p,al.dim*al.dim)
        print(f"F_{p}: tuples_checked={len(tuples)**3} ok={ok} dimDer={len(der)} dim_all_central_gamma={len(allg)} D_in_Der+allGamma={in_allstd}")
        assert ok and not in_allstd

def run_t2_degree2():
    section("2. T_2(K): degree-2 Lie polynomial [x1,x2]")
    for p in (2,3,5,7):
        al=upper_triangular(2,p); co={(0,1):1,(1,0):(-1)%p}
        V=al.f_derivation_space(co,2)
        std,dd,gd,inter=standard_space(al,co,2,True)
        V_in=all(in_span(v,std,p,9) for v in V)
        std_in=all(in_span(v,span_basis(V,p,9),p,9) for v in std)
        print(f"F_{p}: dimV={len(V)} dimStd={len(std)} dimDer={dd} dimGamma_f={gd} dimSum={span_dimension(V+std,p,9)} V⊆Std={V_in} Std⊆V={std_in}")
        assert len(V)==len(std)==4 and V_in and std_in

def run_t2_degree3():
    section("3. T_2(F_p): exhaustive projective nonzero degree-3 f with alpha=0")
    for p in (2,3,5,7):
        if p==7:
            # keep the full sweep: 2801 projective forms
            pass
        al=upper_triangular(2,p); der=al.derivation_space_vectors()
        polys=coeff_vectors(p,3); stats=Counter()
        for co in polys:
            V=al.f_derivation_space(co,3)
            gam=al.center_valued_gamma_space(co,3,True)
            std=span_basis(der+gam,p,9)
            Vr=span_basis(V,p,9)
            V_in=all(in_span(v,std,p,9) for v in V)
            std_in=all(in_span(v,Vr,p,9) for v in std)
            sumdim=span_dimension(V+std,p,9)
            eq=(len(V)==len(std) and V_in and std_in)
            stats[(len(V),len(std),sumdim,len(gam),V_in,std_in,eq)]+=1
        print(f"F_{p}: projective nonzero forms={len(polys)}, dimDer={len(der)}, dimGamma_f=2, dimStd=4")
        for key,cnt in sorted(stats.items()):
            dv,ds,su,gg,vin,sin,eq=key
            print(f"  count={cnt:4d} dimV={dv} dimStd={ds} dimSum={su} V⊆Std={vin} Std⊆V={sin} equal={eq}")
    section("3b. T_2(K): the five standard coefficient-space basis polynomials")
    basis_vecs={
      'e1=123-321':[1,0,0,0,0,-1],
      'e2=132-321':[0,1,0,0,0,-1],
      'e3=213-321':[0,0,1,0,0,-1],
      'e4=231-321':[0,0,0,1,0,-1],
      'e5=312-321':[0,0,0,0,1,-1],
    }
    for name,vec in basis_vecs.items():
        row=[]
        for p in (2,3,5):
            co={ORDER3[i]:vec[i]%p for i in range(6)}
            al=upper_triangular(2,p); der=al.derivation_space_vectors(); gam=al.center_valued_gamma_space(co,3,True)
            V=al.f_derivation_space(co,3); std=span_basis(der+gam,p,9)
            vin=all(in_span(v,std,p,9) for v in V); sin=all(in_span(v,span_basis(V,p,9),p,9) for v in std)
            eq=(len(V)==len(std) and vin and sin)
            row.append(f"F{p}[V={len(V)},Std={len(std)},V⊆Std={vin},equal={eq}]")
        print(name+": "+" ".join(row))

def run_gamma_checks():
    section("4. Condition gamma(f(A,...))=0 vs delta+gamma being an f-derivation on T2")
    # Explicit failure of sufficiency at f=[x,y]z over F2 and F3
    for p in (2,3):
        al=upper_triangular(2,p)
        # f=[x,y]z: coefficients 123=1,213=-1
        co={ORDER3[i]:v%p for i,v in enumerate([1,0,-1,0,0,0])}
        # gamma(aE+bM+cF)=a I
        gamma=[0]*9
        # gamma(E)=I: input basis0 col=(1,0,1)
        gamma[0*3+0]=1; gamma[0*3+2]=1
        # gamma(F)=F? choose zero for F, gamma(M)=0 -> gamma(F)=0
        # check gamma(f(A,A,A))=0: f-values in span M and gamma(M)=0
        fvals=al.eval_poly_basis_tuples(co,3)
        f_ok=all(all(x==0 for x in gamma_apply(al,gamma,v)) for v in fvals.values())
        # check delta+gamma f-derivation fails at (E11,E12,E11)
        xs=([1,0,0],[0,1,0],[1,0,0])
        lhs=gamma_apply(al,gamma,poly_eval(al,co,3,xs))
        rhs=[0]*3
        for pos in range(3):
            args=list(xs); old=args[pos]; args[pos]=gamma_apply(al,gamma,old)
            term=poly_eval(al,co,3,tuple(args)); args[pos]=old
            rhs=[(rhs[k]+term[k])%p for k in range(3)]
        fail=lhs!=tuple(rhs)
        print(f"F_{p} explicit sufficiency failure f=[x,y]z, gamma(E11)=I: gamma_fvalues_zero={f_ok}, at (E11,E12,E11) LHS={tuple(lhs)} RHS={tuple(rhs)}, fails={fail}")
        assert f_ok and fail
    # Exhaustive search over T2 degree-3 forms for both directions
    for p in (2,3):
        al=upper_triangular(2,p); polys=coeff_vectors(p,3)
        cnt_suff_fail=0; cnt_gamma_nonvanish=0
        for co in polys:
            V=al.f_derivation_space(co,3); Vr=span_basis(V,p,9)
            der=al.derivation_space_vectors(); gam=al.center_valued_gamma_space(co,3,False)
            fspan=al.f_value_span(co,3)
            gam_on_f=[]
            for g in gam:
                imgs=[]
                for w in fspan:
                    out=[0]*3
                    for i,wi in enumerate(w):
                        if wi:
                            for j in range(3): out[j]=(out[j]+wi*g[i*3+j])%p
                    imgs.extend(out)
                gam_on_f.append(imgs)
            fs=None; fn=None
            for cs in product(range(p), repeat=len(der)+len(gam)):
                dv=[0]*9
                for c,v in zip(cs[:len(der)],der):
                    for j in range(9): dv[j]=(dv[j]+c*v[j])%p
                gim=[0]*len(fspan)*3 if not gam_on_f else [0]*len(gam_on_f[0])
                for c,g,im in zip(cs[len(der):],gam,gam_on_f):
                    for j in range(9): dv[j]=(dv[j]+c*g[j])%p
                    for j in range(len(gim)): gim[j]=(gim[j]+c*im[j])%p
                if not any(dv): continue
                isfd=in_span(dv,Vr,p,9)
                gzero=all(x%p==0 for x in gim)
                if not isfd and gzero: fs=True
                if isfd and not gzero: fn=True
            if fs: cnt_suff_fail+=1
            if fn: cnt_gamma_nonvanish+=1
        print(f"F_{p}: {len(polys)} forms; forms with nonzero admissible gamma but gamma not f-derivation={cnt_suff_fail}; forms with f-derivation delta+gamma having gamma(f(A...))!=0={cnt_gamma_nonvanish}")

def gamma_apply(al, gamma, x):
    p,d=al.p,al.dim
    out=[0]*d
    for i,xi in enumerate(x):
        if xi:
            for j in range(d): out[j]=(out[j]+xi*gamma[i*d+j])%p
    return tuple(out)

def run_poset_family_scans():
    section("5. Exhaustive projective degree-3 scans on T3, block-upper, incidence algebras")
    algebras=[]
    for p in (2,3):
        algebras += [
            (p, upper_triangular(3,p)), (p, block_upper(2,p)), (p, block_upper(3,p)),
            (p, v3(p)), (p, star3_min(p)), (p, fork4_min(p)),
            (p, two_chain_plus_top(p)), (p, diamond4(p)), (p, chain(4,p)),
        ]
    # Degree-2 Lie polynomial on every listed family
    for p,al in algebras:
        co=deg2_lie(p); nvar=al.dim*al.dim
        V=al.f_derivation_space(co,2)
        std,dd,gd,inter=standard_space(al,co,2,True)
        vin=all(in_span(v,std,p,nvar) for v in V)
        sin=all(in_span(v,span_basis(V,p,nvar),p,nvar) for v in std)
        print(f"degree2 {al.name}: dimV={len(V)} dimStd={len(std)} V⊆Std={vin} Std⊆V={sin}")
        assert len(V)==len(std) and vin and sin
    print()
    for p,al in algebras:
        der=al.derivation_space_vectors(); nvar=al.dim*al.dim
        polys=coeff_vectors(p,3); stats=Counter()
        for co in polys:
            V=al.f_derivation_space(co,3)
            gam=al.center_valued_gamma_space(co,3,True)
            std=span_basis(der+gam,p,nvar); Vr=span_basis(V,p,nvar)
            vin=all(in_span(v,std,p,nvar) for v in V)
            sin=all(in_span(v,Vr,p,nvar) for v in std)
            eq=(len(V)==len(std) and vin and sin)
            stats[(len(V),len(std),span_dimension(V+std,p,nvar),vin,sin,eq)]+=1
        print(f"{al.name} dim={al.dim} Der={len(der)} gamma_f={len(al.center_valued_gamma_space(polys[0],3,True))} forms={len(polys)}")
        for key,cnt in sorted(stats.items()):
            dv,ds,su,vin,sin,eq=key
            print(f"  count={cnt:4d} dimV={dv} dimStd={ds} dimSum={su} V⊆Std={vin} Std⊆V={sin} equal={eq}")

def run_degree4():
    section("6. Selected degree-4 alpha=0 polynomials")
    algebras=[upper_triangular(2,p) for p in (2,3)] + [block_upper(2,p) for p in (2,3)] + [star3_min(p) for p in (2,3)] + [upper_triangular(3,p) for p in (2,3)] + [diamond4(p) for p in (2,3)] + [chain(4,p) for p in (2,3)]
    for al in algebras:
        p=al.p; der=al.derivation_space_vectors(); nvar=al.dim*al.dim
        allp=polys4(p)
        names=['d4:[x1,x2][x3,x4]','d4:[[x1,x2],[x3,x4]]','d4:[[[x1,x2],x3],x4]','d4:alternating_s4']
        if al.dim>4:
            names=['d4:[x1,x2][x3,x4]']
        print(f"{al.name} dim={al.dim} Der={len(der)}")
        for name in names:
            co=allp[name]
            vals=al.eval_poly_basis_tuples(co,4)
            nz=sum(1 for v in vals.values() if any(v))
            V=al.f_derivation_space(co,4)
            gam=al.center_valued_gamma_space(co,4,True)
            std=span_basis(der+gam,p,nvar)
            V_in=all(in_span(v,std,p,nvar) for v in V)
            print(f"  {name}: nonzero_basis_values={nz}/{al.dim**4} dimV={len(V)} dimStd={len(std)} dimDer+allGamma={span_dimension(der+al.center_valued_gamma_space(co,4,False),p,nvar)} V⊆Std={V_in}")

def main():
    t0=time.time()
    run_uniform_witness()
    run_t2_degree2()
    run_t2_degree3()
    run_gamma_checks()
    run_poset_family_scans()
    run_degree4()
    print(f"\nALL BD-72 EXACT CHECKS COMPLETED in {time.time()-t0:.1f}s")

if __name__=='__main__':
    main()
