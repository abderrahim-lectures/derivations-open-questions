#!/usr/bin/env python3
"""Exhaustive prime-field cross-check of proof.md's T2 classification."""
import sys
from pathlib import Path
from collections import Counter
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from research.bd72.exact_linear import rref,span_basis,span_dimension,in_span,standard_space
from research.bd72.algebras import upper_triangular
from research.bd72.scan_t2_d3 import coeff_vectors
from check_t2_symbolic import C as Csym, x as xs

ORDER=[(0,1,2),(0,2,1),(1,0,2),(1,2,0),(2,0,1),(2,1,0)]

def numeric_C(v,p):
    sub={xs[i]:int(v[i]) for i in range(5)}
    return [[int(e.subs(sub))%p for e in row] for row in Csym.tolist()]

def classify(v,p):
    c1,c2,c3,c4,c5,c6=v
    P=(c1+c3+c4)%p; Q=(c1+c2+c5)%p; T=(c4+c5+c6)%p
    case='case2' if P==Q==T==0 else ('case3' if P==Q==T else 'case1')
    t={'case2':0,'case3':1,'case1':2}[case]
    sforms=[c1+c2,c1+c3,c2+c5,c3+c4,c1+c2+c3+c4,c1+c2+c3+c5]
    alt=all(z%p==0 for z in sforms)
    r=len(rref(numeric_C(v,p),p,4)[0])
    dimV=7-r if alt else 6-r
    vin=(not alt) and r==t+2
    sin=(not alt) and t==0
    sumdim=7-r+t if alt else 6-r+t
    inter=4-t
    return case,alt,r,t,dimV,vin,sin,sumdim,inter

def run(p):
    al=upper_triangular(2,p); stats=Counter()
    polys=coeff_vectors(p,3)
    for co in polys:
        v=[co[s] for s in ORDER]
        case,alt,r,t,dv,vin,sin,su,inter=classify(v,p)
        V=al.f_derivation_space(co,3)
        std,dd,gd,_=standard_space(al,co,3,True)
        assert len(V)==dv,(p,v,'dimV',len(V),dv)
        assert len(std)==4 and dd==2 and gd==2,(p,v,len(std),dd,gd)
        Vr=span_basis(V,p,9)
        actual_vin=all(in_span(z,std,p,9) for z in V)
        actual_sin=all(in_span(z,Vr,p,9) for z in std)
        actual_su=span_dimension(V+std,p,9)
        actual_inter=len(V)+len(std)-actual_su
        assert actual_vin==vin,(p,v,'vin',actual_vin,vin,case,alt,r,t)
        assert actual_sin==sin,(p,v,'sin',actual_sin,sin,case,alt,r,t)
        assert actual_su==su,(p,v,'sum',actual_su,su)
        assert actual_inter==inter,(p,v,'intersection',actual_inter,inter)
        eq=actual_vin and actual_sin
        # Closed-form characteristic/case assertions from proof.md.
        if alt:
            assert case=='case3' and r==1 and t==1 and dv==6 and not eq and su==7 and inter==3
        elif case=='case2':
            assert t==0 and actual_sin
            if p==2: assert r==1 and dv==5 and not actual_vin and su==5
            else: assert r==2 and dv==4 and actual_vin and eq
        elif case=='case3':
            assert t==1 and not actual_sin
            if p==2: assert r==2 and dv==4 and not actual_vin and su==5
            else: assert r==3 and dv==3 and actual_vin and su==4
        else:
            assert t==2 and r>=3 and not actual_sin and inter==2
            if p==2: assert r==3 and dv==3 and not actual_vin
            else:
                assert r in (3,4) and actual_vin==(r==4)
                assert dv==(2 if r==4 else 3)
        stats[(case,alt,r,t,dv,actual_vin,actual_sin,eq,su,inter)]+=1
    print(f'F_{p}: {len(polys)} projective nonzero forms; direct V_f and Std_f checks PASS')
    for key,n in sorted(stats.items()):
        print(' ',n,key)

if __name__=='__main__':
    for p in (2,3,5,7): run(p)
    print('ALL EXHAUSTIVE PRIME-FIELD T2 CLASSIFICATION CHECKS PASSED')
