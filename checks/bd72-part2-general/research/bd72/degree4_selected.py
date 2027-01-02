#!/usr/bin/env python3
from itertools import permutations
from research.bd72.exact_linear import *
from research.bd72.algebras import upper_triangular, block_upper, chain, diamond4, fork4_min, star3_min, two_chain_plus_top, v3

# Build degree-4 coefficient dictionaries directly from words represented as tuples of variable indices 0..3
def poly_from_words(words):
    co={}
    for word,c in words.items():
        # word tuple gives permutation of positions? Our evaluator expects sigma such that product x_{sigma[0]}...
        # word values are variable indices 0..3, exactly a permutation for multilinear monomials.
        co[tuple(word)]=co.get(tuple(word),0)+c
    return co

def word_poly(*terms):
    """terms is list of (coeff, tuple_of_indices)."""
    co={}
    for c,w in terms:
        co[tuple(w)]=co.get(tuple(w),0)+c
    return co

def polys4(p):
    def sgn(x): return x%p
    # [x1,x2][x3,x4]
    co_commprod=word_poly((1,(0,1,2,3)),(-1,(1,0,2,3)),(-1,(0,1,3,2)),(1,(1,0,3,2)))
    # [[x1,x2],[x3,x4]]
    co_double=word_poly(
        (1,(0,1,2,3)),(-1,(0,1,3,2)),(-1,(1,0,2,3)),(1,(1,0,3,2)),
        (-1,(2,3,0,1)),(1,(2,3,1,0)),(1,(3,2,0,1)),(-1,(3,2,1,0)))
    # [[[x1,x2],x3],x4] = [x1,x2]x3x4 - x3[x1,x2]x4 - x4[x1,x2]x3 + x4x3[x1,x2]
    co_lie4=word_poly(
        (1,(0,1,2,3)),(-1,(1,0,2,3)),
        (-1,(2,0,1,3)),(1,(2,1,0,3)),
        (-1,(3,0,1,2)),(1,(3,1,0,2)),
        (1,(3,2,0,1)),(-1,(3,2,1,0)))
    # standard alternating polynomial s4 = sum sign(pi) x_pi(1)...x_pi(4)
    from itertools import permutations as perms
    def sg(perm):
        inv=sum(1 for i in range(4) for j in range(i+1,4) if perm[i]>perm[j])
        return -1 if inv%2 else 1
    co_alt={perm:sg(perm) for perm in perms(range(4))}
    # identity product (x1x2-x2x1)(x3x4-x4x3) already commprod
    # Jordan-like product x1x2x3x4 + x4x3x2x1 - 2 x1x2x3x4? choose alpha0: -x1x2x3x4 + x4x3x2x1
    co_j4=word_poly((-1,(0,1,2,3)),(1,(3,2,1,0)))
    out={}
    for name,co in [('d4:[x1,x2][x3,x4]',co_commprod),('d4:[[x1,x2],[x3,x4]]',co_double),('d4:[[[x1,x2],x3],x4]',co_lie4),('d4:alternating_s4',co_alt),('d4:-1234+4321',co_j4)]:
        out[name]={sig:c%p for sig,c in co.items()}
        assert sum(out[name].values())%p==0
    return out

def run(al):
    der=al.derivation_space_vectors(); z=al.center_basis(); nvar=al.dim*al.dim
    print(f"=== {al.name} dim={al.dim} Der={len(der)} center={len(z)} ===")
    for name,co in polys4(al.p).items():
        vals=al.eval_poly_basis_tuples(co,4)
        nonzero=sum(1 for v in vals.values() if any(v))
        V=al.f_derivation_space(co,4)
        std,dd,gd,inter=standard_space(al,co,4,True)
        allg=al.center_valued_gamma_space(co,4,False)
        allstd=span_basis(der+allg,al.p,nvar)
        Vr=span_basis(V,al.p,nvar)
        V_in=all(in_span(v,std,al.p,nvar) for v in V)
        eq=(len(V)==len(std) and V_in and all(in_span(v,Vr,al.p,nvar) for v in std))
        print(f"  {name:26s} nonzero_basis_vals={nonzero:4d}/{al.dim**4} dimV={len(V):3d} dimStd={len(std):3d} dimDer+allg={span_dimension(der+allg,al.p,nvar):3d} V⊆Std={V_in} equal={eq}")

if __name__=='__main__':
    for p in (2,3):
        for al in [upper_triangular(2,p),upper_triangular(3,p),block_upper(2,p),block_upper(3,p),star3_min(p),fork4_min(p),diamond4(p),chain(4,p)]:
            run(al)
