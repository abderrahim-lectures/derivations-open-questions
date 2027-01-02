#!/usr/bin/env python3
from itertools import permutations
from collections import Counter, defaultdict
from research.bd72.exact_linear import *

# permutation order 123,132,213,231,312,321
PERM3=list(permutations(range(3)))
ORDER3=[(0,1,2),(0,2,1),(1,0,2),(1,2,0),(2,0,1),(2,1,0)]
# Input coefficients in ORDER3
DEG3_NAMED = {
    'LT_[[x1,x2],x3]':       [1,0,-1,0,-1,1],
    'x3[x1,x2]':             [0,0,0,0,1,-1],
    '[x1,x2]x3':             [1,0,-1,0,0,0],
    'x1[x2,x3]':             [1,-1,0,0,0,0],
    '[x1,x2x3]':             [1,0,0,-1,0,0],
    '[x1x2,x3]':             [1,0,0,0,-1,0],
    'alternating':           [1,-1,-1,1,1,-1],
    '123-321':               [1,0,0,0,0,-1],
    '132-321':               [0,1,0,0,0,-1],
    '213-321':               [0,0,1,0,0,-1],
    '231-321':               [0,0,0,1,0,-1],
    '312-321':               [0,0,0,0,1,-1],
    'JT_plus_2_123':         [-1,0,0,0,0,1], # x1x2x3+x3x2x1-2x1x2x3 = -x1x2x3+x3x2x1
}

def deg3_named(p):
    return {name: {PERM3[i]: (vec[i]%p) for i in range(6)} for name,vec in DEG3_NAMED.items()}

def deg2_lie(p):
    return {(0,1):1,(1,0):(-1)%p}

def selected_all(p):
    d={}
    d['degree2_Lie']=(2,deg2_lie(p))
    for name,co in deg3_named(p).items():
        d['d3:'+name]=(3,co)
    return d

def linear_combo(coeff_map, degrees, p):
    out={}
    for name,mult in coeff_map.items():
        deg,co=selected_all(p)[name]
        assert deg==degrees
        for sig,c in co.items():
            out[sig]=(out.get(sig,0)+mult*c)%p
    return out

def check_direct_all_elements(al, dvec, coeffs, degree):
    """Brute force all algebra tuples (use only for small |A|^degree)."""
    p,d=al.p,al.dim
    elems=list(product(range(p),repeat=d))
    def D(x):
        out=[0]*d
        for i,xi in enumerate(x):
            if xi:
                for j in range(d): out[j]=(out[j]+xi*dvec[i*d+j])%p
        return tuple(out)
    def fv(xs):
        acc=[0]*d
        for sig,c in coeffs.items():
            c%=p
            if not c: continue
            cur=tuple(xs[sig[0]])
            for pos in range(1,degree): cur=al.mul(cur,xs[sig[pos]])
            for k in range(d): acc[k]=(acc[k]+c*cur[k])%p
        return tuple(acc)
    for xs in product(elems,repeat=degree):
        lhs=D(fv(xs))
        rhs=[0]*d
        for pos in range(degree):
            args=list(xs); old=args[pos]; args[pos]=D(old)
            t=fv(tuple(args)); args[pos]=old
            for k in range(d): rhs[k]=(rhs[k]+t[k])%p
        if lhs!=tuple(rhs): return False,xs,lhs,tuple(rhs)
    return True,None,None,None
