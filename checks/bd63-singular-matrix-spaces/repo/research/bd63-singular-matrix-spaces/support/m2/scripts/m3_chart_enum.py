#!/usr/bin/env python3
"""Exact enumeration of maximal singular subspaces of M_3(F_q) containing
A = diag(1,1,0), for q >= 3 (where the tangent argument is exact).
For q=2 the chart result is a subset only (small-field anomalies possible)."""
import sys, itertools, json, time
from fractions import Fraction

def det3_mod(entries, q):
    a,b,c,d,e,f,g,h,i = entries
    return (a*(e*i - f*h) - b*(d*i - f*g) + c*(d*h - e*g)) % q

def build_singular_table(q):
    """table indexed by base-q 9-digit row-major matrix entries -> 0/1 singular"""
    N = q**9
    tab = bytearray(N)
    # iterate indices to avoid recomputing digits? decode
    for idx in range(N):
        x = idx
        digs = [0]*9
        for k in range(8,-1,-1):
            digs[k] = x % q; x //= q
        a,b,c,d,e,f,g,h,i = digs
        if (a*(e*i - f*h) - b*(d*i - f*g) + c*(d*h - e*g)) % q == 0:
            tab[idx] = 1
    return tab

def mat_index_from_W(lam, c, q):
    """lam scalar, c tuple length7 for C coords [c11,c12,c13,c21,c23,c31,c32].
    Matrix: [[lam+c11, c12, c13],[c21, lam, c23],[c31,c32,0]] row-major base q"""
    lam %= q
    c11,c12,c13,c21,c23,c31,c32 = [x % q for x in c]
    entries = [(lam+c11)%q,c12,c13, c21,lam,c23, c31,c32,0]
    idx=0
    for x in entries: idx = idx*q + x
    return idx

def lighten_add(vec, q):
    # canonicalize? no
    return tuple(x % q for x in vec)

def vec_add_scaled(a, b, s, q):
    return tuple((a[i] + s*b[i]) % q for i in range(len(a)))

def rref_subspaces_singular(q, verbose=False):
    n = 7
    tab = build_singular_table(q)
    # elements of V: list of (lam, ctuple)
    A_elems = [(lam, (0,)*7) for lam in range(q)]
    # verify A singular
    assert all(tab[mat_index_from_W(lam, (0,)*7, q)] for lam in range(q))
    
    results = []  # list of (pivots, rows, dim, elems)
    nodes_by_dim = [0]*(n+2)
    
    # recursive over RREF rows
    # state: pivots list, rows list (tuples len7), next allowed pivot > lastpivot,
    # free columns handling: We construct rows once pivot set known? 
    # We'll generate recursively row by row choosing pivot p and free entries in columns >p excluding future? 
    # To guarantee RREF, we choose all pivot columns in advance: loop over subsets P.
    # For each P, recursively assign free entries row by row.
    def process_subspace(pivots, rows, elems):
        # elems is list of (lam, vec) all elements of V = span(A)+span(rows)
        # check maximality within W later; record all singular V containing A (we pruned nonsingular)
        results.append((tuple(pivots), tuple(rows), len(pivots)+1))
        nodes_by_dim[len(pivots)+1]+=1

    def rec_rows(P, i, rows, elems):
        # P sorted tuple of pivot columns, i current row index
        k = len(P)
        if i == k:
            process_subspace(P, rows, elems)
            return
        p = P[i]
        # nonpivot columns > p
        nonpiv = [c for c in range(n) if c not in P and c > p]
        # entries at columns <p must 0; at pivot columns (including future) must 0; at nonpiv < p 0.
        # free positions: nonpiv columns > p. Wait RREF allows free entries in nonpivot columns > p.
        # But entries at future pivot columns >p must be 0 (pivot columns have zeros outside pivot row).
        # Our nonpiv excludes all P, so good.
        for vals in itertools.product(range(q), repeat=len(nonpiv)):
            row = [0]*n
            row[p] = 1
            for c,v in zip(nonpiv, vals):
                row[c] = v
            row = tuple(row)
            # check new elements: for each old (lam,c) and alpha=1..q-1, lam same, c+alpha*row
            ok = True
            new_elems = list(elems)
            for lam, c in elems:
                for alpha in range(1,q):
                    nc = vec_add_scaled(c, row, alpha, q)
                    if not tab[mat_index_from_W(lam, nc, q)]:
                        ok = False; break
                if not ok: break
            if not ok:
                continue
            # build full new elems: for each old elem and alpha 0..q-1
            full = []
            for lam, c in elems:
                for alpha in range(q):
                    full.append((lam, vec_add_scaled(c, row, alpha, q)))
            rec_rows(P, i+1, rows+[row], full)

    def rec_pivots(P, start):
        # process this pivot set P (including empty)
        if len(P)==0:
            # subspace V=span(A) dim1
            process_subspace((), (), A_elems)
        else:
            rec_rows(tuple(P), 0, [], A_elems)
        # extend P with larger pivot
        for p in range(start, n):
            rec_pivots(P+[p], p+1)
    
    t0=time.time()
    rec_pivots([],0)
    if verbose:
        print(f"q={q}: singular subspaces containing A: {len(results)} time {time.time()-t0:.2f}s dims counts {nodes_by_dim}", file=sys.stderr)
    return results, tab

def is_maximal_in_W(V_elems_set, tab, q, W_size=None):
    # Check there is no B in W\V such that V + K B is singular.
    # Represent B = span(A)+L? B in W as (lamB, cB) with 8 coords.
    # Need check all a in V and all t in F_q: a + t B singular.
    # Since V is linear and contains 0, checking t=1..q-1 and all a in V (including 0) suffices.
    # Naively loop over all B in W not in V; expensive but W small (6561 for q=3).
    Vlist = list(V_elems_set)
    # For q>=3 we can first use tangent: B must satisfy all a+tB singular for t in F_q^*
    # We check directly.
    # iterate all lamB, cB
    for lamB in range(q):
        for cB in itertools.product(range(q), repeat=7):
            b = (lamB, cB)
            if b in V_elems_set:
                continue
            good = True
            # check a + t b for all a in V, t=1..q-1
            for t in range(1,q):
                for lam, c in Vlist:
                    nc = tuple((c[i] + t*cB[i]) % q for i in range(7))
                    nl = (lam + t*lamB) % q
                    if not tab[mat_index_from_W(nl, nc, q)]:
                        good = False; break
                if not good: break
            if good:
                return False, b
    return True, None

if __name__ == '__main__':
    import pickle
    q = int(sys.argv[1]) if len(sys.argv)>1 else 3
    res, tab = rref_subspaces_singular(q, verbose=True)
    from collections import Counter
    print("dim distribution of singular subspaces containing A:", Counter(d for _,_,d in res))
    with open(f"data/m3_q{q}_chart_singular.pkl","wb") as f:
        pickle.dump({'q':q,'res':res}, f)
    print("saved", len(res))
