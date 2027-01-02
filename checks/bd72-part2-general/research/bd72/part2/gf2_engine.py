#!/usr/bin/env python3
"""Fast exact GF(2) scan for degree-3 f-derivations on finite-dimensional algebras."""
from itertools import permutations, product
import sys, time
from collections import Counter, defaultdict

def nullspace_gf2(rows, n):
    # rows iterable of ints bitmask length n; returns basis of nullspace as ints
    basis = {}  # pivot -> row (reduced w.r.t higher? use pivot lowest set bit)
    for r in rows:
        x = r
        while x:
            p = (x & -x).bit_length() - 1
            if p in basis:
                x ^= basis[p]
            else:
                # eliminate p from existing rows? not necessary for nullspace if echelon; but do back elimination
                basis[p] = x
                break
    # echelon basis keys; free vars
    pivots = sorted(basis.keys())
    # make each pivot row have zeros at other pivot columns (RREF)
    for p in pivots:
        bp = basis[p]
        for q in pivots:
            if q != p and ((basis[q] >> p) & 1):
                basis[q] ^= bp
    pset = set(pivots)
    free = [j for j in range(n) if j not in pset]
    ns = []
    for f in free:
        v = 1 << f
        for p in pivots:
            if (basis[p] >> f) & 1:
                v |= 1 << p
        ns.append(v)
    return ns, basis, pivots

def span_basis_gf2(vecs, n):
    basis = {}
    for r in vecs:
        x = r
        while x:
            p = (x & -x).bit_length() - 1
            if p in basis:
                x ^= basis[p]
            else:
                basis[p] = x
                break
    # RREF
    pivots = sorted(basis.keys())
    for p in pivots:
        bp = basis[p]
        for q in pivots:
            if q != p and ((basis[q] >> p) & 1):
                basis[q] ^= bp
    return basis

def in_span_gf2(v, basis):
    x = v
    while x:
        p = (x & -x).bit_length() - 1
        if p in basis:
            x ^= basis[p]
        else:
            return False
    return True

class AlgGF2:
    def __init__(self, dim, mult, unit, name=""):
        # mult[i][j] = tuple length dim over F2
        self.d=dim; self.mult=mult; self.unit=unit; self.name=name
    def mul(self, a, b):
        # a,b ints? use tuple vectors for construction convenience
        pass

def build_mults(d, mult, p=2):
    # mult[i][j] list length d
    dep=[]; rows=[]
    # precompute fval via caller
    return mult

def deriv_rows_gf2(d, mult):
    # variables indexed i*d+j: output coord j of D(e_i)
    rows=[]
    for i in range(d):
        for j in range(d):
            # for each output coord t
            for t in range(d):
                mask=0
                # d(e_i e_j) coeffs
                for k in range(d):
                    if mult[i][j][k]:
                        mask ^= 1 << (k*d+t)
                # - d(e_i)*e_j
                for q in range(d):
                    if mult[q][j][t]:
                        mask ^= 1 << (i*d+q)
                # - e_i*d(e_j)
                for q in range(d):
                    if mult[i][q][t]:
                        mask ^= 1 << (j*d+q)
                if mask: rows.append(mask)
    return rows

def center_basis_gf2(d, mult):
    rows=[]
    for i in range(d):
        for k in range(d):
            mask=0
            for r in range(d):
                if mult[r][i][k] ^ mult[i][r][k]:
                    mask |= 1 << r
            if mask: rows.append(mask)
    ns,_,_=nullspace_gf2(rows,d)
    return ns  # basis vectors as ints over basis e_r

def fval_gf2(d, mult, coeffs):
    # coeffs dict perm->bit
    # precompute basis product e_a e_b as vector tuple
    prod2=[[mult[a][b] for b in range(d)] for a in range(d)]
    fv=[None]*(d*d*d)
    for a in range(d):
        for b in range(d):
            for c in range(d):
                acc=[0]*d
                for sig,bit in coeffs.items():
                    if not bit: continue
                    i,j,k = a,b,c
                    # product in order sig of variable indices: variable 0 = first arg = e_a etc.
                    args=(a,b,c)
                    first=args[sig[0]]; second=args[sig[1]]; third=args[sig[2]]
                    # (e_first e_second) e_third
                    v12=mult[first][second] if False else None
                    for mid in range(d):
                        if mult[first][second][mid]:
                            for o in range(d):
                                if mult[mid][third][o]:
                                    acc[o]^=1
                fv[(a*d+b)*d+c]=tuple(acc)
    return fv

def fderiv_rows_gf2(d, fv):
    # variables i*d+j = output j of D(e_i)
    rows=[]
    n=d*d
    for a in range(d):
        for b in range(d):
            for c in range(d):
                fval=fv[(a*d+b)*d+c]
                # precompute replacement vals
                # f(e_q,e_b,e_c), f(e_a,e_q,e_c), f(e_a,e_b,e_q)
                f0=fv[(0*d+b)*d+c]
                for out in range(d):
                    mask=0
                    # LHS d(fval): sum_r fval[r]*var(r,out)
                    for r in range(d):
                        if fval[r]:
                            mask ^= 1 << (r*d+out)
                    # RHS: for each position p with input idx ik, sum_q var(ik,q)*repl[q][out]
                    iks=(a,b,c)
                    for pos,ik in enumerate(iks):
                        for q in range(d):
                            if pos==0:
                                val=fv[(q*d+b)*d+c][out]
                            elif pos==1:
                                val=fv[(a*d+q)*d+c][out]
                            else:
                                val=fv[(a*d+b)*d+q][out]
                            if val:
                                mask ^= 1 << (ik*d+q)
                    if mask: rows.append(mask)
    return rows

def gamma_space_gf2(d, mult, zb, fvals_span):
    # z in center basis zb list of int bitmasks length d.
    # variables g[l,j]: coeff of z_l in gamma(e_j), index l*d+j
    nd=len(zb); nv=nd*d
    rows=[]
    # condition gamma vanishes on f(A^3): for each value vector w in span of f values; it suffices basis vectors
    for w in fvals_span:
        # gamma(w)=sum_j w_j sum_l g[l,j] z_l; for each output coordinate k
        for k in range(d):
            mask=0
            for j in range(d):
                if (w>>j)&1:
                    for l,z in enumerate(zb):
                        if (z>>k)&1:
                            mask ^= 1 << (l*d+j)
            if mask: rows.append(mask)
    ns,_,_=nullspace_gf2(rows,nv)
    # embed into map space variable i*d+j output j of D(e_i): D(e_j)=sum_l g[l,j] z_l
    emb=[]
    for g in ns:
        M=0
        # g bit l*d+j
        for l,z in enumerate(zb):
            for j in range(d):
                if (g>>(l*d+j))&1:
                    # add z to column j: bits j*d+k for k where z has bit k
                    zz=z
                    while zz:
                        k=(zz & -zz).bit_length()-1
                        M ^= 1 << (j*d+k)
                        zz &= zz-1
        emb.append(M)
    return emb

def span_vals_gf2(vals):
    basis=span_basis_gf2([sum((1<<i) for i,x in enumerate(v) if x) for v in vals], len(vals[0]))
    # return list of ints basis values (span of values)
    return list(basis.values()) if isinstance(basis,dict) else basis

def scan_gf2(d, mult, unit, name, polys):
    t0=time.time()
    der=deriv_rows_gf2(d,mult)
    der_basis=span_basis_gf2(der,d*d)
    make_der = [0]* (d*d)
    der_basis=span_basis_gf2(nullspace_gf2(der,d*d)[0], d*d)
    # center
    zb=center_basis_gf2(d,mult)
    # note center_basis returns nullspace vectors of condition rows (in basis coords as ints)
    stats=Counter(); examples=defaultdict(list)
    for idx,coeffs in enumerate(polys):
        fv=fval_gf2(d,mult,coeffs)
        Erows=fderiv_rows_gf2(d,fv)
        V,_,_=nullspace_gf2(Erows,d*d)
        Vb=span_basis_gf2(V,d*d)
        # f value span: all fv values
        fvals=[sum((1<<i) for i,x in enumerate(v) if x) for v in fv]
        fspan=span_vals_gf2(fv)
        gam=gamma_space_gf2(d,mult,zb,fspan)
        std_vecs=[]
        # der basis map vectors from der_basis dict rows? der_basis is basis of nullspace => maps
        for v in der_basis.values() if isinstance(der_basis,dict) else der_basis:
            std_vecs.append(v)
        std_vecs += gam
        std=span_basis_gf2(std_vecs,d*d)
        V_in=all(in_span_gf2(v,std) for v in V)
        # dims: nullity
        dimV=len(V); dimStd=len(std); dimDer=len(der_basis); dimGam=len(span_basis_gf2(gam,d*d))
        # sum dim
        sumdim=len(span_basis_gf2(list(V)+list(std.values()),d*d)) if isinstance(std,dict) else 0
        key=(dimV,dimStd,sumdim,dimDer,dimGam,V_in)
        stats[key]+=1
        if len(examples[key])<3: examples[key].append(coeffs)
    print(f"=== {name} d={d} center={len(zb)} polys={len(polys)} time={time.time()-t0:.2f}s ===")
    for k,c in sorted(stats.items()):
        print(f"  {c:4d}: dimV={k[0]} dimStd={k[1]} dimSum={k[2]} Der={k[3]} Gam={k[4]} V<=Std={k[5]}")
        for ex in examples[k][:2]: print("      e.g.", {''.join(map(str,[x+1 for x in p])):v for p,v in ex.items() if v})
    return stats

def coeff_vectors_gf2():
    order=[(0,1,2),(0,2,1),(1,0,2),(1,2,0),(2,0,1),(2,1,0)]
    out=[]
    for mask in range(1,64):
        if mask.bit_count()%2==1: continue # alpha=0 means even number of 1 coefficients in F2
        out.append({order[i]:(mask>>i)&1 for i in range(6)})
    return out

if __name__=='__main__':
    # test T_3, T_4 etc
    from research.bd72.algebras import upper_triangular, block_upper, incidence_algebra, chain, v3, star3_min, fork4_min, two_chain_plus_top, diamond4
    which=sys.argv[1] if len(sys.argv)>1 else 'T4'
    al=upper_triangular(int(which[1:]),2) if which.startswith('T') and which[1:].isdigit() else None
    if which=='B4': al=block_upper(4,2)
    if which=='B5': al=block_upper(5,2)
    if which=='B6': al=block_upper(6,2)
    if which=='star5':
        elems=[0,1,2,3,4]; rel={(0,0),(0,1),(0,2),(0,3),(0,4)}|{(i,i) for i in range(1,5)}
        al=incidence_algebra(elems, lambda x,y:(x,y) in rel,2,'Star5')
    if which=='chain5': al=chain(5,2)
    if which=='fork5':
        elems=[0,1,2,3,4]; rel={(0,0),(0,1),(0,2),(0,3),(0,4),(1,1),(1,2),(2,2),(3,3),(4,4)} # 0<1<2, 0<3,0<4
        al=incidence_algebra(elems, lambda x,y:(x,y) in rel,2,'Fork5')
    if al is None: raise SystemExit('unknown')
    polys=coeff_vectors_gf2()
    scan_gf2(al.dim, al.mult, al.unit, al.name, polys)
