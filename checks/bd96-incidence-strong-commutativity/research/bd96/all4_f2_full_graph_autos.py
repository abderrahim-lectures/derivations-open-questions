#!/usr/bin/env python3
"""For all connected posets on 4 points over F_2, check whether every
commuting-graph automorphism image E=phi(D) can be normalized to D by an
allowed shift S_alpha and an inner automorphism.  Exact GF(2) linear algebra.
"""
import sys, re, subprocess, itertools
from collections import defaultdict, deque

# ---------------- poset enumeration (self-contained) ----------------
def posets(n):
    pairs=[(i,j) for i in range(n) for j in range(n) if i!=j]
    res=set()
    for mask in range(1<<len(pairs)):
        rel=set((i,j) for k,(i,j) in enumerate(pairs) if (mask>>k)&1)
        # transitive closure
        changed=True
        while changed:
            changed=False
            for (a,b) in list(rel):
                for (c,d) in list(rel):
                    if b==c and (a,d) not in rel:
                        rel.add((a,d)); changed=True
        if any((i,i) in rel for i in range(n)): continue
        res.add(frozenset(rel)|frozenset((i,i) for i in range(n)))
    return sorted(res,key=lambda s:(len(s),sorted(s)))

def connected_reps(n=4):
    seen=set(); out=[]
    for P in posets(n):
        best=None
        for perm in itertools.permutations(range(n)):
            Q=tuple(sorted((perm[i],perm[j]) for (i,j) in P))
            if best is None or Q<best: best=Q
        if best in seen: continue
        seen.add(best)
        adj={i:set() for i in range(n)}
        for i,j in P:
            if i!=j: adj[i].add(j); adj[j].add(i)
        vis={0}; st=[0]
        while st:
            u=st.pop()
            for v in adj[u]:
                if v not in vis: vis.add(v); st.append(v)
        if len(vis)==n: out.append(P)
    return out

# ---------------- GF(2) linear system ----------------
def solve_gf2(rows, nvars):
    """rows: list (mask,rhs). Return a particular solution bitmask or None."""
    piv={}  # pivot bit -> (mask,rhs)
    for mask,rhs in rows:
        m=mask; r=rhs&1
        while m:
            p=m.bit_length()-1
            if p in piv:
                pm,pr=piv[p]; m^=pm; r^=pr
            else:
                piv[p]=(m,r); break
        else:
            if r: return None
    # back-substitute: piv[p] has highest bit p, lower bits may present
    sol=0
    for p in sorted(piv):
        m,r=piv[p]
        # pivot is highest bit, so lower bits already assigned? sorted ascending means lower pivots known
        val=r ^ ((m & sol).bit_count()&1)
        if val: sol |= 1<<p
    # verify
    for mask,rhs in rows:
        if ((mask & sol).bit_count()&1)!=(rhs&1): return None
    return sol

# ---------------- graph / algebra data ----------------
def build_poset_data(P,n=4):
    rel=sorted(P); d=len(rel); rel_idx={r:i for i,r in enumerate(rel)}
    # multiplication basis
    mb=[[0]*d for _ in range(d)]
    for k,(i,j) in enumerate(rel):
        for l,(u,v) in enumerate(rel):
            if j==u: mb[k][l]=1<<rel_idx[(i,v)]
    comm=[[mb[k][l]^mb[l][k] for l in range(d)] for k in range(d)]
    N=1<<d
    # neighbor masks via DP linear map
    neigh=[0]*N
    for x in range(N):
        cols=[0]*d; xx=x
        while xx:
            lb=xx&-xx; i=lb.bit_length()-1; row=comm[i]
            for j in range(d): cols[j]^=row[j]
            xx^=lb
        outs=[0]*N; mask=1 # y=0
        for y in range(1,N):
            lb=y&-y; j=lb.bit_length()-1
            o=outs[y^lb]^cols[j]; outs[y]=o
            if o==0: mask|=1<<y
        neigh[x]=mask
    # twin classes
    grp=defaultdict(list)
    for x,m in enumerate(neigh): grp[m].append(x)
    classes=list(grp.values())
    cls_of={x:i for i,g in enumerate(classes) for x in g}
    mcls=len(classes)
    qadj=[[False]*mcls for _ in range(mcls)]
    for a,g in enumerate(classes):
        x=g[0]
        for b,h in enumerate(classes): qadj[a][b]=bool((neigh[x]>>h[0])&1)
    # D
    diag_idx=[rel_idx[(i,i)] for i in range(n)]
    Dmask=sum(1<<k for k in diag_idx)
    Dset=set(x for x in range(N) if (x & ~Dmask)==0)
    # D must be a union of full twin classes for the graph-automorphism orbit argument
    for g in classes:
        ins=[x in Dset for x in g]
        assert all(ins) or not any(ins), (rel,g[:3])
    Dclasses=frozenset(sorted(set(cls_of[x] for x in Dset)))
    assert all(len(classes[c])==2 for c in Dclasses)
    return rel,rel_idx,d,mb,neigh,classes,qadj,Dclasses,diag_idx

def quotient_aut_gens(qadj):
    m=len(qadj); lines=[f"n={m}","g"]
    for i in range(m):
        nb=[str(j) for j in range(i+1,m) if qadj[i][j]]
        lines.append(f"{i}: {' '.join(nb)};")
    lines.append("x")
    out=subprocess.check_output(['dreadnaut'],input=('\n'.join(lines)+'\n').encode()).decode()
    mm=re.search(r'grpsize=(\d+)',out); grp=int(mm.group(1)) if mm else None
    gens=[]; block=[]
    def finish(bl):
        txt=' '.join(bl); cyc=re.findall(r'\(([^()]*)\)',txt); p=list(range(m)); ch=False
        for c in cyc:
            ns=[int(z) for z in c.split()] if c.strip() else []
            if len(ns)>=2:
                ch=True
                for a,b in zip(ns,ns[1:]+ns[:1]): p[a]=b
        if ch: gens.append(p)
    for line in out.splitlines():
        if line.startswith('('):
            if block: finish(block); block=[]
            block.append(line.strip())
        elif (line.startswith(' ') or line.startswith('\t')) and block:
            block.append(line.strip())
        else:
            if block: finish(block); block=[]
    if block: finish(block)
    # verify that the parsed cycles generate the full automorphism group
    idp=tuple(range(m))
    seen={idp}; q=deque([idp])
    gens_t=[tuple(g) for g in gens]
    while q:
        p=q.popleft()
        for g in gens_t:
            h=tuple(g[p[i]] for i in range(m))
            if h not in seen:
                seen.add(h); q.append(h)
                if len(seen)>grp:
                    raise RuntimeError('parsed generators generate too large a group')
    assert len(seen)==grp, (len(seen),grp)
    return grp,gens

def orbit_of_set(S,gens):
    S=frozenset(S); seen={S}; q=deque([S])
    while q:
        T=q.popleft()
        for g in gens:
            U=frozenset(g[x] for x in T)
            if U not in seen: seen.add(U); q.append(U)
    return list(seen)

# ---------------- algebra helpers ----------------
def mul_el(x,y,mb,d):
    out=0; xx=x
    while xx:
        lb=xx&-xx; i=lb.bit_length()-1; row=mb[i]; yy=y
        while yy:
            lb2=yy&-yy; j=lb2.bit_length()-1; out^=row[j]; yy^=lb2
        xx^=lb
    return out

def unit_inverse(p,mb,d,diag_mask):
    # p = identity + j, j nilpotent. Compute sum j^k over F2.
    j=p^diag_mask
    inv=diag_mask; term=j
    while term:
        inv ^= term
        term=mul_el(term,j,mb,d)
    return inv

def vector_span_basis(vecs,d):
    piv={}
    for v in vecs:
        x=v
        while x:
            p=x.bit_length()-1
            if p in piv: x^=piv[p]
            else: piv[p]=x; break
    return list(piv.values())

def orthogonal_complement(basis,d):
    # all h in F2^d such that h dot b =0 for all b in basis
    rows=[]
    for b in basis:
        # equation sum_k h_k b_k=0 ; variable k is bit k
        rows.append((b,0))
    # compute nullspace basis by solving separately? d small: brute find basis via RREF
    piv={}
    for mask,rhs in rows:
        m=mask
        while m:
            p=m.bit_length()-1
            if p in piv: m^=piv[p][0]
            else: piv[p]=(m,rhs); break
    # pivot vars; endpoints? generate free variable solutions
    free=[k for k in range(d) if k not in piv]
    out=[]
    for f in free:
        sol=1<<f
        for p in sorted(piv):
            m,r=piv[p]
            val=r ^ ((m & sol).bit_count()&1)
            if val: sol|=1<<p
        out.append(sol)
    # verify orth
    return out

# ---------------- local linear equations for alpha ----------------
def alpha_constraints(P,rel,rel_idx,d,n,diag_idx):
    """Return (base_rows_eq, cover_info) for equations (5),(6),(7) and data for (8),(9)."""
    strict=[(i,j) for (i,j) in rel if i!=j]
    strict_idx=[rel_idx[p] for p in strict]
    def pair_len(x,y):
        # longest chain length (number of strict steps) inside [x,y]
        elems=[z for z in range(n) if (x,z) in P and (z,y) in P]
        memo={}
        def lp(a):
            if a in memo: return memo[a]
            best=0
            for b in elems:
                if a!=b and (a,b) in P:
                    best=max(best,1+lp(b))
            memo[a]=best
            return best
        return lp(x)
    lengths={p:pair_len(*p) for p in strict}
    def coeff_diff_alpha_basis(basis_idx,u,v):
        # linear form alpha(basis)[u]-alpha(basis)[v] over variables basis_idx*n+k
        mask=0
        mask ^= 1<<(basis_idx*n+u)
        mask ^= 1<<(basis_idx*n+v)
        return mask
    def coeff_diff_alpha_elt(coeffs_elt,u,v):
        # alpha(e) = sum_i coeffs_elt[i] alpha(e_i); difference u-v
        mask=0
        for i,c in enumerate(coeffs_elt):
            if c: mask ^= coeff_diff_alpha_basis(i,u,v)
        return mask
    rows=[] # (mask,rhs)
    # eq5
    for pidx,(x,y) in enumerate(strict):
        for qidx,(u,v) in enumerate(strict):
            if pidx!=qidx:
                rows.append((coeff_diff_alpha_basis(strict_idx[pidx],u,v),0))
    # eq6
    for qidx,(u,v) in enumerate(strict):
        for z in range(n):
            if z not in (u,v) or lengths[(u,v)]>1:
                rows.append((coeff_diff_alpha_basis(diag_idx[z],u,v),0))
    # eq7 covers
    covers=[]
    for qidx,(u,v) in enumerate(strict):
        if lengths[(u,v)]==1:
            covers.append((u,v))
            lhs=coeff_diff_alpha_basis(diag_idx[u],u,v)
            # [e_uv,alpha(e_v)] coeff = alpha_v[v]-alpha_v[u] = same diff v,u
            rhs_expr=coeff_diff_alpha_basis(diag_idx[v],v,u)
            rows.append((lhs^rhs_expr,0))
    # eq8 cover: over F2 coefficient of [alpha(e_u),e_uv] must not be -1=1 -> must be 0
    for u,v in covers:
        rows.append((coeff_diff_alpha_basis(diag_idx[u],u,v),0))
    return rows,covers

def exists_alpha_for_E(E_elems, target_basis, base_rows, d,n,diag_idx):
    """Test existence of alpha satisfying base equations, eq8 (already included), bijective (9),
    and S_alpha(E) subset span(target_basis)."""
    # orthogonal complement constraints for target T
    orth=orthogonal_complement(target_basis,d) if len(target_basis)<d else []
    assert len(orth)==d-len(target_basis)
    assert all(((h & b).bit_count()&1)==0 for h in orth for b in target_basis)
    # Basis of E as subspace: get linear span basis vectors (elements are bitmasks)
    Ebasis=vector_span_basis(E_elems,d)
    assert len(Ebasis)==n, (len(Ebasis),n)
    extra=[]
    for e in Ebasis:
        for h in orth:
            # h dot (e + alpha(e))=0 -> sum_{k diag} h[diag_k] * coeff_var...
            # alpha(e) has support only diag_idx: vector coordinate diag_k = sum_i e_i alpha_i[k]
            mask=0
            for k,bi in enumerate(diag_idx):
                if (h>>bi)&1:
                    # coefficient of alpha_i[k] is e_i
                    for i in range(d):
                        if (e>>i)&1:
                            mask ^= 1<<(i*n+k)
            rhs=(h & e).bit_count()&1
            extra.append((mask,rhs))
    rows0=base_rows+extra
    # bijective (9): alpha(delta) != all-ones diagonal vector.
    # Try each coordinate k requiring alpha(delta)_k = 0.
    nvars=d*n
    for k in range(n):
        row_mask=0
        for z in range(n):
            row_mask ^= 1<<(diag_idx[z]*n+k)
        if solve_gf2(rows0+[(row_mask,0)],nvars) is not None:
            return True
    return False

def analyze_poset(P,n=4):
    rel,rel_idx,d,mb,neigh,classes,qadj,Dclasses,diag_idx=build_poset_data(P,n)
    grp,gens=quotient_aut_gens(qadj)
    orbit=orbit_of_set(Dclasses,gens)
    base_rows,covers=alpha_constraints(P,rel,rel_idx,d,n,diag_idx)
    # enumerate units: identity diagonal + arbitrary strict bits
    diag_mask=sum(1<<i for i in diag_idx)
    strict_idx=[rel_idx[(i,j)] for (i,j) in rel if i!=j]
    units=[]
    for bits in itertools.product([0,1], repeat=len(strict_idx)):
        u=diag_mask
        for b,idx in zip(bits,strict_idx):
            if b: u |= 1<<idx
        units.append(u)
    # Precompute targets T_u=span{u e_k u^{-1}} for each unit u.
    targets=[]
    for u in units:
        ui=unit_inverse(u,mb,d,diag_mask)
        basis=[mul_el(mul_el(u,1<<diag_idx[k],mb,d),ui,mb,d) for k in range(n)]
        basis=vector_span_basis(basis,d)
        assert len(basis)==n
        targets.append((u,basis))
    bad=[]
    orbit_info=[]
    for oi,Sc in enumerate(orbit):
        # E elements union classes
        Eelems=[]
        for c in Sc: Eelems.extend(classes[c])
        # check dim n
        if len(vector_span_basis(Eelems,d))!=n:
            bad.append((oi,'dim')); continue
        ok=False; witness=None
        for ui,basis in targets:
            if exists_alpha_for_E(Eelems,basis,base_rows,d,n,diag_idx):
                ok=True; witness=ui; break
        orbit_info.append((oi,len(Eelems),ok))
        if not ok: bad.append((oi,'no_shift_inner'))
    return {'d':d,'N':1<<d,'classes':len(classes),'quot_aut':grp,'orbit':len(orbit),
            'units':len(units),'bad':bad,'orbit_info':orbit_info}

if __name__=='__main__':
    reps=connected_reps(4)
    print('connected unlabeled 4-posets:',len(reps))
    allbad=0
    for idx,P in enumerate(reps):
        rels=sorted((i,j) for (i,j) in P if i!=j)
        res=analyze_poset(P)
        print(f"[{idx}] dim={res['d']} rels={rels} classes={res['classes']} quotAut={res['quot_aut']} orbit={res['orbit']} units={res['units']} bad={res['bad']}")
        allbad+=len(res['bad'])
    print('TOTAL BAD IMAGES:',allbad)
