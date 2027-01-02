import itertools, numpy as np, sys
sys.path.insert(0,'.')
from bd31_reduce import nullspace_mod, rref_mod

# ---------- free Lie algebra multilinear basis for subsets of variables ----------
def sorted_tuple(S): return tuple(sorted(S))

def basis_tokens(S):
    S=sorted_tuple(S); d=len(S)
    if d==1: return [('x',S[0])]
    if d==2: return [('b',S[0],S[1])]
    if d==3: return [('t0',S[0],S[1],S[2]), ('t1',S[0],S[1],S[2])]
    raise ValueError(f"degree {d} unsupported")

def br_tokens(tok1, S1, tok2, S2):
    """Return dict token->coef for [tok1(on S1), tok2(on S2)], disjoint subsets, total degree<=3."""
    S=sorted_tuple(set(S1)|set(S2)); d=len(S)
    if d==2:
        a,b=S
        # two leaves; canonical ('b',a,b) with a<b represents [x_a,x_b]
        # if S1's leaf is larger than S2's leaf, add the sign
        l1=tok1[1]; l2=tok2[1]
        sgn = 1 if l1 < l2 else -1
        return {('b',a,b):sgn}
    if d==3:
        p,q,r=S
        # determine degrees
        d1=len(S1); d2=len(S2)
        if d1==1 and d2==2:
            a=tok1[1]
            # tok2 = ('b',u,v) with u<v
            u,v=tok2[1],tok2[2]
            if a==p: return {('t0',p,q,r):1}
            if a==q: return {('t1',p,q,r):1}
            if a==r: return {('t0',p,q,r):-1, ('t1',p,q,r):1}
        if d1==2 and d2==1:
            # [[u,v],a] = - [a,[u,v]]
            res=br_tokens(tok2,S2,tok1,S1)
            return {k:-v for k,v in res.items()}
    if d==1:
        return {}  # [x,x]=0 or same? shouldn't happen for distinct variables
    raise ValueError(f"unsupported bracket degrees {d1},{d2}")

def bracket_with_leaf(elem, leafvar):
    """elem: dict token->coef on one subset; returns dict token->coef for [elem, x_leafvar], subset disjoint."""
    out={}
    for tok,coef in elem.items():
        S=tok_subset(tok)
        res=br_tokens(tok,S,('x',leafvar),frozenset([leafvar]))
        for k,v in res.items(): out[k]=(out.get(k,0)+coef*v)
    return {k:v for k,v in out.items() if v}

def tok_subset(tok):
    if tok[0]=='x': return frozenset([tok[1]])
    if tok[0]=='b': return frozenset([tok[1],tok[2]])
    if tok[0] in ('t0','t1'): return frozenset([tok[1],tok[2],tok[3]])
    raise ValueError(tok)

def comm_with_var(fterms, var, nslots=3):
    """fterms: list of (coef, tuple of tokens) where tok_i homogeneous on disjoint subsets.
       Return list of (coef, tuple of tokens) for [f(...), var] = sum_slots f(...,[tok_slot,var],...)."""
    out=[]
    for coef, slots in fterms:
        slots=list(slots)
        for l in range(nslots):
            Sslot=tok_subset(slots[l])
            if var in Sslot: continue
            res=bracket_with_leaf({slots[l]:1}, var)
            for newtok, cc in res.items():
                ns=slots.copy(); ns[l]=newtok
                out.append((coef*cc, tuple(ns)))
    # combine identical keys
    d={}
    for coef,slots in out:
        d[slots]=d.get(slots,0)+coef
    return [(coef,slots) for slots,coef in d.items() if coef]

def expand_nested_f(args, y, z, nslots):
    """Expand [[f(args...), y], z] using (star) twice. args: tuple of distinct single-variable labels (length nslots)."""
    assert len(args)==nslots
    f0=[(1, tuple(('x',a) for a in args))]
    f1=comm_with_var(f0, y, nslots)  # [f, y]
    f2=comm_with_var(f1, z, nslots)  # [[f, y], z]
    return f2

def expand_Tc_of_Cn(n, tau, p=7):
    """Return dict keyed by tuple of n slot tokens -> integer coefficient
       for T term [p(x_{tau(0..n)}), x_{tau(n+1)}] where p=C_n(f)."""
    # variables are labels 0..n+1
    block=list(tau[:n+1]); last=tau[n+1]
    # p(block) = sum_{j=0}^{n} [ f(block[j..j+n-1 cyclic]), block[j+n mod n+1] ]
    total={}
    for j in range(n+1):
        args=tuple(block[(j+k)%(n+1)] for k in range(n))
        y=block[(j+n)%(n+1)]
        # term [[f(args), y], last]
        terms=expand_nested_f(args, y, last, n)
        for coef,slots in terms:
            total[slots]=total.get(slots,0)+coef
    return {k:v for k,v in total.items() if v}

def build_star_system(n, p=7, verbose=False):
    """Unknowns c_tau for tau in S_{n+2}. Equations: sum_tau c_tau * expand_Tc_of_Cn(n,tau) = 0
       coefficient-wise in free Lie slots (sufficient for identity on any free multiadditive f satisfying star_n)."""
    labels=list(range(n+2))
    perms=list(itertools.permutations(labels))
    D=len(perms)
    # collect all keys
    cols={}
    for ti,tau in enumerate(perms):
        exp=expand_Tc_of_Cn(n,tau,p)
        for key,coef in exp.items():
            if key not in cols: cols[key]={}
            cols[key][ti]=cols[key].get(ti,0)+coef
    keys=list(cols.keys())
    rows=[]
    for key,d in cols.items():
        row=np.zeros(D,dtype=np.int64)
        for ti,coef in d.items():
            row[ti]=coef%p
        if np.any(row): rows.append(row)
    R=np.array(rows,dtype=np.int64)%p
    if verbose: print(f"n={n}: D={D}, slots-keys={len(keys)}, rows={R.shape[0]}")
    return R,perms,keys

def canon_cycle(seq):
    seq=tuple(seq); return min(seq[i:]+seq[:i] for i in range(len(seq)))

def find_structured(R,perms,n,p=7,limit=10):
    m=n+2; labels=list(range(m)); D=len(perms)
    idx={t:i for i,t in enumerate(perms)}
    groups={}
    for tau in perms:
        last=tau[n+1]; cyc=canon_cycle(tau[:n+1])
        groups.setdefault((last,cyc),[]).append(tau)
    keys=list(groups.keys())
    cols=[]
    for key in keys:
        v=np.zeros(D,dtype=np.int64)
        for tau in groups[key]: v[idx[tau]]=(v[idx[tau]]+1)%p
        cols.append(v)
    Cvec=[(R@v)%p for v in cols]
    by_last={}
    for ki,(last,cyc) in enumerate(keys): by_last.setdefault(last,[]).append(ki)
    def rank_small(vecs,mod):
        if not vecs: return 0
        return rref_mod(np.array(vecs,dtype=np.int64)%mod,mod)[0]
    found=[]
    choices=list(itertools.product(*[[None]+by_last[L] for L in labels]))
    for ch in choices:
        chosen=[x for x in ch if x is not None]
        if not chosen: continue
        vecs=[Cvec[k] for k in chosen]
        if rank_small(vecs,p)==len(chosen): continue
        M=np.array(vecs,dtype=np.int64)%p
        ker=nullspace_mod(M.T,p)
        w=next((v%p for v in ker if np.any(v%p)),None)
        if w is None: continue
        c=np.zeros(D,dtype=np.int64)
        for j,ki in enumerate(chosen): c=(c+int(w[j])*cols[ki])%p
        if not np.any(c): continue
        support={tuple(int(x) for x in perms[i]):int(c[i])%p for i in range(D) if c[i]%p}
        found.append((list(map(int,w)),support,c))
        if len(found)<=limit: print(f"n={n} STRUCTURED weights {list(map(int,w))} support {support}", flush=True)
    print(f"n={n}: structured candidates {len(found)}", flush=True)
    return found

if __name__=='__main__':
    for n in [2,3]:
        p=7
        R,perms,keys=build_star_system(n,p,verbose=True)
        ns=nullspace_mod(R,p)
        print(f"n={n}: full nullity {len(ns)}")
        if n==2:
            # test KC c
            c=np.zeros(len(perms),dtype=np.int64)
            for t,coef in [((0,1,2,3),1),((1,2,3,0),-1),((2,3,0,1),1),((3,0,1,2),-1)]:
                c[perms.index(t)]=coef%p
            print("KC c in kernel?", not np.any((R@c)%p))
        find_structured(R,perms,n,p)
