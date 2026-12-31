"""Enumerate all subalgebras of A10 over F2 (and F3 if feasible) and test N=infinity."""
import itertools, json, sys
import numpy as np
from quotients10 import mom_mult, W10, rref, nullspace_basis, has_inf
from subalgebras10 import restricted_mult

def mul_vec(M, a, b, p):
    d=M.shape[0]
    out=np.zeros(d,dtype=np.int64)
    nz_a=np.nonzero(a)[0]; nz_b=np.nonzero(b)[0]
    for i in nz_a:
        for j in nz_b:
            out=(out+int(a[i])*int(b[j])*M[i,j])%p
    return out

def closure(gens, M, p):
    d=M.shape[0]
    B=rref(np.array(gens),p,d) if len(gens) else np.zeros((0,d),dtype=np.int64)
    while True:
        rows=[B[i] for i in range(B.shape[0])]
        r=B.shape[0]
        for i in range(r):
            for j in range(i,r):
                rows.append(mul_vec(M,B[i],B[j],p))
        NB=rref(np.array(rows),p,d)
        if NB.shape[0]==B.shape[0]: return NB
        B=NB

def subalgebra_test(M, B, p):
    if B.shape[0]==0: return False, 0, 0, None
    nm=restricted_mult(M,B,p)
    # has_inf returns false if comm 0 etc
    inf,sp=has_inf(nm,p)
    return inf, sp, nm.shape[0], nm

def main():
    M=mom_mult(W10)
    p=int(sys.argv[1]) if len(sys.argv)>1 else 2
    d=10
    zero=np.zeros((0,d),dtype=np.int64)
    seen={tuple(map(tuple,zero.tolist())):zero}
    frontier=[zero]
    allv=[]
    for tup in itertools.product(range(p),repeat=d):
        if any(tup): allv.append(np.array(tup,dtype=np.int64))
    print('p',p,'ambient nonzero',len(allv))
    while frontier:
        B=frontier.pop()
        # add vectors outside B; only need representatives? loop all, expensive p=3
        for v in allv:
            # if v in span B skip
            NB0=rref(np.vstack([B,v]),p,d)
            if NB0.shape[0]==B.shape[0]: continue
            C=closure([B[i] for i in range(B.shape[0])]+[v],M,p)
            key=tuple(map(tuple,C.tolist()))
            if key not in seen:
                seen[key]=C; frontier.append(C)
        if len(seen)%1000<50:
            print('seen',len(seen),'frontier',len(frontier),flush=True)
        if len(seen)>200000:
            print('too many'); break
    print('p',p,'total subalgebras',len(seen))
    from collections import Counter
    cnt=Counter()
    inf_list=[]
    for key,B in seen.items():
        r=B.shape[0]
        if r==0: cnt[(0,0,0)]+=1; continue
        # unital if 1 (index0) in B: membership test
        e0=np.zeros(d,dtype=np.int64); e0[0]=1
        unital = rref(np.vstack([B,e0]),p,d).shape[0]==r
        nm=restricted_mult(M,B,p)
        inf,sp=has_inf(nm,p)
        cnt[(r,int(unital),int(inf),sp)]+=1
        if inf:
            inf_list.append({'dim':r,'unital':bool(unital),'spanS':sp,'B':B.tolist()})
    for k,v in sorted(cnt.items()): print(k,v)
    print('infinite subalgebras',len(inf_list))
    with open(f'research/bd41-part2/subalgebras10_all_f{p}.json','w') as f:
        json.dump({'total':len(seen),'summary':[[*k,v] for k,v in sorted(cnt.items())],'inf':inf_list},f,indent=1)

if __name__=='__main__': main()
