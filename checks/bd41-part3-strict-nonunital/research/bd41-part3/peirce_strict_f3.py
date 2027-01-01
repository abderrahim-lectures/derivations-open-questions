"""Exact Peirce-decomposition CNF search over F_3 for nonlocal unital A of
dimension 7 with a character chi, phi(1)=0, and strict B=ker chi (dim 6).
Blocks e (dim1), B' (b-1), M (m), N (n), f (dim1), J (c-1); b+c+m+n=7.
"""
import sys,time,json,itertools,argparse
from pysat.solvers import Solver
from filtered_strict_f3 import F3, isconst

def build(b,c,m,n,strict=True,verbose=True):
    assert b>=1 and c>=1 and m>=0 and n>=0 and b+c+m+n==7
    blocks=[('e',0,0)]
    for _ in range(b-1): blocks.append(('B',0,0))
    for _ in range(m): blocks.append(('M',0,1))
    for _ in range(n): blocks.append(('N',1,0))
    blocks.append(('f',1,1))
    for _ in range(c-1): blocks.append(('J',1,1))
    d=len(blocks); assert d==7
    e_idx=0; f_idx=1+(b-1)+m+n
    L=[x[1] for x in blocks]; R=[x[2] for x in blocks]
    B_idx=[i for i in range(d) if i!=f_idx]
    F=F3()
    C={}
    for i in range(d):
        if i in (e_idx,f_idx): continue
        for j in range(d):
            if j in (e_idx,f_idx): continue
            if R[i]!=L[j]: continue
            for k in range(d):
                if k==f_idx: continue
                if L[k]==L[i] and R[k]==R[j]:
                    C[(i,j,k)]=F.B.ternary_var()
    phi={i:F.B.ternary_var() for i in B_idx}
    def const_val(v): return F.const(v)
    def pc(i,j,k):
        if i==e_idx:
            return F.const(1 if (L[j]==0 and k==j) else 0)
        if j==e_idx:
            return F.const(1 if (R[i]==0 and k==i) else 0)
        if i==f_idx:
            return F.const(1 if (L[j]==1 and k==j) else 0)
        if j==f_idx:
            return F.const(1 if (R[i]==1 and k==i) else 0)
        return C.get((i,j,k), F.const(0))
    def sum_list(lst):
        if not lst: return F.const(0)
        acc=lst[0]
        for t in lst[1:]: acc=F.add(acc,t)
        return acc
    # associativity
    neq=0
    for i in range(d):
        for j in range(d):
            for l in range(d):
                for out in range(d):
                    Ls=[]; Rs=[]
                    for t in range(d):
                        a=pc(i,j,t); bb=pc(t,l,out)
                        if not (a==F.const(0) or bb==F.const(0)):
                            Ls.append(F.mul(a,bb))
                        cvar=pc(j,l,t); dv=pc(i,t,out)
                        if not (cvar==F.const(0) or dv==F.const(0)):
                            Rs.append(F.mul(cvar,dv))
                    if Ls or Rs:
                        diff=F.add(sum_list(Ls), F.neg(sum_list(Rs)))
                        F.force_zero(diff)
                    neq+=1
    if verbose: print(f'  assoc eq {neq} vars {F.B.nv} clauses {len(F.B.clauses)}',flush=True)
    # condition on projective reps a in B (6 coords): a^2=0 => phi(a)=0
    pts=0
    for avec in itertools.product(range(3), repeat=len(B_idx)):
        first=None
        for x in avec:
            if x: first=x; break
        if first is None or first==2: continue
        coeff={B_idx[pos]:avec[pos] for pos in range(len(B_idx))}
        # P = phi(a)
        termsP=[]
        for i in B_idx:
            if coeff[i]: termsP.append(F.scale(coeff[i],phi[i]))
        P=sum_list(termsP)
        p0,p1=P
        if isconst(p0) and isconst(p1) and not p0 and not p1: continue
        sq_bits=[]; sq_auto=False
        for out in B_idx:
            terms=[]
            for i in B_idx:
                if not coeff[i]: continue
                for j in B_idx:
                    if not coeff[j]: continue
                    prod=pc(i,j,out)
                    if prod==F.const(0): continue
                    terms.append(F.scale(coeff[i]*coeff[j], prod))
            if not terms: continue
            val=sum_list(terms)
            aut,lits=F.nonzero_lits(val)
            if aut: sq_auto=True; break
            sq_bits.extend(lits)
        if sq_auto: continue
        for bit in (p0,p1):
            if isconst(bit):
                if not bit: continue
                if not sq_bits: F.B.add([])
                else: F.B.add(sq_bits)
            else:
                if not sq_bits: F.B.add([-bit])
                else: F.B.add([-bit]+sq_bits)
        pts+=1
    if verbose: print(f'  condition pts {pts} vars {F.B.nv} clauses {len(F.B.clauses)}',flush=True)
    # commutator condition: some pair among B basis has phi([ei,ej]) != 0
    comm_bits=[]; comm_auto=False
    for ai in range(len(B_idx)):
        i=B_idx[ai]
        # note B_idx may include e_idx=0; product with e handled by pc
        for aj in range(ai+1,len(B_idx)):
            j=B_idx[aj]
            terms=[]
            for k in B_idx:
                a=pc(i,j,k); bb=pc(j,i,k)
                # diff = a - bb = a + (-bb)
                diff=F.add(a, F.neg(bb))
                if diff==F.const(0): continue
                terms.append(F.mul(diff, phi[k]))
            if not terms: continue
            val=sum_list(terms)
            aut,lits=F.nonzero_lits(val)
            if aut: comm_auto=True; break
            comm_bits.extend(lits)
        if comm_auto: break
    if not comm_auto:
        if not comm_bits: F.B.add([])
        else: F.B.add(comm_bits)
    if verbose: print(f'  comm vars {F.B.nv} clauses {len(F.B.clauses)}',flush=True)
    # strict: no u in B is two-sided identity of B
    if strict:
        nid=0
        # order conditions: (bi=0, side0/1, out) first maybe
        conds_list=[]
        for bi in B_idx:
            for out in B_idx:
                for side in (0,1):
                    conds_list.append((bi,out,side))
        for uvec in itertools.product(range(3), repeat=len(B_idx)):
            ucoeff={B_idx[pos]:uvec[pos] for pos in range(len(B_idx))}
            clause=[]; auto_fail=False
            for bi,out,side in conds_list:
                delta=1 if bi==out else 0
                terms=[]
                for j in B_idx:
                    if not ucoeff[j]: continue
                    prod=pc(j,bi,out) if side==0 else pc(bi,j,out)
                    if prod==F.const(0): continue
                    terms.append(F.scale(ucoeff[j], prod))
                val=sum_list(terms) if terms else F.const(0)
                diff=F.add(val, F.neg(F.const(delta)))
                aut,lits=F.nonzero_lits(diff)
                if aut:
                    auto_fail=True; break
                clause.extend(lits)
            if auto_fail: continue
            if not clause: F.B.add([])
            else: F.B.add(clause)
            nid+=1
        if verbose: print(f'  strict ids {nid} vars {F.B.nv} clauses {len(F.B.clauses)}',flush=True)
    return F,blocks,C,phi

def solve(b,c,m,n,strict=True,solver='cadical195',verbose=True):
    t0=time.time()
    F,blocks,C,phi=build(b,c,m,n,strict=strict,verbose=verbose)
    with Solver(name=solver, bootstrap_with=F.B.clauses) as S:
        res=S.solve(); model=S.get_model() if res else None
    dt=time.time()-t0
    if verbose: print(f'  b,c,m,n={b},{c},{m},{n} result {"SAT" if res else "UNSAT"} time {dt:.2f}s',flush=True)
    if not res: return False,None,None,dt,blocks
    truth={abs(x):(x>0) for x in model}
    def bv(x): return int(x) if isconst(x) else (1 if truth[x] else 0)
    def tv(p): return bv(p[0])+2*bv(p[1])
    d=len(blocks)
    tab=[[[0]*d for _ in range(d)] for _ in range(d)]
    e_idx=0; f_idx=1+(b-1)+m+n
    L=[x[1] for x in blocks]; R=[x[2] for x in blocks]
    for i in range(d):
        for j in range(d):
            for k in range(d):
                if (i,j,k) in C: tab[i][j][k]=tv(C[(i,j,k)])
                else:
                    if i==e_idx: val=1 if (L[j]==0 and k==j) else 0
                    elif j==e_idx: val=1 if (R[i]==0 and k==i) else 0
                    elif i==f_idx: val=1 if (L[j]==1 and k==j) else 0
                    elif j==f_idx: val=1 if (R[i]==1 and k==i) else 0
                    else: val=0
                    tab[i][j][k]=val
    ph={k:tv(phi[k]) for k in phi}
    return True,tab,ph,dt,blocks

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--b',type=int,required=True); ap.add_argument('--c',type=int,required=True)
    ap.add_argument('--m',type=int,required=True); ap.add_argument('--n',type=int,required=True)
    ap.add_argument('--no-strict',action='store_true')
    ap.add_argument('--solver',default='cadical195')
    ap.add_argument('--out',default=None)
    args=ap.parse_args()
    sat,tab,ph,dt,blocks=solve(args.b,args.c,args.m,args.n,strict=not args.no_strict,solver=args.solver)
    if sat and args.out:
        json.dump({'b':args.b,'c':args.c,'m':args.m,'n':args.n,'blocks':blocks,'table':tab,'phi':ph},open(args.out,'w'))
        print('saved',args.out)
