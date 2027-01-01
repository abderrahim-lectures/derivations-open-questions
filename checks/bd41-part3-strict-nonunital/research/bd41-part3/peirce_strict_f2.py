"""Exact Peirce-decomposition CNF search over F_2 for nonlocal unital A of
dimension 7 with a character chi, phi(1)=0, and strict B=ker chi (dim 6).

Blocks for A = eAe + eAf + fAe + fAf, e,f orthogonal idempotents summing to 1:
  e (dim1, chi0), B' (dim b-1, chi0), M (dim m, chi0), N (dim n, chi0),
  f (dim1, chi1), J (dim c-1, chi0).
b+c+m+n=7, b,c>=1, m,n>=0.  B=ker chi has basis e,B',M,N,J (dim6).
Product of two B basis elements stays in B (coefficient of f forced 0).
"""
import sys, time, json, itertools, argparse
from collections import Counter
from filtered_strict_f2 import Builder

def build(b,c,m,n, strict=True, verbose=True):
    assert b>=1 and c>=1 and m>=0 and n>=0 and b+c+m+n==7
    blocks=[]  # list of (name, L, R)
    blocks.append(('e',0,0))
    for _ in range(b-1): blocks.append(('B',0,0))
    for _ in range(m): blocks.append(('M',0,1))
    for _ in range(n): blocks.append(('N',1,0))
    blocks.append(('f',1,1))
    for _ in range(c-1): blocks.append(('J',1,1))
    d=len(blocks); assert d==7
    e_idx=0; f_idx=1+(b-1)+m+n
    L=[x[1] for x in blocks]; R=[x[2] for x in blocks]; names=[x[0] for x in blocks]
    B_idx=[i for i in range(d) if i!=f_idx]
    # structure variables for products i,j neither e nor f
    idx={}; nv=0
    for i in range(d):
        if i in (e_idx,f_idx): continue
        for j in range(d):
            if j in (e_idx,f_idx): continue
            if R[i]!=L[j]: continue
            for k in range(d):
                if k==f_idx: continue   # B is an ideal, no f coordinate
                if L[k]==L[i] and R[k]==R[j]:
                    nv+=1; idx[(i,j,k)]=nv
    Bld=Builder(); Bld.nv=nv
    # phi vars on B basis
    phi={i: Bld.newvar() for i in B_idx}
    def pc(i,j,k):
        # constants involving e or f by Peirce identities
        if i==e_idx:
            # e*x = x if L[x]==0 else 0
            if L[j]==0: return (True, 1 if k==j else 0)
            return (True,0)
        if j==e_idx:
            if R[i]==0: return (True, 1 if k==i else 0)
            return (True,0)
        if i==f_idx:
            if L[j]==1: return (True, 1 if k==j else 0)
            return (True,0)
        if j==f_idx:
            if R[i]==1: return (True, 1 if k==i else 0)
            return (True,0)
        key=(i,j,k)
        if key in idx: return (False, idx[key])
        return (True,0)
    def term(a,bb):
        ca,va=a; cb,vb=bb
        if ca and cb: return ('const', int(va and vb))
        if ca: return ('const',0) if not va else bb
        if cb: return ('const',0) if not vb else a
        return ('var', Bld.AND(va,vb))
    def collect(ts):
        c0=0; lits=[]
        for kind,val in ts:
            if kind=='const': c0^=val
            else: lits.append(val)
        return lits,c0
    # associativity
    neq=0
    for i in range(d):
        for j in range(d):
            for l in range(d):
                for out in range(d):
                    Ls=[]; Rs=[]
                    for t in range(d):
                        Ls.append(term(pc(i,j,t),pc(t,l,out)))
                        Rs.append(term(pc(j,l,t),pc(i,t,out)))
                    lL,cL=collect(Ls); lR,cR=collect(Rs)
                    Bld.add_xor(lL+lR, cL^cR)
                    neq+=1
    if verbose: print(f'  assoc eq {neq} vars {Bld.nv} clauses {len(Bld.clauses)}',flush=True)
    # condition phi(a)=1 => a^2 != 0 for all a in B=F2^6
    for avec in itertools.product([0,1], repeat=len(B_idx)):
        coeff={B_idx[pos]:avec[pos] for pos in range(len(B_idx))}
        phivars=[phi[i] for i in B_idx if coeff[i]]
        pv=Bld.xor_var(phivars)
        if pv is None: continue
        sq_lits=[]; sq_auto=False
        for out in B_idx:  # a^2 lies in B
            ts=[]
            for i in B_idx:
                if not coeff[i]: continue
                for j in B_idx:
                    if not coeff[j]: continue
                    ts.append(term(pc(i,j,out),('const',1)))
            lits,c0=collect(ts)
            if not lits:
                if c0: sq_auto=True; break
            else:
                v=Bld.xor_var(lits)
                sq_lits.append(-v if c0 else v)
        if sq_auto: continue
        if not sq_lits: Bld.add([-pv])
        else: Bld.add([-pv]+sq_lits)
    if verbose: print(f'  condition vars {Bld.nv} clauses {len(Bld.clauses)}',flush=True)
    # commutator condition on B pair
    comm_vars=[]
    for ai in range(len(B_idx)):
        i=B_idx[ai]
        for aj in range(ai+1,len(B_idx)):
            j=B_idx[aj]
            ts=[]
            for k in B_idx:
                c1=idx.get((i,j,k)); c2=idx.get((j,i,k))
                # constants possible? i,j not e/f so pc var or zero; C products involve e/f? since i,j in B_idx could include e? B_idx includes e_idx=0 and excludes f; pair may include e -> pc constant via peirce; handle generally
                def getv(ii,jj,kk):
                    ca,va=pc(ii,jj,kk)
                    if ca: return (True,va)
                    return (False,va)
                ca,va=getv(i,j,k); cb,vb=getv(j,i,k)
                if ca and cb:
                    if va^vb:
                        # constant 1 difference -> phi([ei,ej]) has phi[k]
                        ts.append(phi[k])
                    continue
                if ca:
                    diff = vb if va else None
                    if va and vb:
                        # 1 - 0 =1 const; differentiate: if va=1,vb=var -> 1+vb = not vb? over F2 1 - vb = 1 + vb
                        # better handle uniformly below
                        pass
                # use general linear combination of pc terms
                # compute XOR of va block and vb block
                # build expression for c(i,j,k) - c(j,i,k)
                lits=[]; c0=0
                if ca: c0^=va
                else: lits.append(va)
                if cb: c0^=vb
                else: lits.append(vb)
                vdiff=Bld.xor_var(lits)
                if vdiff is None:
                    if c0: ts.append(phi[k])
                else:
                    if c0:
                        # value = vdiff xor 1; AND with phi: phi - phi*vdiff
                        ts.append(phi[k]); ts.append(Bld.AND(vdiff,phi[k]))
                    else:
                        ts.append(Bld.AND(vdiff,phi[k]))
            if not ts: continue
            pv=Bld.xor_var(ts)
            if pv is not None: comm_vars.append(pv)
    if comm_vars: Bld.add(comm_vars)
    else: Bld.add([])
    if verbose: print(f'  comm vars {Bld.nv} clauses {len(Bld.clauses)}',flush=True)
    # strict: no two-sided identity u in B
    if strict:
        nid=0
        for uvec in itertools.product([0,1], repeat=len(B_idx)):
            ucoeff={B_idx[pos]:uvec[pos] for pos in range(len(B_idx))}
            clause=[]; auto_fail=False
            for bi in B_idx:
                for out in B_idx:
                    delta=1 if bi==out else 0
                    for side in (0,1):
                        # value of (u * e_bi)_out or (e_bi * u)_out
                        terms=[]
                        for j in B_idx:
                            if not ucoeff[j]: continue
                            tup=pc(j,bi,out) if side==0 else pc(bi,j,out)
                            terms.append(tup)
                        lits=[val for ca,val in terms if not ca]
                        c0=0
                        for ca,val in terms:
                            if ca and val: c0^=1
                        v=Bld.xor_var(lits)
                        if v is None:
                            if (c0^delta)==1: auto_fail=True; break
                        else:
                            want=1^delta^c0
                            clause.append(v if want else -v)
                    if auto_fail: break
                if auto_fail: break
            if auto_fail: continue
            if not clause: Bld.add([])
            else: Bld.add(clause)
            nid+=1
        if verbose: print(f'  strict ids {nid} vars {Bld.nv} clauses {len(Bld.clauses)}',flush=True)
    return Bld,blocks,idx,phi

def solve(b,c,m,n,strict=True,solver='cadical195',verbose=True):
    from pysat.solvers import Solver
    t0=time.time()
    Bld,blocks,idx,phi=build(b,c,m,n,strict=strict,verbose=verbose)
    with Solver(name=solver, bootstrap_with=Bld.clauses) as S:
        res=S.solve(); model=S.get_model() if res else None
    dt=time.time()-t0
    if verbose: print(f'  b,c,m,n={b},{c},{m},{n} result {"SAT" if res else "UNSAT"} time {dt:.2f}s',flush=True)
    if not res: return False,None,None,dt,blocks
    truth={abs(x):(x>0) for x in model}
    d=len(blocks)
    tab=[[[0]*d for _ in range(d)] for _ in range(d)]
    # rebuild pc via saved? not saved; reconstruct using blocks/idx
    e_idx=0; f_idx=1+(b-1)+m+n
    L=[x[1] for x in blocks]; R=[x[2] for x in blocks]
    for i in range(d):
        for j in range(d):
            for k in range(d):
                if (i,j,k) in idx: tab[i][j][k]=1 if truth[idx[(i,j,k)]] else 0
                else:
                    # constant peirce product
                    if i==e_idx: val=1 if (L[j]==0 and k==j) else 0
                    elif j==e_idx: val=1 if (R[i]==0 and k==i) else 0
                    elif i==f_idx: val=1 if (L[j]==1 and k==j) else 0
                    elif j==f_idx: val=1 if (R[i]==1 and k==i) else 0
                    else: val=0
                    tab[i][j][k]=val
    ph={k:(1 if truth[phi[k]] else 0) for k in phi}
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
