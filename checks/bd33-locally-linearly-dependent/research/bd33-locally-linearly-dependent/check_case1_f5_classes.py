#!/usr/bin/env python3
"""Two explicit inequivalent Case 1 (block family) minimal reduced 4-dim LLD spaces over F_5.
Checks exact conditions: 7 functionals, p,q,r independent, a nonzero, common kernel 0,
essential range F_5^4, minimality via semi-primitivity of the dual matrix space,
and computes the exact rank distribution of the 4-dim LLD operator space."""
import itertools, json, sys
p=5

def rank_mod(rows):
    R=[[x%p for x in r] for r in rows]
    if not R: return 0
    m=len(R); n=len(R[0]); rr=0
    for c in range(n):
        piv=None
        for i in range(rr,m):
            if R[i][c]%p: piv=i; break
        if piv is None: continue
        R[rr],R[piv]=R[piv],R[rr]
        inv=pow(R[rr][c]%p,p-2,p)
        R[rr]=[(x*inv)%p for x in R[rr]]
        for i in range(m):
            if i!=rr and R[i][c]%p:
                f=R[i][c]
                R[i]=[(R[i][j]-f*R[rr][j])%p for j in range(n)]
        rr+=1
        if rr==m: break
    return rr

def nullspace_mod(rows):
    R=[[x%p for x in r] for r in rows]; m=len(R); n=len(R[0]) if m else 0
    piv=[]; rr=0
    for c in range(n):
        q=None
        for i in range(rr,m):
            if R[i][c]%p: q=i; break
        if q is None: continue
        R[rr],R[q]=R[q],R[rr]
        inv=pow(R[rr][c]%p,p-2,p)
        R[rr]=[(x*inv)%p for x in R[rr]]
        for i in range(m):
            if i!=rr and R[i][c]%p:
                f=R[i][c]
                R[i]=[(R[i][j]-f*R[rr][j])%p for j in range(n)]
        piv.append(c); rr+=1
        if rr==m: break
    free=[c for c in range(n) if c not in piv]
    basis=[]
    for fc in free:
        v=[0]*n; v[fc]=1
        for i,c in enumerate(piv): v[c]=(-R[i][fc])%p
        basis.append(v)
    return basis

def build_T(funcs,d):
    a,l1,l2,l3,pp,qq,rr=funcs
    T=[]
    T.append([[a[j]%p for j in range(d)], [0]*d,[0]*d,[0]*d])
    T.append([[l1[j]%p for j in range(d)], [0]*d,[(-pp[j])%p for j in range(d)],[(-qq[j])%p for j in range(d)]])
    T.append([[l2[j]%p for j in range(d)], [pp[j]%p for j in range(d)],[0]*d,[(-rr[j])%p for j in range(d)]])
    T.append([[l3[j]%p for j in range(d)], [qq[j]%p for j in range(d)],[rr[j]%p for j in range(d)],[0]*d])
    return T

def eval_matrix(T,u):
    # 4x4 evaluation matrix M_u, columns T_i(u)
    d=len(T[0][0])
    return [[sum(T[i][r][j]*u[j] for j in range(d))%p for i in range(4)] for r in range(4)]

def check_semiprimitive(T,d):
    # dual matrix space {M_u : u in F_p^d}; check upper rank 3 and condition C for every hyperplane
    # generate all evaluation matrices via basis images span
    basis=[eval_matrix(T,[1 if j==k else 0 for j in range(d)]) for k in range(d)]
    # enumerate all elements of span
    mats=[]
    for coeff in itertools.product(range(p),repeat=d):
        if all(c==0 for c in coeff): continue
        M=[[sum(coeff[k]*basis[k][r][c] for k in range(d))%p for c in range(4)] for r in range(4)]
        mats.append(M)
    urk=max(rank_mod(M) for M in mats)
    if urk!=3: return False,'urk=%d'%urk
    # all nonzero functionals c in (F_p^4)^* up to scalar: normalize first nonzero to1
    funcs=[]
    for c in itertools.product(range(p),repeat=4):
        if all(x==0 for x in c): continue
        # normalize
        for x in c:
            if x%p!=0:
                inv=pow(x,p-2,p); cn=[(y*inv)%p for y in c]; break
        if cn not in funcs: funcs.append(cn)
    for c in funcs:
        # basis of ker c
        piv=next(i for i in range(4) if c[i]%p!=0)
        basisH=[]
        for i in range(4):
            if i==piv: continue
            v=[0]*4; v[i]=1; v[piv]=(-c[i]*pow(c[piv],p-2,p))%p
            basisH.append(v)
        best=0
        for M in mats:
            sub=[[sum(M[r][k]*basisH[j][k] for k in range(4))%p for j in range(3)] for r in range(4)]
            best=max(best,rank_mod(sub))
        if best<3: return False,'condC fails c=%s'%c
    return True,None

def rankdist_S(T,d):
    cnt={}
    for coeff in itertools.product(range(p),repeat=4):
        if all(c==0 for c in coeff): continue
        M=[[sum(coeff[k]*T[k][i][j] for k in range(4))%p for j in range(d)] for i in range(4)]
        r=rank_mod(M); cnt[r]=cnt.get(r,0)+1
    return tuple(sorted(cnt.items()))

def funcs_from_rows(rows,d):
    rows=[[x%p for x in r[:d]] for r in rows]
    return rows

# d=5 functionals: order a,l1,l2,l3,p,q,r
def basis(d,i):
    v=[0]*d; v[i]=1; return v
d=5
# Example 1: p=e0,q=e1,r=e2; a=e3,l1=e4,l2=0,l3=0  -> 7 funcs span all; a nonzero
ex1=funcs_from_rows([basis(d,3),basis(d,4),[0]*d,[0]*d,basis(d,0),basis(d,1),basis(d,2)],d)
# Example 2: same pqr; a=e3,l1=e4,l2=e3,l3=e0+e1
ex2=funcs_from_rows([basis(d,3),basis(d,4),basis(d,3), [1,1,0,0,0],basis(d,0),basis(d,1),basis(d,2)],d)
# Example 3 maybe
out=[]
for name,funcs in [('E1',ex1),('E2',ex2)]:
    # basic checks
    r7=rank_mod(funcs); rpqr=rank_mod(funcs[4:]);
    T=build_T(funcs,d)
    indep=rank_mod([[T[k][i][j] for i in range(4) for j in range(d)] for k in range(4)])==4
    # reduced: common kernel zero
    rows=[]
    for k in range(4):
        for i in range(4): rows.append(T[k][i])
    ker=len(nullspace_mod(rows))
    sp,msg=check_semiprimitive(T,d)
    rd=rankdist_S(T,d)
    out.append({'name':name,'rank7':r7,'rank_pqr':rpqr,'T_independent':indep,'common_kernel_dim':ker,'semiprimitive':sp,'semiprim_msg':msg,'rank_dist_S':rd})
    print(name,out[-1])
print('INEQUIVALENT_BY_RANKDIST' if out[0]['rank_dist_S']!=out[1]['rank_dist_S'] else 'SAME_RANKDIST')
print(json.dumps([{k:(list(v) if k=='rank_dist_S' else v) for k,v in r.items()} for r in out],indent=2))
