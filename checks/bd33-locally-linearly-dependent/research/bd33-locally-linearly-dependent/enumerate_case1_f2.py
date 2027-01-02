#!/usr/bin/env python3
"""Exact enumeration over F_2 of the block ('Case 1') subspaces of
E = {[[a,L],[0,A]] : a in F2, L in F2^{1x3}, A in Mata_3(F2)} subset Mat_4(F2),
dim E = 7.  Checks: projection onto Mata_3 has dimension 3, reduced,
upper-rank 3, semi-primitive (conditions A,B,C).  Pure deterministic bit arithmetic."""
import itertools, json, sys

# Coordinates in E: (a, L1,L2,L3, p,q,r), A = [[0,p,q],[-p,0,r],[-q,-r,0]]
# Basis matrices E_0..E_6 (4x4 over F2), rows x cols.
def basis_mat(i):
    M=[[0]*4 for _ in range(4)]
    if i==0: M[0][0]=1
    elif i in (1,2,3): M[0][i]=1   # L1..L3
    elif i==4: M[1][2]=1; M[2][1]=1  # p: A12=A21=1 in char2 (= -1)
    elif i==5: M[1][3]=1; M[3][1]=1  # q
    elif i==6: M[2][3]=1; M[3][2]=1  # r
    return M
BAS=[basis_mat(i) for i in range(7)]

def mat_from_coords(c):
    M=[[0]*4 for _ in range(4)]
    for i in range(7):
        if c[i]&1:
            B=BAS[i]
            for x in range(4):
                for y in range(4): M[x][y]^=B[x][y]
    return M

def rank_f2(rows):
    R=[r[:] for r in rows]; m=len(R)
    if m==0: return 0
    n=len(R[0]); rr=0
    for c in range(n):
        piv=None
        for i in range(rr,m):
            if R[i][c]&1: piv=i; break
        if piv is None: continue
        R[rr],R[piv]=R[piv],R[rr]
        for i in range(m):
            if i!=rr and (R[i][c]&1):
                R[i]=[R[i][j]^R[rr][j] for j in range(n)]
        rr+=1
        if rr==m: break
    return rr

def rref_basis_rows(mat):
    # NOT used for subspace enum; we enumerate RREF matrices directly
    pass

def all_subspaces_dim_7(k):
    """Yield list of RREF rows (k x 7) spanning each k-dim subspace of F2^7 exactly once."""
    # pivot positions p1<...<pk; each row i has 1 at pi, zeros left of pi and in other pivot cols.
    for pivots in itertools.combinations(range(7),k):
        # free positions for row i: columns > pi not in pivots
        row_free=[]
        for i,p in enumerate(pivots):
            row_free.append([c for c in range(p+1,7) if c not in pivots])
        # assign bits
        bits_counts=[len(f) for f in row_free]
        total=sum(bits_counts)
        for mask in range(1<<total):
            rows=[]; pos=0
            for i,p in enumerate(pivots):
                row=[0]*7; row[p]=1
                for c in row_free[i]:
                    row[c]=(mask>>pos)&1; pos+=1
                rows.append(row)
            yield rows

def subspace_conditions(rows):
    k=len(rows)
    # coordinates of all nonzero elements
    elems=[]
    for coeff in itertools.product([0,1],repeat=k):
        if any(coeff):
            c=[0]*7
            for t in range(k):
                if coeff[t]:
                    for j in range(7): c[j]^=rows[t][j]
            elems.append(c)
    # projection onto coords 4,5,6 (p,q,r) has dim 3
    proj=rank_f2([[e[4],e[5],e[6]] for e in elems])
    if proj!=3: return None
    mats=[mat_from_coords(c) for c in elems]
    # upper rank 3: all ranks <=3 (automatic in E) and some rank 3
    ranks=[rank_f2(M) for M in mats]
    urk=max(ranks)
    if urk!=3: return None
    # reduced: common kernel 0 and column span all F2^4
    stacked=[]
    for M in mats: stacked.extend(M)
    ker_dim=4-rank_f2(stacked)
    cols=[]
    for M in mats:
        for j in range(4): cols.append([M[i][j] for i in range(4)])
    col_dim=rank_f2(cols)
    if ker_dim!=0 or col_dim!=4: return None
    # semi-primitive condition (C): for every nonzero functional c in (F2^4)^*
    # the restriction of S to hyperplane ker(c) has upper rank <=2.
    # Equivalently for every nonzero c, every M in S has rank of M restricted to ker c <=2.
    # A basis of ker c; compute rank of 4x3 matrix columns basis.
    for c in itertools.product([0,1],repeat=4):
        if not any(c): continue
        # find basis of hyperplane c.x=0
        piv=next(i for i in range(4) if c[i])
        basis=[]
        for i in range(4):
            if i==piv: continue
            v=[0]*4; v[i]=1; v[piv]=c[i]  # c.piv=1 so c.v = c[i]+c[i]=0 over F2
            basis.append(v)
        best=0
        for M in mats:
            sub=[[sum(M[r][k]*basis[j][k] for k in range(4))&1 for j in range(3)] for r in range(4)]
            best=max(best,rank_f2(sub))
        # condition (C): NO hyperplane has upper rank < 3
        if best<3:
            return None
    return {'dim':k,'ranks':{r:ranks.count(r) for r in sorted(set(ranks))}}

def main():
    summary=[]; ok=True
    for k in range(1,8):
        cnt_total=0; cnt_qual=0; sigs={}
        for rows in all_subspaces_dim_7(k):
            cnt_total+=1
            info=subspace_conditions(rows)
            if info:
                cnt_qual+=1
                sig=(info['dim'],tuple(sorted(info['ranks'].items())))
                sigs[sig]=sigs.get(sig,0)+1
        summary.append({'dim':k,'total_subspaces':cnt_total,'qualified':cnt_qual,
                        'rank_signatures':{str(s):v for s,v in sigs.items()}})
        print('dim',k,'total',cnt_total,'qualified',cnt_qual)
    print(json.dumps(summary,indent=2))
    return 0
if __name__=='__main__': sys.exit(main())
