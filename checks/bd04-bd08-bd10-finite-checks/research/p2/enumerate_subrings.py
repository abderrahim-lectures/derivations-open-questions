import sys, itertools, json
sys.path.insert(0,'research/p2')
from finite_lie_utils import *

def list_subspaces(n,p):
    """All F_p-subspaces of F_p^n as tuples of basis vectors (unique RREF rows)."""
    res=[]
    # choose pivot columns subset
    for k in range(n+1):
        for piv in itertools.combinations(range(n),k):
            nonpiv=[c for c in range(n) if c not in piv]
            # for row i pivot piv[i], entries in nonpivot columns > piv[i] arbitrary
            free_slots=[]
            for i in range(k):
                for c in nonpiv:
                    if c>piv[i]:
                        free_slots.append((i,c))
            for vals in itertools.product(range(p), repeat=len(free_slots)):
                rows=[[0]*n for _ in range(k)]
                for i,c in enumerate(piv): rows[i][c]=1
                for (i,c),v in zip(free_slots,vals): rows[i][c]=v
                res.append(tuple(tuple(r) for r in rows))
    return res

def mat_from_vec(v,n):
    return tuple(tuple(v[i*n+j] for j in range(n)) for i in range(n))
def vec_from_mat(M,n): return tuple(M[i][j] for i in range(n) for j in range(n))
def span_els(basis,p,n):
    # basis list of vectors length n (coordinate vectors) -> list of element vectors
    els=[tuple([0]*n)]
    for b in basis:
        els += [tuple((e[i]+c*b[i])%p for i in range(n)) for e in els[:] for c in range(1,p)]
    return els
# simpler full span
def all_span(basis,p):
    res=[tuple([0]*len(basis[0]))] if basis else [tuple()]
    for b in basis:
        res=res+[tuple((x[i]+c*b[i])%p for i in range(len(b))) for x in res for c in range(1,p)]
    return res

def subring_test(n,p):
    V=[(i,j) for i in range(n) for j in range(n)]
    # map vector to matrix
    def tom(v): return tuple(tuple(v[i*n+j] for j in range(n)) for i in range(n))
    subs=list_subspaces(n*n,p)
    subrings=[]
    for basis in subs:
        # check closure under multiplication for basis elements
        ok=True
        for a in basis:
            A=tom(a)
            for b in basis:
                B=tom(b)
                P=mat_mul(A,B,p)
                # check P in span of basis: solve linear system
                # use rank trick: express via Gaussian
                pv=[P[i][j] for i in range(n) for j in range(n)]
                # check if pv in span basis: rank basis == rank basis+pv
                if rank([list(x) for x in basis]+[list(pv)],p)!=len(basis):
                    ok=False; break
            if not ok: break
        if ok: subrings.append(basis)
    return subrings

if __name__=='__main__':
    for p in [2,3]:
        S=subring_test(2,p)
        from collections import Counter
        print('F_%d subrings of M_2: count=%d by dim=%s'%(p,len(S),dict(Counter(len(b) for b in S))))
