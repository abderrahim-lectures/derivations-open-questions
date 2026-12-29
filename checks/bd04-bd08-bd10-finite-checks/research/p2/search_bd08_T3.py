import sys, itertools, json
sys.path.insert(0,'research/p2')
from finite_lie_utils import mat_mul, mat_sub, comm, eye
from search_bd08_M2 import is_nilpotent

def upper_basis(n):
    B=[]
    for i in range(n):
        for j in range(i,n):
            M=[[0]*n for _ in range(n)]; M[i][j]=1; B.append(tuple(map(tuple,M)))
    return B
def all_span_upper(basis,p,n):
    els=[tuple(tuple(0 for _ in range(n)) for _ in range(n))]
    for b in basis:
        new=[]
        for e in els:
            for c in range(1,p):
                M=tuple(tuple((e[i][j]+c*b[i][j])%p for j in range(n)) for i in range(n))
                new.append(M)
        els+=new
    return els
def triple_comm(T,B,A,p): return comm(comm(T,B,p),A,p)
def search_T(n,p,verbose=True):
    basis=upper_basis(n)
    elts=all_span_upper(basis,p,n)
    sols=[]
    for A in elts:
        for B in elts:
            C=comm(A,B,p)
            scalar=all(C[i][j]==0 for i in range(n) for j in range(n) if i!=j) and all(C[i][i]==C[0][0] for i in range(n))
            if scalar: continue
            if all(all(x==0 for x in row) for row in A) or all(all(x==0 for x in row) for row in B): continue
            ok=True
            for T in elts:
                if not is_nilpotent(triple_comm(T,B,A,p),p): ok=False; break
            if ok: sols.append((A,B,C))
    if verbose: print(f'T_{n}(F_{p}): |ring|={len(elts)}, noncommuting nonzero pairs with [[T,B],A] nilpotent all T: {len(sols)}')
    return sols,elts

if __name__=='__main__':
    for n,p in [(2,2),(2,3),(3,2),(3,3)]:
        sols,_=search_T(n,p)
        if sols: print(' first:',sols[0])
