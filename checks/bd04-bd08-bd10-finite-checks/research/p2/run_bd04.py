"""Exact tests for BD-04 / Bresar 2004 Theorem 4.2(ii) on M_k(F_p)."""
import sys, json
sys.path.insert(0,'research/p2')
from commuting_traces_general import test, build_constraints_reduced, build_decomposition_basis_reduced, monomial_set_fast
from finite_lie_utils import rank, nullspace
from sparse_gf import sparse_rank

print('=== BD-04: dimension of commuting traces vs decomposition subspace S in W_n ===')
print('k=matrix size, p=field char, n=additivity degree; dim_commuting=dim C, dim_decomposition=dim S')
tests=[(2,2,2),(2,2,3),(2,3,2),(2,3,3),(2,5,2),(2,5,3),(2,7,2),(2,7,3),(2,5,4),(2,7,4),(2,11,3),
       (3,2,2),(3,2,3),(3,3,2),(3,3,3),(3,5,2),(3,5,3),(3,7,2),(3,7,3),(3,11,3),(3,13,3),(2,13,3)]
for k,p,n in tests:
    r,_,_,_,_=test(k,p,n,verbose=False)
    flag='ALL_DECOMPOSE' if r['all_commuting_decompose'] else 'FAILS'
    hyp='char>n' if p>n else 'char<=n (outside Thm 4.2 char hypothesis)'
    print(f'M_{k}(F_{p}), n={n}, {hyp}: dimC={r["dim_commuting"]}, dimS={r["dim_decomposition"]}, {flag}')

print('\n=== BD-04: explicit failure outside char>n, M_2(F_3), n=3 ===')
k,p,n=2,3,3
rows,numvars,A,Aidx=build_constraints_reduced(k,p,n)
dense=[]
for row in rows:
    v=[0]*numvars
    for c,val in row.items(): v[c]=val
    dense.append(v)
sols=nullspace(dense,numvars,p)
dec=build_decomposition_basis_reduced(k,p,n); rdec=rank(dec,p)
base=[list(x) for x in dec]; extra=None
for v in sols:
    if rank(base+[v],p)>rdec:
        extra=v; break
varnames=['x11','x12','x21','x22']
def monstr(alpha):
    parts=[]
    for vv,e in zip(varnames,alpha):
        if e: parts.append(vv+('' if e==1 else '^'+str(e)))
    return '*'.join(parts) if parts else '1'
print('dim ambient W_3 =',numvars,'dim C =',len(sols),'dim S =',rdec)
print('one t in C \\ S:')
for ai,alpha in enumerate(A):
    block=extra[ai*k*k:(ai+1)*k*k]
    for idx,val in enumerate(block):
        if val:
            r=idx//k; s=idx%k
            print(f'  t_{r+1}{s+1} += {val} * {monstr(alpha)}')
print('In matrix terms t(X)=X-x22 I. It is the trace of the trilinear map')
print('  M(a,b,c) = Hadamard(a,b,c) - (a22*b22*c22) I  over F_3,')
print('and commutes with X for all X in M_2(F_3), but lies outside S.')

print('\n=== BD-04: explicit failure outside char>n, M_2(F_2), n=2 ===')
k,p,n=2,2,2
rows,numvars,A,Aidx=build_constraints_reduced(k,p,n)
dense=[]
for row in rows:
    v=[0]*numvars
    for c,val in row.items(): v[c]=val
    dense.append(v)
sols=nullspace(dense,numvars,p)
dec=build_decomposition_basis_reduced(k,p,n); rdec=rank(dec,p)
base=[list(x) for x in dec]; extra=None
for v in sols:
    if rank(base+[v],p)>rdec:
        extra=v; break
print('dim ambient W_2 =',numvars,'dim C =',len(sols),'dim S =',rdec)
for ai,alpha in enumerate(A):
    block=extra[ai*k*k:(ai+1)*k*k]
    for idx,val in enumerate(block):
        if val:
            r=idx//k; s=idx%k
            print(f'  t_{r+1}{s+1} += {val} * {monstr(alpha)}')
print('In matrix terms over F_2: t(X)=X+x22 I; it commutes with X and is outside S.')
