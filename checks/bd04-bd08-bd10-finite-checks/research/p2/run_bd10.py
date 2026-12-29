"""Exact tests for BD-10 on M_n(F_p) and subrings of M_2(F_p)."""
import sys, json
sys.path.insert(0,'research/p2')
from finite_lie_utils import basis_mats, nullspace, rank, comm, mat_mul
from test_bd10_matrices import lie_derivation_space
from search_bd08_M2 import all_mats
from subrings_bd10 import test_subrings
from collections import Counter

def sl2_derivation_dim(p=3):
    e=((0,1),(0,0)); f=((0,0),(1,0)); h=((1,0),(0,2))
    basis=[e,f,h]
    def crd(X): return [X[0][1], X[1][0], X[0][0]]  # a e + b f + c h = [[c,a],[b,-c]]
    br=[[crd(comm(basis[i],basis[j],p)) for j in range(3)] for i in range(3)]
    dim=3; eqs=[]
    for a in range(dim):
        for b in range(dim):
            for t in range(dim):
                row=[0]*(dim*dim)
                for k in range(dim): row[t*dim+k]=(row[t*dim+k]+br[a][b][k])%p
                # variable D_{i,j} index i*dim+j
                for i in range(dim):
                    row[i*dim+a]=(row[i*dim+a]-br[i][b][t])%p
                for j in range(dim):
                    row[j*dim+b]=(row[j*dim+b]-br[a][j][t])%p
                eqs.append(row)
    return dim, br, len(nullspace(eqs, dim*dim, p))

print('=== BD-10: full matrix algebras M_n(F_p) ===')
for n,p in [(2,2),(2,3),(2,5),(2,7),(3,2),(3,3),(3,5),(4,2),(4,3)]:
    res,*_=lie_derivation_space(basis_mats(n,p),p)
    print(json.dumps(res, separators=(',',':')))

print('\n=== BD-10: explicit extra Lie derivation of M_2(F_2) ===')
B=basis_mats(2,2)
res,sols,ders,inner,central,(mult,bracket,to_coords)=lie_derivation_space(B,2)
def flat(M): return [M[i][j] for i in range(4) for j in range(4)]
base=[flat(x) for x in inner+central]; r0=rank(base,2)
extra=None
for v in sols:
    if rank(base+[list(v)],2)>r0:
        extra=list(v); break
print('basis order [E11,E12,E21,E22]; D table rows output, cols input:')
print([extra[i*4:(i+1)*4] for i in range(4)])
def add2(A,B): return tuple(tuple((A[i][j]+B[i][j])%2 for j in range(2)) for i in range(2))
def mul2(A,B): return mat_mul(A,B,2)
def comm2(A,B): return comm(A,B,2)
def D2(X): return ((0,X[1][0]), (0,0))  # x21*E12
allm=all_mats(2,2)
add_ok=all(D2(add2(X,Y))==add2(D2(X),D2(Y)) for X in allm for Y in allm)
lie_ok=all(D2(comm2(X,Y))==add2(comm2(D2(X),Y),comm2(X,D2(Y))) for X in allm for Y in allm)
der_ok=all(D2(mul2(X,Y))==add2(mul2(D2(X),Y),mul2(X,D2(Y))) for X in allm for Y in allm)
print('D additive:',add_ok,'; D Lie derivation:',lie_ok,'; D derivation:',der_ok)
print('D(E21)=E12, D(other basis elements)=0; not inner+central by the rank test above.')

print('\n=== BD-10: Lie algebra sl_2(F_3) ===')
dim, br, dder = sl2_derivation_dim(3)
print('bracket table (basis e,f,h):',br)
print('dim Der(sl_2(F_3)) =', dder)

print('\n=== BD-10: subrings of M_2(F_p), exhaustive additive-subspace enumeration ===')
for p in [2,3,5]:
    out=test_subrings(2,p)
    dims=Counter(r['dim'] for r in out)
    nonzero_prime=[r for r in out if r['prime'] and r['dim']>0]
    bad=[r for r in out if not r['lie_in_der_plus_central']]
    print(f'F_{p}: total subrings={len(out)}, by dim={dict(sorted(dims.items()))}')
    print(f'F_{p}: nonzero prime subrings={len(nonzero_prime)}, commutative={sum(1 for r in nonzero_prime if r["commutative"])}, noncommutative={sum(1 for r in nonzero_prime if not r["commutative"])}')
    print(f'F_{p}: subrings failing LieDer=Der+Cent: {len(bad)}; dimensions={[r["dim"] for r in bad]}')
    for r in bad:
        print('  failure dim',r['dim'],'prime',r['prime'],'id',r['has_id'],'dimLie',r['dim_lie'],'dimDer',r['dim_der'],'dimCent',r['dim_central_maps'],'dimSum',r['dim_sum'])
