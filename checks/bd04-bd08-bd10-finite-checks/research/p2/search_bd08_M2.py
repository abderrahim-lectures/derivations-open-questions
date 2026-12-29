import sys, itertools, json
sys.path.insert(0,'research/p2')
from finite_lie_utils import mat_mul, mat_sub, comm, eye

def mat_add(A,B,p): return tuple(tuple((A[i][j]+B[i][j])%p for j in range(len(A[0]))) for i in range(len(A)))
def mat_pow(A,k,p):
    n=len(A); R=eye(n)
    for _ in range(k): R=mat_mul(R,A,p)
    return R
def is_nilpotent(A,p):
    n=len(A); R=eye(n)
    for k in range(1,n+1):
        R=mat_mul(R,A,p)
        if all(R[i][j]==0 for i in range(n) for j in range(n)): return True
    return False

def all_mats(n,p):
    return [tuple(tuple(M[i*n+j] for j in range(n)) for i in range(n)) for M in itertools.product(range(p), repeat=n*n)]

def triple_comm(T,B,A,p):
    # [[T,B],A]
    return comm(comm(T,B,p),A,p)

def test_pair(A,B,n,p,allT):
    for T in allT:
        X=triple_comm(T,B,A,p)
        if not is_nilpotent(X,p): return False
    return True

def search(n,p):
    allT=all_mats(n,p)
    allM=allT
    sols=[]
    for A in allM:
        for B in allM:
            if test_pair(A,B,n,p,allT):
                # noncommuting derivations? [A,B] scalar? derivations commute iff [A,B] scalar
                C=comm(A,B,p)
                scalar=all(C[i][j]==0 for i in range(n) for j in range(n) if i!=j) and all(C[i][i]==C[0][0] for i in range(n))
                if not scalar and not all(A[i][j]==0 for i in range(n) for j in range(n)) and not all(B[i][j]==0 for i in range(n) for j in range(n)):
                    sols.append((A,B,C,scalar))
    print(f'M_{n}(F_{p}): noncommuting nonzero pairs with [[T,B],A] nilpotent all T: {len(sols)}')
    return sols

if __name__=='__main__':
    sols=search(2,2)
    print('--- M2 F2 sample first 20')
    for A,B,C,sc in sols[:20]:
        print('A',A,'B',B,'[A,B]',C)
