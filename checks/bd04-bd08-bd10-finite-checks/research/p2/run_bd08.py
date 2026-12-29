"""Exact tests for BD-08: base example, full matrix searches, triangular examples."""
import sys, json, random
sys.path.insert(0,'research/p2')
from finite_lie_utils import *
from search_bd08_M2 import search, is_nilpotent, all_mats
from search_bd08_T3 import search_T, upper_basis, all_span_upper

def mat_add(A,B,p): return tuple(tuple((A[i][j]+B[i][j])%p for j in range(len(A[0]))) for i in range(len(A)))
def base_type(A,B,p,n,allow_swap=True):
    def proportional(M,Y):
        for i in range(n):
            for j in range(n):
                if Y[i][j]:
                    alpha=M[i][j]*pow(Y[i][j],p-2,p)%p
                    return alpha!=0 and all(M[a][b]%p==alpha*Y[a][b]%p for a in range(n) for b in range(n))
        return all(all(x==0 for x in row) for row in M)
    def check(AA,BB):
        for c in range(1,p):
            for d in range(1,p):
                X=tuple(tuple(c*AA[i][j]%p for j in range(n)) for i in range(n))
                Y=tuple(tuple(d*BB[i][j]%p for j in range(n)) for i in range(n))
                if all(all(v==0 for v in row) for row in mat_mul(Y,Y,p)) and \
                   all(all(v==0 for v in row) for row in mat_mul(Y,X,p)) and \
                   proportional(mat_mul(X,Y,p),Y):
                    return True
        return False
    for a in range(p):
        for b in range(p):
            AA=mat_add(A,tuple(tuple((a if i==j else 0) for j in range(n)) for i in range(n)),p)
            BB=mat_add(B,tuple(tuple((b if i==j else 0) for j in range(n)) for i in range(n)),p)
            if check(AA,BB): return True
    if allow_swap: return base_type(B,A,p,n,False)
    return False

print('=== BD-08: re-check base example A=E11, B=E12 ===')
print('For any n>=2 and any T in M_n, X=[[T,B],A] has only possible nonzero entries in row 1,')
print('columns 2..n: X=(t22-t11)E12 + sum_{j=3}^n t2j E1j. Hence X^2=0 (so X^3=0).')
for n in [2,3,4]:
    # exhaustive over F_2, n=2,3; n=4 checked in Lean native code
    if n<=3:
        A=tuple(tuple(1 if i==0 and j==0 else 0 for j in range(n)) for i in range(n))
        B=tuple(tuple(1 if i==0 and j==1 else 0 for j in range(n)) for i in range(n))
        ok=True
        for T in all_mats(n,2):
            X=comm(comm(T,B,2),A,2)
            X2=mat_mul(X,X,2)
            if any(X2[i][j] for i in range(n) for j in range(n)): ok=False; break
        print(f'  n={n}: exhaustive over all {2**(n*n)} matrices T in M_{n}(F_2): X^2=0 -> {ok}')
    else:
        print(f'  n={n}: checked exhaustively over all 65536 matrices in M_4(F_2) by research/p2/Lean/p2_finite_checks.lean (checkBase4 = true)')

print('\n=== BD-08: full matrix exhaustive searches ===')
for n,p in [(2,2),(2,3)]:
    sols=search(n,p)
    bt=sum(1 for A,B,C,sc in sols if base_type(A,B,p,n))
    print(f'M_{n}(F_{p}): noncommuting nonzero ordered pairs with [[T,B],A] nilpotent for all T: {len(sols)}; base-type after scalar shifts/scales/optional swap: {bt}; non-base: {len(sols)-bt}')
# M3 F2 from C++ output
sols3=[]
for line in open('research/p2/m3f2_solutions.txt'):
    a,b=map(int,line.split())
    decode=lambda v: tuple(tuple((v>>(i*3+j))&1 for j in range(3)) for i in range(3))
    sols3.append((decode(a),decode(b)))
bt=sum(1 for A,B in sols3 if base_type(A,B,2,3))
print(f'M_3(F_2): noncommuting nonzero ordered pairs with image all nilpotent (C++ exhaustive): {len(sols3)}; base-type: {bt}; non-base: {len(sols3)-bt}')

print('\n=== BD-08: upper triangular T_n(F) ===')
for n,p in [(2,2),(2,3)]:
    sols,elts=search_T(n,p)
    bt=sum(1 for A,B,C in sols if base_type(A,B,p,n))
    print(f'T_{n}(F_{p}): |T_n|={len(elts)}; noncommuting nonzero ordered pairs with [[T,B],A] nilpotent for all T in T_n: {len(sols)}; base-type: {bt}; non-base: {len(sols)-bt}')

print('\n=== BD-08: explicit new example in upper triangular T_2(F_3) (works over any field) ===')
print('A=E11=[[1,0],[0,0]], B=E11+E12=[[1,1],[0,0]]. d=ad_B, g=ad_A.')
print('For T=[[x,y],[0,z]]:')
print('  d(T)=[T,B]=(x-y-z)E12')
print('  g(T)=[T,A]=-y E12')
print('  d(g(T))=y E12, g(d(T))=-(x-y-z)E12; both square zero.')
print('Noncommuting: g(d(E11))=-E12 != 0 = d(g(E11)).')
print('Not base-type under scalar shifts/scales/swap: for all a,b in F_3,')
print('  (A+aI)^2 != 0 and (B+bI)^2 != 0 (checked by Lean: bd08_t2_neither_shift_nilpotent).')
print('In fact every derivation of T_2(F) is inner and maps T_2 into the square-zero radical F E12,')
print('so every pair of derivations of T_2 has nilpotent product range.')
