# Exact arithmetic in F_4 = {0,1,w,w+1}, w^2 = w+1.
# Verifies Alt_3(F_4) is singular and maximal: every nonzero quadratic-form
# coset B+Alt_3 contains an invertible 3x3 matrix.
def add(a,b): return a^b
def mul(a,b):
    a0,a1=a&1,(a>>1)&1; b0,b1=b&1,(b>>1)&1
    c0=(a0*b0) ^ (a1*b1)       # w^2 = 1+w
    c1=(a0*b1) ^ (a1*b0) ^ (a1*b1)
    return c0 | (c1<<1)
INV=[0,1,3,2]  # 1^{-1}=1, w^{-1}=w+1=3, (w+1)^{-1}=w=2
def det(A):
    n=len(A); M=[row[:] for row in A]
    for c in range(n):
        pr=next((i for i in range(c,n) if M[i][c]!=0),None)
        if pr is None: return 0
        if pr!=c: M[c],M[pr]=M[pr],M[c]
        piv=M[c][c]; iv=INV[piv]
        for i in range(c+1,n):
            if M[i][c]:
                f=mul(M[i][c],iv)
                for j in range(c,n): M[i][j]=add(M[i][j],mul(f,M[c][j]))
    # diagonal already pivots; product unused for zero/nonzero, determinant nonzero iff all pivots nonzero
    return 1
n=3
Alts=[]
for mask in range(4**3):
    vals=[(mask>>(2*k))&3 for k in range(3)]
    A=[[0]*n for _ in range(n)]
    for k,(i,j) in enumerate([(0,1),(0,2),(1,2)]):
        A[i][j]=A[j][i]=vals[k]
    Alts.append(A)
assert all(det(A)==0 for A in Alts)
# Each coset modulo Alt has unique representative with lower triangle 0;
# coordinates: 3 diagonal + 3 upper = 6 over F4, total 4^6=4096.
bad=0
for code in range(4**6):
    vals=[(code>>(2*k))&3 for k in range(6)]
    B=[[0]*n for _ in range(n)]
    B[0][0],B[1][1],B[2][2]=vals[0],vals[1],vals[2]
    B[0][1],B[0][2],B[1][2]=vals[3],vals[4],vals[5]
    all_singular=True
    for A in Alts:
        C=[[add(B[i][j],A[i][j]) for j in range(n)] for i in range(n)]
        if det(C):
            all_singular=False; break
    if all_singular and any(vals):
        bad+=1
print("Alt_3(F_4): all 64 alternating matrices singular: YES")
print(f"Alt_3(F_4): nontrivial cosets B+Alt all singular: {bad} (0 => maximal)")
