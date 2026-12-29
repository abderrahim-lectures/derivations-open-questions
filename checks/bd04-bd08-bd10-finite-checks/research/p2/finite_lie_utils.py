"""Exact finite-field linear algebra helpers for P2 tests."""
def mat_mul(A,B,p):
    n=len(A); m=len(B[0]); k=len(B)
    return tuple(tuple(sum(A[i][t]*B[t][j] for t in range(k))%p for j in range(m)) for i in range(n))
def mat_sub(A,B,p): return tuple(tuple((A[i][j]-B[i][j])%p for j in range(len(A[0]))) for i in range(len(A)))
def comm(A,B,p): return mat_sub(mat_mul(A,B,p),mat_mul(B,A,p),p)
def eye(n): return tuple(tuple(1 if i==j else 0 for j in range(n)) for i in range(n))
def basis_mats(n,p):
    res=[]
    for i in range(n):
        for j in range(n):
            M=[[0]*n for _ in range(n)]; M[i][j]=1; res.append(tuple(map(tuple,M)))
    return res

def nullspace(eqs, nvars, p):
    M=[[x%p for x in row] for row in eqs]
    rows=len(M); cols=nvars; piv=[]; r=0
    for c in range(cols):
        pr=None
        for i in range(r,rows):
            if M[i][c]:
                pr=i; break
        if pr is None: continue
        M[r],M[pr]=M[pr],M[r]
        inv=pow(M[r][c],p-2,p)
        M[r]=[(x*inv)%p for x in M[r]]
        for i in range(rows):
            if i!=r and M[i][c]:
                f=M[i][c]
                M[i]=[(M[i][j]-f*M[r][j])%p for j in range(cols)]
        piv.append(c); r+=1
        if r==rows: break
    free=[c for c in range(cols) if c not in piv]
    basis=[]
    for f in free:
        vec=[0]*cols; vec[f]=1
        for i,c in enumerate(piv):
            vec[c]=(-M[i][f])%p
        basis.append(vec)
    return basis

def rank(vecs, p):
    if not vecs: return 0
    M=[[x%p for x in v] for v in vecs]
    R=len(M); C=len(M[0]); r=0
    for c in range(C):
        pr=None
        for i in range(r,R):
            if M[i][c]: pr=i; break
        if pr is None: continue
        M[r],M[pr]=M[pr],M[r]
        inv=pow(M[r][c],p-2,p)
        M[r]=[(x*inv)%p for x in M[r]]
        for i in range(R):
            if i!=r and M[i][c]:
                f=M[i][c]
                M[i]=[(M[i][j]-f*M[r][j])%p for j in range(C)]
        r+=1
    return r
