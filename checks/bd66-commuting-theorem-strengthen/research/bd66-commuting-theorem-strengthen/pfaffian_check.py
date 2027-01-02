"""Exact sparse-polynomial verification of the Pfaffian-cofactor identity
for generic skew-symmetric matrices of size 2r (r=2,3 over F_3)."""
def p_add(a,b,p):
    r=dict(a)
    for e,c in b.items():
        v=(r.get(e,0)+c)%p
        if v: r[e]=v
        elif e in r: del r[e]
    return r
def p_scale(a,s,p):
    s%=p
    if s==0: return {}
    return {e:(c*s)%p for e,c in a.items() if (c*s)%p}
def p_mul(a,b,p):
    r={}
    for e1,c1 in a.items():
        for e2,c2 in b.items():
            e=tuple(x+y for x,y in zip(e1,e2))
            v=(r.get(e,0)+c1*c2)%p
            if v: r[e]=v
            elif e in r: del r[e]
    return r

def pfaffian(X, idxs, d, p):
    if not idxs: return {(0,)*d: 1}
    i=idxs[0]; rest=idxs[1:]; out={}
    for pos,j in enumerate(rest):
        sign = 1 if pos%2==0 else -1
        sub=[k for k in rest if k!=j]
        term=p_mul(X[i][j], pfaffian(X, sub, d, p), p)
        out=p_add(out, p_scale(term,sign,p), p)
    return out

def cofactor_matrix(X, m, d, p):
    P=[[{} for _ in range(m)] for _ in range(m)]
    pf=pfaffian(X, list(range(m)), d, p)
    for i in range(m):
        for j in range(i+1,m):
            sub=[k for k in range(m) if k!=i and k!=j]
            val=pfaffian(X, sub, d, p)
            sign = 1 if (i+j)%2==0 else -1
            ij=p_scale(val, sign, p)
            P[i][j]=ij
            P[j][i]=p_scale(ij,-1,p)
    return pf,P

def mat_mul_poly(A,B,p):
    m=len(A); R=[[{} for _ in range(m)] for _ in range(m)]
    for i in range(m):
        for j in range(m):
            acc={}
            for k in range(m):
                if A[i][k] and B[k][j]:
                    acc=p_add(acc,p_mul(A[i][k],B[k][j],p),p)
            R[i][j]=acc
    return R

def run(m,p=3):
    d=m*(m-1)//2
    X=[[{} for _ in range(m)] for _ in range(m)]
    idx=0
    for i in range(m):
        for j in range(i+1,m):
            e=[0]*d; e[idx]=1; e=tuple(e); idx+=1
            X[i][j]={e:1}; X[j][i]={e:p-1}
    pf,P=cofactor_matrix(X,m,d,p)
    XP=mat_mul_poly(X,P,p); PX=mat_mul_poly(P,X,p)
    zero=(0,)*d
    pfI=[[pf if i==j else {} for j in range(m)] for i in range(m)]
    ok1 = all(XP[i][j]==pfI[i][j] for i in range(m) for j in range(m))
    ok2 = all(PX[i][j]==pfI[i][j] for i in range(m) for j in range(m))
    ok3 = all(P[i][j]==p_scale(P[j][i],-1,p) for i in range(m) for j in range(m))
    def hom_check(M,deg):
        for row in M:
            for poly in row:
                for e in poly:
                    if sum(e)!=deg: return False
        return True
    pf_hom = all(sum(e)==m//2 for e in pf)
    ok4 = hom_check(P,m//2-1) and pf_hom and hom_check(X,1)
    print(f"Pfaffian cofactor m={m} p={p}: XP=pf I {ok1}, PX=pf I {ok2}, P skew {ok3}, degrees ok {ok4}, pf terms {len(pf)}, P terms {sum(len(poly) for row in P for poly in row)}")
    return ok1 and ok2 and ok3 and ok4

if __name__=='__main__':
    assert run(4,3)
    assert run(6,3)
    print("PFAFFIAN COFACTOR IDENTITIES OK")
