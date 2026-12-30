"""Derivation and standard-form spaces, singular Jordan derivations, associativity."""
from finite_algebra import *

def is_associative(A):
    d=A.d
    B=[A.e(i) for i in range(d)]
    for i in range(d):
        for j in range(d):
            ij=A.mul(B[i],B[j])
            for k in range(d):
                if A.mul(ij,B[k]) != A.mul(B[i],A.mul(B[j],B[k])):
                    return False
    return True

def singular_jordan(A,e):
    p=A.p; d=A.d
    one=A.unit(); f=A.sub(one,e)
    comps,proj=make_peirce(A,e); Ae,M,N,Af=comps
    jm=derivations(A,'jordan')
    if not jm: return []
    annN,_=nullspace(N.basis_vectors(),d,p)
    annM,_=nullspace(M.basis_vectors(),d,p)
    rows=[]
    # delta(Ae)=delta(Af)=0
    for x in Ae.basis_vectors()+Af.basis_vectors():
        for j in range(d):
            r=[0]*(d*d)
            for i in range(d):
                if x[i]: r[i*d+j]=x[i]%p
            rows.append(r)
    # delta(M) subset N : for m in M, w in N^\perp: sum_j w[j] delta(m)_j=0
    for m in M.basis_vectors():
        for w in annN:
            r=[0]*(d*d)
            for i in range(d):
                if m[i]:
                    for j in range(d):
                        if w[j]: r[i*d+j]=(m[i]*w[j])%p
            rows.append(r)
    # delta(N) subset M
    for n in N.basis_vectors():
        for w in annM:
            r=[0]*(d*d)
            for i in range(d):
                if n[i]:
                    for j in range(d):
                        if w[j]: r[i*d+j]=(n[i]*w[j])%p
            rows.append(r)
    basis_vecs=[[M[i][j] for i in range(d) for j in range(d)] for M in jm]
    crows=[]
    for r in rows:
        crows.append([sum(r[k]*bv[k] for k in range(d*d))%p for bv in basis_vecs])
    ker,_=nullspace(crows,len(jm),p)
    out=[]
    for coeff in ker:
        vec=[0]*(d*d)
        for c,bv in zip(coeff,basis_vecs):
            if c:
                for k in range(d*d): vec[k]=(vec[k]+c*bv[k])%p
        out.append([tuple(vec[i*d:(i+1)*d]) for i in range(d)])
    return out

def vec_of_mat(M):
    d=len(M); return [M[i][j] for i in range(d) for j in range(d)]

def subspace_dim_of_mats(A,mats):
    if not mats: return 0
    return mat_space(A,mats).dim()

def derivation_summary(A,e):
    p=A.p; d=A.d
    res={}
    der=derivations(A,'der'); res['Der']=len(der)
    lie=derivations(A,'lie'); res['LieDer']=len(lie)
    lt=derivations(A,'lietrip'); res['LieTripleDer']=len(lt)
    jor=derivations(A,'jordan'); res['JordanDer']=len(jor)
    sing=singular_jordan(A,e); res['SingJordanDer']=len(sing)
    Z=center_of(A); res['Z']=Z.dim()
    c1=comm_subspace(A); c2=second_comm_subspace(A)
    res['comm_dim']=c1.dim(); res['second_comm_dim']=c2.dim()
    cm1=central_maps(A,c1,Z); cm2=central_maps(A,c2,Z)
    res['CentralComm']=len(cm1); res['CentralSecondComm']=len(cm2)
    Slt=mat_space(A, der+sing+cm2)
    Slie=mat_space(A, der+cm1)
    res['S_LT']=Slt.dim(); res['S_Lie']=Slie.dim()
    def inS(S,M): return S.contains(vec_of_mat(M))
    res['LT_all_standard']=all(inS(Slt,M) for M in lt)
    res['Lie_all_standard']=all(inS(Slie,M) for M in lie)
    res['LT_all_dplusgamma']=all(inS(mat_space(A,der+cm2),M) for M in lt)
    res['Lie_all_dplusgamma']=res['Lie_all_standard']
    # dims individual sums
    res['Der_plus_CentralSecond']=mat_space(A,der+cm2).dim()
    res['Der_plus_CentralComm']=mat_space(A,der+cm1).dim()
    return res

def ab_c_dims(A,e,lt_basis=None):
    """Compute dims: LT space, L_a (LT satisfying (a)), L_b, L_c, L_ab, L_abc.
    (a): f delta(E) f subset Z(A)f ; (b): e delta(B) e subset Z(A)e ;
    (c): e delta(nm)e + f delta(mn)f in Z(A)."""
    p=A.p; d=A.d
    comps,proj=make_peirce(A,e); E,M,N,B=comps
    Z=center_of(A)
    one=A.unit(); f=A.sub(one,e)
    Ze=Space(p,d); Zf=Space(p,d)
    for z in Z.basis_vectors():
        Ze.add(A.mul(A.mul(e,z),e))
        Zf.add(A.mul(A.mul(f,z),f))
    if lt_basis is None:
        lt_basis=derivations(A,'lietrip')
    n=len(lt_basis)
    if n==0: return {'LT':0,'L_a':0,'L_b':0,'L_c':0,'L_ab':0,'L_abc':0}
    annZ,_=nullspace(Z.basis_vectors(),d,p)
    annZe,_=nullspace(Ze.basis_vectors(),d,p)
    annZf,_=nullspace(Zf.basis_vectors(),d,p)
    def rows_in(space_ann, vals):
        rows=[]
        for w in space_ann:
            rows.append([sum(w[j]*vals[r][j] for j in range(d))%p for r in range(n)])
        return rows
    rows_a=[]; rows_b=[]; rows_c=[]
    def images(x): return [apply_mat(M,x,p) for M in lt_basis]
    for x in E.basis_vectors():
        imgs=images(x)
        vals=[A.mul(A.mul(f,v),f) for v in imgs]
        rows_a += rows_in(annZf,vals)
    for x in B.basis_vectors():
        imgs=images(x)
        vals=[A.mul(A.mul(e,v),e) for v in imgs]
        rows_b += rows_in(annZe,vals)
    for m in M.basis_vectors():
        for nn in N.basis_vectors():
            mn=A.mul(m,nn); nm=A.mul(nn,m)
            imgs_mn=images(mn); imgs_nm=images(nm)
            vals=[]
            for r in range(n):
                v1=A.mul(A.mul(e,imgs_nm[r]),e)
                v2=A.mul(A.mul(f,imgs_mn[r]),f)
                vals.append(A.add(v1,v2))
            rows_c += rows_in(annZ,vals)
    def dim_ker(rows):
        if not rows: return n
        ker,_=nullspace(rows,n,p); return len(ker)
    return {'LT':n,'L_a':dim_ker(rows_a),'L_b':dim_ker(rows_b),'L_c':dim_ker(rows_c),
            'L_ab':dim_ker(rows_a+rows_b),'L_abc':dim_ker(rows_a+rows_b+rows_c)}
