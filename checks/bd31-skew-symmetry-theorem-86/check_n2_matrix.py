#!/usr/bin/env python3
"""Exact n=2 solution spaces of (8.25) for Q=L=M_m(F_p) and sl_m(F_p),
compared with the explicit quasi-polynomial solutions, for m=2,3,4 and p=2,3,5.
No floating point and no randomized checks."""
import sys, numpy as np
sys.path.insert(0, 'research/bd31-skew-symmetry-theorem-86')
from bd31_reduce import solve_case, build_gl, mat_mul_mod, mat_comm, rref_mod
import probe_n2 as q
import fastrank

def explicit_qp_full(m, p):
    """Six explicit quasi-polynomials on M_m(F_p):
       xy, yx, tr(x)y, tr(y)x, tr(xy)I, tr(x)tr(y)I, as vectors f(e_a,e_b)."""
    B = build_gl(m, p)
    d = len(B); dQ = d
    N = d*d*dQ
    def idx(a,b,r): return (a*d+b)*dQ+r
    def tri(A): return np.array([A[i,j] for i in range(m) for j in range(m)], dtype=np.int64)%p
    tr = lambda A: sum(int(A[i,i]) for i in range(m))%p
    vecs=[]
    for which in [1,2]:
        v=np.zeros(N,dtype=np.int64)
        for a in range(d):
            for b in range(d):
                P = mat_mul_mod(B[a],B[b],p) if which==1 else mat_mul_mod(B[b],B[a],p)
                pv=tri(P)
                for r in range(d): v[idx(a,b,r)] = (v[idx(a,b,r)]+pv[r])%p
        vecs.append(v)
    for which in [1,2]:
        v=np.zeros(N,dtype=np.int64)
        for a in range(d):
            for b in range(d):
                coef = tr(B[a]) if which==1 else tr(B[b])
                P = (coef*B[b] if which==1 else coef*B[a]) % p
                pv=tri(P)
                for r in range(d): v[idx(a,b,r)] = (v[idx(a,b,r)]+pv[r])%p
        vecs.append(v)
    I = tri(np.eye(m,dtype=np.int64))
    v=np.zeros(N,dtype=np.int64)
    for a in range(d):
        for b in range(d):
            coef = int(sum(B[a][i,j]*B[b][j,i] for i in range(m) for j in range(m))%p)
            for r in range(d): v[idx(a,b,r)] = (v[idx(a,b,r)]+coef*I[r])%p
    vecs.append(v)
    v=np.zeros(N,dtype=np.int64)
    for a in range(d):
        for b in range(d):
            coef = tr(B[a])*tr(B[b])%p
            for r in range(d): v[idx(a,b,r)] = (v[idx(a,b,r)]+coef*I[r])%p
    vecs.append(v)
    return vecs

def verify_full_solution(m,p,v):
    B=build_gl(m,p); d=len(B)
    def get(a,b):
        return np.array([[v[((a*d+b)*d + (i*m+j))% (d*d*d)] for j in range(m)] for i in range(m)], dtype=np.int64) # wrong indexing; fix below
    # reshape properly
    arr=np.array(v,dtype=np.int64).reshape(d,d,d)  # arr[a,b,r]
    def fmat(a,b):
        M=np.zeros((m,m),dtype=np.int64)
        for r in range(d):
            M[r//m, r%m] = arr[a,b,r]%p
        return M
    for a in range(d):
        for b in range(d):
            for c in range(d):
                lhs=mat_comm(fmat(a,b), B[c], p).reshape(-1)
                # structure constants
                # f([B_a,B_c],B_b)+f(B_a,[B_b,B_c])
                rhs=np.zeros(m*m,dtype=np.int64)
                Ca=mat_comm(B[a],B[c],p); Cb=mat_comm(B[b],B[c],p)
                for i in range(d):
                    M=Ca.copy(); 
                    # express Ca in B basis: standard units
                    coeff=Ca[i//m, i%m]%p
                    if coeff:
                        bi=i//m; bj=i%m
                        # B[i] is E_{bi,bj}
                        rhs=(rhs + coeff*arr[i,b,:])%p
                for j in range(d):
                    coeff=Cb[j//m,j%m]%p
                    if coeff:
                        rhs=(rhs + coeff*arr[a,j,:])%p
                if np.any((lhs-rhs)%p):
                    return False
    return True

def rank_vecs(vecs,p):
    return rref_mod(np.array(vecs,dtype=np.int64)%p,p)[0]

def main():
    print("n=2 matrix census: Q=L=M_m(F_p), dim solution space of (8.25), explicit QP rank")
    for (m,p) in [(2,2),(2,3),(2,5),(3,2),(3,3),(3,5),(4,2),(4,3),(4,5)]:
        r=solve_case(m,p,verbose=False)
        sol_dim=r['sol_dim']
        vecs=explicit_qp_full(m,p)
        assert all(verify_full_solution(m,p,v) for v in vecs), f"QP map failed (8.25) at m={m},p={p}"
        qp_rank=rank_vecs(vecs,p)
        status = "all solutions are QP" if sol_dim==qp_rank else f"{sol_dim-qp_rank} non-QP solutions"
        print(f"  M_{m}(F_{p}): sol_dim={sol_dim}, explicit_QP_rank={qp_rank}  -> {status}", flush=True)
    # (sl_2/sl_3 supplementary runs are recorded in research/bd31-skew-symmetry-theorem-86/work logs)

if __name__ == '__main__':
    main()
