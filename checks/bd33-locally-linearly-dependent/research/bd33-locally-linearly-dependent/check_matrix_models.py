#!/usr/bin/env python3
"""BD-33 exact checker for the matrix models in de Seguins Pazzis, LLD II (arXiv:1306.5722).

Exact arithmetic only: sympy polynomials over Z (reduced mod 2 where needed) and
explicit linear algebra over F_p.  No floating point, no randomized checks.

For a linear matrix space  M = { sum_j x_j A_j : x in K^r }  subset Mat_{m,n}(K)
with n = 4 columns and r = 4 parameters, we check:
  (dim)  the coefficient matrices A_j are linearly independent;
  (sing) every M(x) is singular: all n x n minors vanish identically;
  (LLD)  the operator space S_M subset L(K^n,K^m) is locally linearly dependent:
         for every u in K^n there is a nonzero x with M(x) u = 0, equivalently
         the m x r matrix K(u) (j-th column = A_j u) has rank < r for all u,
         checked by vanishing of all r x r minors of K(u) as polynomial identities.
"""
import itertools, json, sys
import sympy as sp

a,b,c,d,delta,t = sp.symbols('a b c d delta t')
u1,u2,u3,u4 = sp.symbols('u1 u2 u3 u4')
PARAMS=[a,b,c,d]
UVARS=[u1,u2,u3,u4]

def lin_matrix(entries):
    """entries: list of lists of sympy expressions."""
    return sp.Matrix(entries)

def coeff_matrices(M, params):
    """coefficient matrices A_j such that M = sum params[j]*A_j."""
    d = len(params)
    A=[sp.zeros(*M.shape) for _ in range(d)]
    for i in range(M.rows):
        for k in range(M.cols):
            e=sp.expand(M[i,k])
            p=sp.Poly(e, *params)
            for mono,coef in p.terms():
                j=None
                for idx in range(d):
                    if mono[idx]==1 and sum(mono)==1:
                        j=idx
                if j is None:
                    if e!=0:
                        raise ValueError("nonlinear term %s in %s"%(mono,e))
                else:
                    A[j][i,k]=coef
    return A

def poly_zero_mod_p(expr, p):
    """True iff the polynomial expression reduces to 0 mod p."""
    e=sp.expand(expr)
    if e==0: return True
    P=sp.Poly(e, *sorted(e.free_symbols, key=str))
    for coef in P.coeffs():
        if int(coef) % p != 0:
            return False
    return True

def is_zero_poly(expr, mod=None):
    e=sp.expand(expr)
    if mod is None:
        return e==0
    if e==0: return True
    syms=sorted(e.free_symbols, key=str)
    if not syms:
        return int(e)%mod==0
    P=sp.Poly(e,*syms)
    return all(int(co)%mod==0 for co in P.coeffs())

def check_model(name, M, mod=None, rows_m=None, cols_n=4, params=PARAMS):
    """M is m x n matrix of linear forms in params (a,b,c,d)."""
    m,n=M.shape
    A=coeff_matrices(M, params)
    r=len(params)
    res={'name':name,'rows':m,'cols':n,'params':r}
    # dimension: rank of vectorized A_j
    vecs=[[A[j][i,k] for i in range(m) for k in range(n)] for j in range(r)]
    # exact rank: find the largest nonzero minor of the r x (m*n) coefficient matrix
    # over Q (mod=None) or over F_2[delta,t] (mod=2).
    rk=0
    if mod is None:
        rk=sp.Matrix(vecs).rank()
    else:
        maxk=min(r,len(vecs[0]))
        for k in range(maxk,0,-1):
            found=False
            for cols in itertools.combinations(range(len(vecs[0])),k):
                sub=sp.Matrix([[vecs[i][j] for j in cols] for i in range(k)])
                det=sp.expand(sub.det())
                if not is_zero_poly(det,2):
                    found=True; rk=k; break
            if found: break
    res['dimension']=rk
    # singular: all n x n minors vanish
    sing=True
    if m>=n:
        for rows in itertools.combinations(range(m),n):
            sub=M.extract(list(rows), list(range(n)))
            det=sp.expand(sub.det())
            if not is_zero_poly(det, mod):
                sing=False; res['fail_minor_rows']=rows; res['det']=str(det); break
    res['all_singular']=sing
    # LLD: K(u) m x r, column j = A_j * u
    K=sp.zeros(m,r)
    for j in range(r):
        v=A[j]*sp.Matrix(UVARS[:n])
        for i in range(m):
            K[i,j]=sp.expand(v[i])
    lld=True
    if m>=r:
        for rows in itertools.combinations(range(m),r):
            sub=K.extract(list(rows), list(range(r)))
            det=sp.expand(sub.det())
            if not is_zero_poly(det, mod):
                lld=False; res['fail_LLD_minor_rows']=rows; res['LLD_det']=str(det); break
    else:
        # m<r: rank K(u) <= m < r automatically for all u -> LLD automatic
        lld=True
    res['LLD']=lld
    # M(x)*x = 0? (alternating-kind certificate; not required)
    v=M*sp.Matrix(params)
    res['Mx_x_zero']=all(is_zero_poly(sp.expand(e), mod) for e in v)
    return res

def models():
    """Return list of (name, characteristic mode, sympy matrix)."""
    out=[]
    def mat(rows): return sp.Matrix(rows)
    # ---- primitive alternating-kind m=6,5,4 spaces: m x 4 generic matrices ----
    M6=mat([
      [-b, a, 0, 0],
      [-c, 0, a, 0],
      [-d, 0, 0, a],
      [ 0,-c, b, 0],
      [ 0,-d, 0, b],
      [ 0, 0,-d, c]])
    out.append(('alt_kind_m6',None,M6))
    M5a=mat([
      [-b, a, 0, 0],
      [-c, 0, a, 0],
      [-d, 0, 0, a],
      [ 0,-c, b, 0],
      [ 0,-d, 0, b]])
    out.append(('alt_kind_m5_rank2',None,M5a))
    M5b=mat([
      [-b, a,-d, c],
      [-c, 0, a, 0],
      [-d, 0, 0, a],
      [ 0,-c, b, 0],
      [ 0,-d, 0, b]])
    out.append(('alt_kind_m5_rank4',None,M5b))
    M4D0=mat([
      [-b, a, 0, 0],
      [-c, 0, a, 0],
      [-d, 0, 0, a],
      [ 0,-c, b, 0]])
    out.append(('alt_kind_m4_D0',None,M4D0))
    M4D1=mat([
      [-b, a, d,-c],
      [-c, 0, a, 0],
      [ 0,-c, b, 0],
      [ 0,-d, 0, b]])
    out.append(('alt_kind_m4_D1',None,M4D1))
    M4R=mat([
      [-b, a, d,-c],
      [-c, 0, a, 0],
      [-d, delta*c, -delta*b, a],
      [ 0,-d, 0, b]])
    out.append(('alt_kind_m4_R_delta_char_not2',None,M4R))
    # char 2 m=4 R(delta)
    M4R2=mat([
      [ b+c, a, a, 0],
      [ delta*b, d+delta*a, 0, b],
      [ d, c, b, a],
      [ d, 0, d, a+c]])
    out.append(('alt_kind_m4_R_delta_char2',2,M4R2))
    # ---- Case 3 table: 4x4 LLD spaces, not of alternating kind ----
    D1=mat([
      [0, a, b, 0],
      [-a, 0, c, d],
      [-b,-c, 0,-a],
      [0,-d, a, 0]])
    out.append(('case3_D1',None,D1))
    Rchar=mat([
      [0, a, b, c],
      [-a, 0,-delta*c, d],
      [-b, delta*c, 0,-a],
      [-c,-d, a, 0]])
    out.append(('case3_R_delta_char_not2',None,Rchar))
    D2t=mat([
      [0, a, b, c],
      [a, 0, t*c, d],
      [b, t*c, 0, a],
      [c, d, a, 0]])
    out.append(('case3_D2_t_char2',2,D2t))
    R2=mat([
      [0, a+delta*b, a, c+d],
      [a+delta*b, 0, c, b],
      [a, c, 0, d],
      [c+d, b, d, 0]])
    out.append(('case3_R_delta_char2',2,R2))
    # ---- F_2 triple classification (minimal reduced 3-dim LLD spaces) ----
    # generic matrices over F_2 (entries linear forms in x,y,z; char 2); 3 columns/ params=3
    return out

def main():
    out=[]
    ok=True
    for name,mod,M in models():
        res=check_model(name,M,mod=mod)
        res['mode']='mod2' if mod==2 else 'over_Q'
        out.append(res)
        good = res['dimension']==4 and res['LLD']
        if name.startswith('alt_kind'):
            good = good and res['all_singular'] and res['Mx_x_zero']
        if not good:
            ok=False
    print(json.dumps(out,indent=2))
    print('ALL_4x4_MODELS_OK' if ok else 'FAIL')
    return 0 if ok else 1

if __name__=='__main__':
    sys.exit(main())
