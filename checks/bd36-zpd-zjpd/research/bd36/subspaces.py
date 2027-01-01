"""Enumerate all subspaces of F_p^n via RREF basis, check subalgebras and test zpd/zJpd."""
from itertools import product
from zpd_core import Algebra, rref, modinv, nullspace_basis

def rref_basis_rows(rows,p):
    R,piv=rref(rows,p)
    return R,piv

def all_subspaces_bases(n,p):
    """Yield basis (list of row vectors) of every subspace of F_p^n, reduced RREF."""
    # Each subspace has unique RREF matrix; generate recursively by pivot columns
    out=[]
    def rec(cols_needed, start_col, current_rows, current_pivots):
        # if need more rows
        pass
    # simpler: enumerate all RREF m x n matrices for m=1..n by choosing pivot columns and free entries
    # RREF conditions: pivot columns piv[0]<...<piv[m-1]; in pivot col k, only row k has 1.
    # row r has zeros in columns < piv[r]; entries in nonpivot columns > piv[r] arbitrary...
    from itertools import combinations
    for m in range(1,n+1):
        for piv in combinations(range(n),m):
            free_positions=[]
            for r in range(m):
                for c in range(n):
                    if c in piv: continue
                    if c > piv[r]:  # positions after pivot in row r not pivot col
                        free_positions.append((r,c))
            for vals in product(range(p), repeat=len(free_positions)):
                M=[[0]*n for _ in range(m)]
                for r,pc in enumerate(piv): M[r][pc]=1
                for (r,c),v in zip(free_positions,vals): M[r][c]=v
                out.append(M)
    return out

def coords_in_basis(v,basis,p):
    """basis: list of k independent row vectors length n. Return coords length k or None."""
    k=len(basis); n=len(v)
    # solve sum c_i basis[i] = v: matrix columns basis vectors (n x k)
    # build augmented rows n x (k+1)
    aug=[[basis[j][i] for j in range(k)]+[v[i]%p] for i in range(n)]
    R,piv=rref(aug,p,k+1)
    # if inconsistent: a row with all zero coefficients and nonzero last
    for row in R:
        if all(row[j]==0 for j in range(k)) and row[k]%p:
            return None
    sol=[0]*k
    # check rank == k and pivot columns all among 0..k-1
    if len(piv)<k or any(pc==k for pc in piv):
        return None
    # For RREF of n x k, column j equations
    # Need solve: if pivot pc < k, variable pc = last entry of that row
    for ri,pc in enumerate(piv):
        if pc<k: sol[pc]=R[ri][k]%p
    return sol

def subalgebra_from_basis(base, p, name=None):
    """base: list of vectors in ambient F_p^N that is closed under ambient multiplication (given mult function).
    Here base vectors are coords in ambient; mult_fn(a,b)->ambient vector."""
    raise NotImplementedError

def check_subalgebra(basis, N, mul_ambient, p, name=None):
    """basis: k x N. Check closure under bilinear mul_ambient(x,y)->N-vector.
    Return Algebra on k dims or None if not closed."""
    k=len(basis)
    # structure constants: product of basis i,j
    mult=[[[0]*k for _ in range(k)] for _ in range(k)]
    for i in range(k):
        for j in range(k):
            prod=mul_ambient(basis[i],basis[j])
            c=coords_in_basis(prod,basis,p)
            if c is None:
                return None
            mult[i][j]=c
    return Algebra(p,mult,name or "sub")
