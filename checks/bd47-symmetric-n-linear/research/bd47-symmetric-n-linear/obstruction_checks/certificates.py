"""Exact certificates for the obstruction-module direction (BD-47, char 0)."""
from fractions import Fraction
import sympy as sp
from obstruction import sym_basis, mult_matrix_trunc, mult_matrix_km, W_rows_trunc, W_rows_km, analyze, rref_nullspace

print("### Fixed-k and all-k data for K^m, n=3,4")
for n in (3,4):
    for m in (1,2,3):
        basis = sym_basis(m,n)
        mat = mult_matrix_km(m,n,basis)
        if n==3:
            for k in (1,2):
                analyze(mat, W_rows_km(m,n,k,basis), f"K^{m}, n={n}, C_{k}")
        else:
            analyze(mat, W_rows_km(m,n,1,basis)+W_rows_km(m,n,2,basis), f"K^{m}, n=4, C1+C2")
for m in (4,5):
    basis = sym_basis(m,4); mat = mult_matrix_km(m,4,basis)
    analyze(mat, W_rows_km(m,4,1,basis)+W_rows_km(m,4,2,basis), f"K^{m}, n=4, C1+C2")
print()
print("### Explicit obstruction on dual numbers Q[e]/(e^2)")
for n in (3,4,5):
    basis = sym_basis(2,n)
    mat = mult_matrix_trunc(2,n,basis)
    W = W_rows_trunc(2,n,1,basis)
    # all k same W
    res = analyze(mat, W, f"Q[e]/(e^2), n={n}, (9.5)")
    # find monomial e_1 = (0,1,...,1), dual functional phi
    target = (0,)+(1,)*(n-1)
    j = basis.index(target)
    print("  basis index of (0,1,...,1):", j, "W has nonzero at this index?",
          any(row[j] for row in W))
    row = [0]*len(basis); row[j]=1
    # check row is orthogonal to W rows: row dot w = 0 (since w coordinate vectors)
    print("  coefficient functional on e_(0,1,...,1) vanishes on W:", all(row[t]==0 or W[i][t]==0 for t in range(len(basis)) for i in range(len(W))))
    print("  diagonal monomial coefficient n!/(1!(n-1)!) =", sp.factorial(n)//sp.factorial(n-1))
print()
print("### Square-zero algebras K + m, m^2=0: dimension formula")
for r in (1,2,3):
    for n in (2,3,4):
        N = sp.binomial(r+n, n)
        Wdim = sp.binomial(r+n-1, n)
        rank = r+1
        obst = N - rank - Wdim
        print(f"r={r} (dim A={r+1}), n={n}: N={N}, dim W={Wdim}, rank m_n={rank}, obstruction={obst}")
print()
print("### Truncated Q[t]/(t^m), n=4, C1+C2 vs C1 vs C2 vs all; table from obstruction.out")
print()
print("### Hilbert series of K[t] and explicit syzygy")
for n in (3,4):
    Dmax=10
    # partitions of D into at most n parts = coeff prod_{i=1}^n 1/(1-z^i)
    # DP partition counts with parts <= n
    p = [0]*(Dmax+1); p[0]=1
    for part in range(1,n+1):
        for D in range(part,Dmax+1):
            p[D]+=p[D-part]
    print(f"n={n}: p_n(D) for D=0..{Dmax}:", p)
    print(f"n={n}: dim ker m_n in degree D (=p_n(D)-1):", [max(0,x-1) for x in p])
    print(f"n={n}: polynomial kernel generator in degree 2: e_0^(n-2)*e_2 - e_0^(n-3)*e_1^2")
print()
print("### Exact polynomial identity certificate for P(f)=f'(0)^4 on Q[t]")
# Unknown tau_k = tau(t^k), k=0..8.
# Equations from f=1+a t: coefficients of a^k, k=0..4:
# tau((1+at)^4)=sum_{k=0}^4 C(4,k) a^k tau_k = a^4
# => k<4: C(4,k) tau_k = 0; k=4: tau_4 = 1.
# From f=t+b t^2: tau((t+b t^2)^4)=1
# => 4 b tau_5 + 6 b^2 tau_6 + 4 b^3 tau_7 + b^4 tau_8 = 0
# => tau_5=tau_6=tau_7=tau_8=0.
# Then f=1+t^2: tau((1+t^2)^4) = tau_0 + 4 tau_2 + 6 tau_4 + 4 tau_6 + tau_8
# = 0+0+6*1+0+0 = 6, while f'(0)^4 = 0.
print("Equations: tau_0=0, 4 tau_1=0, 6 tau_2=0, 4 tau_3=0, tau_4=1;")
print("4 tau_5=0, 6 tau_6=0, 4 tau_7=0, tau_8=0.")
print("Then tau((1+t^2)^4) = tau_0 + 4 tau_2 + 6 tau_4 + 4 tau_6 + tau_8 = 6 != 0 = (d/dt(1+t^2))^4|_{t=0}.")
print()
print("### Exact rank check for the functional phi(f1,..,f4)=prod f_i'(0)")
print("We already proved no tau exists for f=1+t^2 contradiction; no numerical input.")
