**Status:** Proved and exactly checked: the 64-algebra table, the 10-dimensional
monomial counterexample over every field, the leading-bit bound
N<=ceil(log2 |P|) and N<=ceil(log2 |V(Q)|), and the trivial-extension
inequality. Open walls: constant/2 bound for T_n and incidence algebras.
Checks: exact Python/numpy-int64, independent C++ FWT/DFT, and independent
first-pass Ultramath member checks. Full report:
`results/bd41-square-zero-sums.md`.

## Exact table

All 64 requested algebras have [A,A] inside span(S), |C|=p^{dim[A,A]}, and
finite N. Values:
M2(F2)=3, M3(F2)=3, M3(F3)=4 (witness I3), M2(F3)=2; T2(F2)=T2(F3)=1;
T3(F2)=T3(F3)=2; all 42 incidence algebras on 3/4 points have N=0 (antichain),
1 (height <=2 non-antichain), 2 (has a 3-chain); kA2,kKron have N=1, kA3 has
N=2; T(k,k) has N=0, T(kA2,kA2) and T(kKron,kKron) have N=1,
T(kA3,kA3) has N=2. Exact JSON:
`results/bd41-exact-table.json`; witnesses and explicit x,y and summands in
`results/bd41-exact-output.txt`.

## Counterexample

A = F<x,y>/I with monomial basis [1,x,y,xx,xy,yx,yy,xyx,yxy,xyxy],
multiplication concatenation if in basis else 0. Association holds because
the basis is closed under contiguous subwords. Writing z=lambda*1+l+q+r+s by
degree, z^2=0 forces lambda=0 (degree 0), l=0 (degree 2: l^2 nonzero for
l!=0), and coeff_xy(q)=0 (degree 4: q^2=coeff_xy(q)^2 xyxy). Hence
S(A)=span(xx,yx,yy,xyx,yxy,xyxy)=:V over every field. The functional
phi(z)=coeff_xy(z) vanishes on V, and c=[x,y]=xy-yx has phi(c)=1, so
c notin span(S)=V and N(A)=infinity. Exact F2/F3 enumeration:
|S|=p^6, dim[A,A]=4, |C|=p^4, unreachable p^4-p^3 (8 for p=2, 54 for p=3).
Nonunital augmentation ideal has dimension 9 with the same obstruction.

## Leading-bit / rank-bit bound

Label vertices/poset elements by 0,...,m-1 in topological/linear order; for
each radical basis element e_ij (i<j) assign b(i,j)=highest binary bit where i
and j differ. Then each part x^(b) is supported on a product-free set (two
composable entries e_ij,e_jl with i<j<l cannot both have bit b(i,j)=b(j,l)=b:
bit b of j would be 1 and 0), so (x^(b))^2=0. Since [A,A] subset J, incidence
and acyclic path algebras satisfy N<=ceil(log2 m). Replacing the index by
rank r(x)=longest chain (or directed path) ending at x gives the stronger
N<=ceil(log2 h) where h is the height (or longest directed path length in
vertices): p<q implies r(p)<r(q), and the same bit argument at intermediate
r(q) gives product-free support. In particular height <=4 gives N<=2 for
every finite poset and every field. Constant bound 2 beyond that remains open
(exact FWT checks: T_n F2 n<=8, F3 n<=6, all S+S=J; all 5-point posets F2/F3
obey N=0/1/2 by height).

## Trivial extensions

B=A[eps]/(eps^2): N(A)<=N(B)<=N(A)+1 by projection and lifting a commutator
(u,v) to a decomposition of u plus (0,v).
