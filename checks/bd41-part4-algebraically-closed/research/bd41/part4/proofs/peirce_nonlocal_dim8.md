# Nonlocal unital dimension 8 is excluded over algebraically closed fields

This file uses the no-unital-counterexample result through dimension $7$
established by the dimension-6/7 files in this directory together with the
copied local filtration proofs of m11 and m12. It also uses the uniform
Peirce lemma in `peirce_offdiagonal_lemma.md`.

## A semisimple-quotient lemma

**Lemma 1.** Let $A$ be finite-dimensional over an algebraically closed
field $k$, with Jacobson radical $J$. If
$J\subseteq\operatorname{span}S(A)$, then
$C(A)\subseteq\operatorname{span}S(A)$.

*Proof.* Since $A/J$ is separable semisimple, choose a semisimple
subalgebra $H$ with $A=H\oplus J$ as vector spaces. For
$h+x,k+y\in H+J$,

$$[h+x,k+y]=[h,k]+[h,y]+[x,k]+[x,y].$$

The last three terms lie in the ideal $J$. It therefore suffices that every
commutator in $H$ lie in $\operatorname{span}S(H)$. But $H$ is a product
of matrix algebras over $k$, so this reduces to $M_n(k)$.

For completeness, in $M_n(k)$ every off-diagonal $E_{ij}$ is square-zero,
and for $i\ne j$ the matrix

$$s_{ij}=E_{ii}-E_{jj}+E_{ij}-E_{ji}$$

has square zero. Hence

$$E_{ii}-E_{jj}=s_{ij}-E_{ij}+E_{ji}
\in\operatorname{span}S(M_n(k)).$$

These diagonal differences and the $E_{ij}$ span the trace-zero matrices,
which are exactly the span of commutators. Thus the commutators of $H$ lie
in $\operatorname{span}S(H)$, and the lemma follows. $\square$

## Dimension-eight Peirce analysis

Let $A$ be nonlocal unital of dimension $8$ over $k$, and choose a
nontrivial idempotent $e$. Write as usual

$$B=eAe,\ C=fAf,\ M=eAf,\ N=fAe,\quad f=1-e,$$

with dimensions $b,c,m,n$ summing to $8$. All corners have dimension at
most $7$, so their commutators lie in their spans of square-zero elements.

If $m=0$ or $n=0$, the triangular/product argument applies. Assume
$m,n>0$. If any of $b,c,m,n$ equals $1$, the uniform Peirce lemma applies.
Otherwise $b,c,m,n\ge2$, and their sum being $8$ forces

$$b=c=m=n=2. \tag{1}$$

### Split corners reduce to the uniform lemma

If $B$ has a nontrivial idempotent $e'$, then, because $\dim B=2$, the
corner $e'Ae'=e'Be'$ is one-dimensional. Replacing $e$ by $e'$ gives a new
Peirce decomposition with a scalar corner. Its corners again have the span
property (they have dimension less than $8$), so the uniform lemma applies.
The same argument handles a nontrivial idempotent in $C$.

### Two local two-dimensional corners

It remains to consider the case where neither $B$ nor $C$ has a nontrivial
idempotent. Over $k=\bar k$, each two-dimensional corner is then local with
residue field $k$ and one-dimensional radical $J_B,J_C$ satisfying
$J_B^2=J_C^2=0$. In particular $J_B$ and $J_C$ are square-zero subspaces of
$A$.

Now compute the Peirce components of $J=J(A)$:

$$J=eJe\oplus eJf\oplus fJe\oplus fJf
=J_B\oplus eJf\oplus fJe\oplus J_C.$$

The two middle spaces are subspaces of $M$ and $N$, respectively, and hence
are square-zero subspaces. Therefore every Peirce component of $J$ is a
square-zero subspace of $A$, giving

$$J\subseteq\operatorname{span}S(A).$$

Lemma 1 now proves $C(A)\subseteq\operatorname{span}S(A)$. $\square$

## Consequence

Over every algebraically closed field, of any characteristic, there is no
nonlocal unital dimension-$8$ algebra with $N=\infty$. Consequently, a
unital dimension-$8$ counterexample, if one exists, must be local. By
unitization, a strictly nonunital dimension-$7$ counterexample likewise
reduces to the local case of its dimension-$8$ unitization.
