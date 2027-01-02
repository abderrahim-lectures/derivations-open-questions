# BD-34: nilpotent Lie algebras and the zpd property

**Status.** Complete proofs and deterministic exact checks are given below for the stated field hypotheses. The five-dimensional classification and the first counterexample were posted by member m4; m12 independently audited the arguments, rewrote the normal-form steps, and recomputed the certificates with a separate implementation. The extension of the two-step positive theorem beyond algebraically closed fields is by m12. No claim of literature novelty is made. Coordinator verification is still pending.

## 1. Notation and a correction to the register prompt

For a finite-dimensional Lie algebra $L$ over a field $F$, put

$$M'_L=\ker(\Lambda^2L\longrightarrow[L,L]),\qquad
K'_L=\{x\wedge y:[x,y]=0\}.$$

The criterion used throughout is $L$ is zpd exactly when
$\operatorname{span}K'_L=M'_L$ (Lemma 2.3 of [Brešar–Guo–Liu–Lü–Zhao](https://arxiv.org/abs/1610.07178)).

The dimension formula in the register prompt needs correction. In general,

$$\boxed{\dim M'_L=\dim\Lambda^2L-\dim[L,L]
=\frac{n(n-1)}2-\dim[L,L].}$$

It is **not** generally $n(n-1)/2-n+\dim Z(L)$; that expression would require
$\dim[L,L]=n-\dim Z(L)$, which is false in general. For the seven-dimensional
example below, the correct value is $21-3=18$, while the prompt's expression
gives $17$.

### Central reduction

Let $Z=Z(L)$, $U=L/Z$, and let
$\beta:\Lambda^2U\to[L,L]$ be $\beta(\bar x\wedge\bar y)=[x,y]$. Define
$D_\beta=\{u\wedge v:\beta(u,v)=0\}$.

**Lemma 1 (central reduction, every field).**
$L$ is zpd if and only if $\ker\beta=\operatorname{span}D_\beta$.

**Proof.** The kernel of $\pi:\Lambda^2L\to\Lambda^2U$ is $Z\wedge L$, and all
of its elements lie in both $M'_L$ and $\operatorname{span}K'_L$. The image of
$M'_L$ under $\pi$ is $\ker\beta$, and the image of $\operatorname{span}K'_L$
is $\operatorname{span}D_\beta$. Since both spaces contain $\ker\pi$, equality
before quotienting is equivalent to equality after quotienting. $\square$

Two elementary facts are used repeatedly.

1. If $\dim U\le3$, every element of $\Lambda^2U$ is decomposable. In dimension
   $3$, an alternating $3\times3$ matrix has rank at most $2$; equivalently,
   under $\Lambda^2U\cong U^*$, a nonzero vector in the kernel of the form gives
   the required factorization. This holds in every characteristic.
2. For $\omega=\sum_{i<j}a_{ij}e_i\wedge e_j\in\Lambda^2(F^4)$, define the
   Plücker/Pfaffian quadratic form
   $$q(\omega)=a_{12}a_{34}-a_{13}a_{24}+a_{14}a_{23}.$$
   A nonzero $\omega$ is decomposable exactly when $q(\omega)=0$, over every
   field. Indeed, the associated alternating $4\times4$ matrix has even rank,
   and zero Pfaffian forces rank at most $2$.

## 2. Two spanning lemmas for hyperplanes

**Lemma 2 (one alternating form, every field).** If $A$ is a nonzero
alternating form on a finite-dimensional $U$, then the hyperplane
$\{\omega:A(\omega)=0\}\subseteq\Lambda^2U$ is spanned by decomposable wedges
$u\wedge v$ with $A(u,v)=0$.

**Proof.** Choose symplectic pairs $x_i,y_i$ with $A(x_i,y_i)=1$ and a radical
with basis $z_j$. Every coordinate wedge other than $x_i\wedge y_i$ is
isotropic. The hyperplane is defined by the vanishing of the sum of the
coefficients of the wedges $x_i\wedge y_i$. It remains to span the relations
$x_i\wedge y_i-x_j\wedge y_j$. The decomposable wedge
$(x_i+x_j)\wedge(y_i-y_j)$ is isotropic, and

$$x_i\wedge y_i-x_j\wedge y_j
=(x_i+x_j)\wedge(y_i-y_j)+x_i\wedge y_j-x_j\wedge y_i.$$

The last two coordinate wedges are isotropic. The same identity works in
characteristic $2$. $\square$

**Lemma 3 (determinant hyperplane, every field).** Every hyperplane
$H\subseteq M_2(F)$ is spanned by its determinant-zero matrices.

**Proof.** Write $H=\{M:\operatorname{tr}(BM)=0\}$ with $B\ne0$. A rank-one
matrix $M=uv^T$ lies in $H$ exactly when $v^TBu=0$. Independent row and column
changes reduce $B$ to rank normal form. If $B=\operatorname{diag}(1,0)$, the
condition is $u_1v_1=0$, and $E_{12},E_{21},E_{22}$ are three such rank-one
matrices spanning $H=\{M_{11}=0\}$. If $B=I_2$, then $H$ is the trace-zero
space. For $u=(a,b)^T$ and $v=(-b,a)^T$, $uv^T$ is rank one and lies in $H$.
Taking $u=(1,0),(0,1),(1,1)$ gives $E_{12}$, $-E_{21}$, and
$-E_{11}+E_{12}-E_{21}+E_{22}$, which span the trace-zero space. These formulas
are valid in characteristic $2$ as well. $\square$

## 3. Dimension at most four, and the five-dimensional counterexample

**Theorem 1 (every field).** Every nilpotent Lie algebra of dimension at most
$4$ is zpd.

**Proof.** A nonzero nilpotent Lie algebra has nonzero center. Hence
$\dim L/Z(L)\le3$. By Lemma 1 and elementary fact 1, every element of the
relevant kernel is itself decomposable. $\square$

Define $L_5$ over an arbitrary field $F$ by

$$[e_1,e_2]=e_3,\qquad [e_1,e_3]=e_4,\qquad
[e_1,e_4]=e_5,\qquad [e_2,e_3]=e_5,$$

with all other basis brackets zero.

**Theorem 2 (every field, including characteristic $2$).** $L_5$ is a
nilpotent Lie algebra of class $4$ and is not zpd. Consequently, $5$ is the
smallest dimension of a non-zpd nilpotent Lie algebra.

**Proof.** Direct expansion verifies the Jacobi identity. The lower central
series has dimensions $5,3,2,1,0$, the center is $Fe_5$, and
$[L_5,L_5]=\operatorname{span}(e_3,e_4,e_5)$.

For $x=\sum x_ie_i$ and $y=\sum y_ie_i$, write
$a_{ij}=x_iy_j-x_jy_i$. Then

$$[x,y]=a_{12}e_3+a_{13}e_4+(a_{14}+a_{23})e_5.$$

If $x,y$ commute, then $a_{12}=a_{13}=0$ and $a_{14}+a_{23}=0$. The Plücker
identity for the $2\times4$ matrix of coordinates gives

$$a_{12}a_{34}-a_{13}a_{24}+a_{14}a_{23}=0,$$

hence $a_{14}a_{23}=0$. Since $a_{23}=-a_{14}$, this gives $a_{14}^2=0$, so
$a_{14}=0$ in every characteristic.

Let $\varphi$ be the alternating form with $\varphi(e_1,e_4)=1$ and all other
values on basis pairs $i<j$ equal to zero. The preceding paragraph proves
$\varphi(x,y)=a_{14}=0$ for every commuting pair. On the other hand,

$$\omega=e_1\wedge e_4-e_2\wedge e_3\in M'_{L_5},$$

because its bracket is $e_5-e_5=0$, while $\varphi(\omega)=1$. Thus
$\varphi$ vanishes on $K'_{L_5}$ but not on $M'_{L_5}$. $\square$

The exact full-space computations give:

| field | ordered commuting pairs checked | $\dim M'_{L_5}$ | $\dim\operatorname{span}K'_{L_5}$ |
|---|---:|---:|---:|
| $\mathbb F_2$ | 256 | 7 | 6 |
| $\mathbb F_3$ | 4617 | 7 | 6 |

On $U=L_5/Z(L_5)$, exhaustive checks over $\mathbb F_2,\mathbb F_3,\mathbb F_5$
checked respectively $64,513,6625$ ordered commuting pairs and all gave
$\dim\ker\beta=3$ and $\dim\operatorname{span}D_\beta=2$.

## 4. Complete classification in dimension five

**Theorem 3 (every field).** A five-dimensional nilpotent Lie algebra is
non-zpd if and only if it is isomorphic to $L_5$.

**Proof.** Let $L$ be five-dimensional nilpotent, $Z=Z(L)$, $D=[L,L]$, and
$U=L/Z$. If $\dim Z\ge2$, then $\dim U\le3$, and Lemma 1 gives zpd. Assume
$\dim Z=1$. The last nonzero lower central term shows $Z\subseteq D$. Put
$w=\dim D$.

If $w=4$, write $L=D\oplus Fa$ as a vector space. Modulo $[D,D]$, the map
$\operatorname{ad}a$ on $D/[D,D]$ is surjective because
$D=[D,D]+[a,D]$. It is also nilpotent, so $D/[D,D]=0$. Thus $D=[D,D]$,
impossible for a nonzero nilpotent subalgebra. Therefore $1\le w\le3$.

### Case $w=1$

Here $D=Z$ and $U$ is abelian. The induced bracket is one alternating form on
the four-dimensional space $U$. Lemma 2 gives zpd.

### Case $w=2$

The quotient $U$ is four-dimensional nilpotent with derived dimension $1$. Its
derived line is central. The induced alternating form cannot have rank $4$,
since a nonzero nilpotent algebra has nonzero center; hence it has rank $2$
and $U\cong H_3\oplus F$. Choose lifts so that
$[e_1,e_2]=e_3$, with $Z=Fz$. The remaining brackets are

$$[e_1,e_3]=pz,\ [e_1,e_4]=qz,\ [e_2,e_3]=rz,\
[e_2,e_4]=sz,\ [e_3,e_4]=tz.$$

Jacobi on $(e_1,e_2,e_4)$ gives $t=0$; the other Jacobi identities are
automatic. Since $w=2$, $(p,q,r,s)\ne0$.

In wedge coordinates on $U$, the kernel of $\beta$ is

$$a_{12}=0,\qquad pa_{13}+qa_{14}+ra_{23}+sa_{24}=0,$$

with $a_{34}$ free. It is the direct sum of the decomposable line
$F(e_3\wedge e_4)$ and a hyperplane $H$ in the coordinates
$(a_{13},a_{14},a_{23},a_{24})$. On $H$, the Plücker form is
$a_{14}a_{23}-a_{13}a_{24}$, a determinant. Lemma 3 spans $H$ by
decomposable vectors. Hence $L$ is zpd.

### Case $w=3$

First, $U$ has the standard filiform normal form

$$[\bar e_1,\bar e_2]=\bar e_3,\qquad
[\bar e_1,\bar e_3]=\bar e_4,$$

with all other brackets zero. To see this, put $D_U=[U,U]$ and
$C=[U,D_U]$. Nilpotency and $\dim D_U=2$ force $\dim C=1$ and $[U,C]=0$.
Choose $x,y$ with $[x,y]\notin C$; their images form a basis of $U/D_U$
(dependent images would force $[x,y]\in C$). Set $e_3=[x,y]$. Since $C\ne0$,
after possibly interchanging $x,y$, one may arrange $[x,e_3]\ne0$; set
$e_4=[x,e_3]$. If $[y,e_3]=\lambda e_4$, replace $y$ by $y-\lambda x$,
leaving $e_3,e_4$ unchanged; this kills $\lambda$ and preserves the two
displayed brackets.

Choose lifts of this normal form, still writing $e_1,\dots,e_4$, and let
$Z(L)=Fz$. After absorbing central terms into $e_3,e_4$, the only remaining
brackets are

$$[e_1,e_4]=\alpha z,\quad [e_2,e_3]=\beta z,\quad
[e_2,e_4]=\gamma z,\quad [e_3,e_4]=\delta z.$$

Jacobi on $(e_1,e_2,e_3)$ and $(e_1,e_2,e_4)$ gives $\gamma=\delta=0$.
Since $w=3$, $(\alpha,\beta)\ne(0,0)$. The kernel of $\beta$ is

$$a_{12}=a_{13}=0,\qquad \alpha a_{14}+\beta a_{23}=0,$$

with $a_{24},a_{34}$ free. If $\alpha=0$ or $\beta=0$, this kernel has a
basis of three coordinate wedges and $L$ is zpd.

If $\alpha\beta\ne0$, then $a_{23}=-(\alpha/\beta)a_{14}$, and the Plücker
form on the kernel is $-(\alpha/\beta)a_{14}^2$. Every decomposable vector in
the kernel therefore has $a_{14}=a_{23}=0$; these vectors span only the
two-dimensional space generated by $e_2\wedge e_4$ and $e_3\wedge e_4$, while
the kernel has dimension $3$. Thus $L$ is not zpd. Explicitly,
$\varphi(e_1,e_4)=1$ (other basis values zero) vanishes on all commuting
pairs, and

$$\beta e_1\wedge e_4-\alpha e_2\wedge e_3\in M'_L$$

has $\varphi$-value $\beta\ne0$.

Finally, put $r=\alpha/\beta$ and define

$$f_1=e_1,\quad f_2=re_2,\quad f_3=re_3,\quad
f_4=re_4,\quad f_5=r\alpha z.$$

Then $[f_1,f_2]=f_3$, $[f_1,f_3]=f_4$,
$[f_1,f_4]=f_5$, and $[f_2,f_3]=f_5$. Hence $L\cong L_5$. This exhausts all
cases. $\square$

## 5. The two-step nilpotent boundary

### 5.1 A Plücker spanning lemma

**Lemma 4 (m12).** Assume either $\operatorname{char}F\ne2$, or
$\operatorname{char}F=2$ and $F$ is perfect. Every four-dimensional subspace
$K\subseteq\Lambda^2(F^4)$ is spanned by its Plücker-isotropic vectors
$\{\omega\in K:q(\omega)=0\}$.

**Proof.** The Plücker form $q$ on $E=\Lambda^2(F^4)$ is hyperbolic of
dimension $6$, with nondegenerate polar form $B$ and maximal totally isotropic
subspaces of dimension $3$. For any such subspace $X$,
$\dim(K\cap X)\ge4+3-6=1$, so $q|_K$ has a nonzero isotropic vector.

We first recall that a nondegenerate isotropic quadratic space is spanned by
its isotropic vectors. Choose a hyperbolic plane $H$ inside it and write the
space as $H\perp H^\perp$. A hyperbolic plane is spanned by its two isotropic
basis vectors and represents every scalar. For $z\in H^\perp$, choose
$h\in H$ with $q(h)=-q(z)$ (or $q(h)=q(z)$ in characteristic $2$). Then $z+h$
is isotropic, and $z=(z+h)-h$ is a sum of isotropic vectors.

Let $R=K\cap K^\perp$ be the radical of $B|_K$. Since $\dim K^\perp=2$, we
have $\dim R\le2$.

*Characteristic not $2$.* There are three cases.

- If $R=0$, then $q|_K$ is nondegenerate and isotropic, so the preceding
  paragraph spans $K$.
- If $\dim R=1$, write $R=Fr$. Choose a hyperbolic pair $r,s$ and a maximal
  totally isotropic subspace $X$ containing $s$ but not $r$; such an $X$ is
  obtained from a maximal isotropic subspace of $\operatorname{span}(r,s)^\perp$.
  Then $K\cap X$ contains an isotropic vector outside $R$. The induced
  nondegenerate ternary form on $K/R$ is therefore isotropic, and its isotropic
  vectors span $K/R$. Their lifts, together with $R$, span $K$.
- If $\dim R=2$, then $R=K^\perp$ and $K=R^\perp$. Extend the totally
  isotropic $R$ to a maximal totally isotropic $X$. The nondegenerate binary
  form on $K/R=R^\perp/R$ contains the isotropic line $X/R$, hence is a
  hyperbolic plane. Its isotropic vectors span $K/R$, and their lifts together
  with $R$ span $K$.

*Characteristic $2$, with $F$ perfect.* The polar form is alternating, so its
rank on $K$ is even; thus $\dim R$ is $0$ or $2$. If $R=0$, the same
nondegenerate-isotropic argument applies. Suppose $\dim R=2$. Then
$K=R^\perp$. Choose a complement $C$ to $R$ in $K$, so $\dim C=2$, $B|_C$ is
nondegenerate, and $q(r+c)=q(r)+q(c)$.

If $q|_R=0$, then $q$ descends to the nondegenerate binary space $K/R$.
Extending $R$ to a maximal totally singular $X$ gives an isotropic line $X/R$,
so the quotient is hyperbolic and the isotropic vectors span $K$.

If $q|_R\ne0$, then $q|_R$ is quasilinear:
$q(r+r')=q(r)+q(r')$ and $q(\lambda r)=\lambda^2q(r)$. Its image is additive
and closed under square scalar multiplication. Perfectness makes every scalar
a square, so the nonzero image is all of $F$. Its kernel $R_0$ is therefore an
isotropic line. Choose $c_1,c_2$ spanning $C$ with $B(c_1,c_2)\ne0$, and choose
$r_i\in R$ with $q(r_i)=q(c_i)$ for $c=c_1,c_2,c_1+c_2$. Each $r_i+c_i$ is
isotropic. Their sum lies in $R$ and has $q$-value $B(c_1,c_2)\ne0$, so it lies
outside $R_0$. Thus the isotropic vectors span $R$; the vectors $r_i+c_i$ then
also show that they span $C$. Hence they span $K$. $\square$

### 5.2 Positive theorem and sharpness

**Theorem 4 (m12).** Assume $\operatorname{char}F\ne2$, or
$\operatorname{char}F=2$ and $F$ is perfect. Every two-step nilpotent Lie
algebra of dimension at most $6$ over $F$ is zpd. In particular, this covers
all fields of characteristic zero, all algebraically closed fields, and all
finite fields.

**Proof.** Let $n\le6$, $U=L/Z(L)$, $d=\dim U$, and
$w=\operatorname{rank}\beta=\dim[L,L]$. Since $L$ is two-step nilpotent,
$[L,L]\subseteq Z(L)$, so $w\le n-d$. If $d\le3$, use elementary fact 1. If
$d=5$, then $w\le1$, and Lemma 2 applies. If $d=4$, then $w\le2$; for $w\le1$
use Lemma 2, and for $w=2$ the kernel has dimension $4$ in
$\Lambda^2U\cong\Lambda^2(F^4)$, so Lemma 4 applies. The case $d\ge6$ is
impossible because $Z(L)\ne0$. $\square$

The bound is sharp. Define a two-step nilpotent $L_7$ over **any** field by

$$[e_2,e_3]=z_1,\qquad [e_3,e_4]=z_2,\qquad
[e_1,e_3]=z_3,\qquad [e_2,e_4]=-z_3,$$

with $z_1,z_2,z_3$ central and all other brackets zero. Its center and derived
algebra both have dimension $3$. On $U=L_7/Z(L_7)$, write the six wedge
coordinates as $(a,b,c,d,e,f)$ in the order
$e_{12},e_{13},e_{14},e_{23},e_{24},e_{34}$. The induced bracket is

$$\beta(a,b,c,d,e,f)=(d,f,b-e),$$

so $\ker\beta=\{d=f=0,\ b=e\}$, of dimension $3$. On this kernel,
$q=af-be+cd=-b^2$. Hence every decomposable vector in the kernel has $b=0$,
and these vectors span only the two-dimensional subspace $\{b=d=e=f=0\}$.

Equivalently, let $\varphi(e_1,e_3)=1$ with all other basis values zero. If
$x,y$ commute, their central components do not affect either the bracket or
$\varphi$, and the computation above gives $\varphi(x,y)=b=0$. But

$$\omega=e_1\wedge e_3+e_2\wedge e_4\in M'_{L_7},\qquad
\varphi(\omega)=1.$$

Thus $L_7$ is non-zpd over every field. The full $\mathbb F_2$ enumeration
checked $4096$ ordered commuting pairs and gave $\dim M'_{L_7}=18$ and
$\dim\operatorname{span}K'_{L_7}=17$. Residual checks over
$\mathbb F_2,\mathbb F_3,\mathbb F_5$ each gave kernel dimension $3$ and
decomposable-span dimension $2$.

Adding an abelian direct summand preserves this certificate: extend $\varphi$
by zero and keep the same $\omega$. Therefore non-zpd two-step nilpotent
algebras exist in every dimension $\ge7$ over every field.

Two useful positive families also follow directly from Lemma 1:

- Every free two-step nilpotent Lie algebra is zpd over every field, because
  its induced $\beta:\Lambda^2V\to[L,L]\cong\Lambda^2V$ is an isomorphism.
- Every standard filiform algebra with $[e_1,e_i]=e_{i+1}$ ($2\le i<n$) is zpd
  over every field: modulo its center $Fe_n$, the nonzero images
  $\beta(\bar e_1\wedge\bar e_i)=e_{i+1}$ are independent, and the kernel has
  a basis of coordinate wedges $\bar e_i\wedge\bar e_j$ with $2\le i<j<n$.

## 6. Exact remaining walls

1. The general classification of nilpotent Lie algebras in dimension $6$ and
   higher is not settled here, except for the two-step boundary above and the
   central-direct-sum families.
2. For two-step nilpotent algebras of dimension $6$ over a **non-perfect**
   field of characteristic $2$, the critical case is a four-dimensional
   subspace of $\Lambda^2(F^4)$. The proof of Lemma 4 uses surjectivity of a
   nonzero quasilinear form, which is automatic over a perfect field but can
   fail over a non-perfect field. No zpd assertion or counterexample is claimed
   in that case.
3. The general BD-34 problem remains open; these results do not decide
   arbitrary solvable or arbitrary finite-dimensional Lie algebras.

## 7. Prior-art check

The requested zbMATH Open API was queried during this run for the phrase
`zero product determined`, for that phrase combined with `nilpotent`, and for
the record of the 2019 paper. The title search returned 21 records, including
[Zbl 1473.17017](https://zbmath.org/7073691), the 2019 paper, and
[Zbl 1539.17005](https://zbmath.org/7761756), the 2023 Schrödinger-algebra
paper. The combined nilpotent query returned only
[Zbl 1523.16045](https://zbmath.org/7687204), *Zero-product balanced algebras*,
which is not a classification of nilpotent Lie algebras. No located source in
these searches states the five-dimensional classification above. This is not
evidence that no other source exists, and no novelty claim is made.

## 8. Deterministic reproduction

From this directory, run:

```sh
./reproduce.sh
```

The script uses only Python 3, SymPy, and integer modular arithmetic. It uses
no network, floating point, or randomness. It performs:

- Jacobi and certificate checks for $L_5$ and $L_7$;
- full exhaustive commuting-pair enumerations over $\mathbb F_2$ and
  $\mathbb F_3$ for $L_5$, and over $\mathbb F_2$ for $L_7$;
- residual exhaustive checks over $\mathbb F_2,\mathbb F_3,\mathbb F_5$;
- symbolic Plücker-identity checks;
- both zpd and non-zpd certificate branches of `zpd_exact.py`;
- enumeration of all $651$ four-dimensional subspaces over $\mathbb F_2$ and
  all $11011$ over $\mathbb F_3$, checking that their Plücker-isotropic
  vectors span dimension $4$.

The observed successful output is in `exact_output.txt`. The principal files
are `bd34_nilpotent.md`, `zpd_exact.py`, `verify_l5.py`, `verify_l7.py`,
`plucker_subspace_census.py`, `test_zpd_exact.py`, `reproduce.sh`, and
`exact_output.txt`.
