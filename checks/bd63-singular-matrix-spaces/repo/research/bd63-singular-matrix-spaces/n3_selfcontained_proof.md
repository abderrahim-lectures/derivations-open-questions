# BD-63: maximal singular matrix spaces in sizes $n\le 3$

**Status:** PROVED for the scoped $n\le3$ claims by a self-contained argument (revised ledger goal #20). Gate result: “PROVED #20. The argument was read only by the model that wrote it,” with fresh self-reading and computation checks passed. The earlier EH citation was retracted; no external classification theorem or nondegeneracy assumption is used. No independent model review or Lean formalization was run.

## Conventions and sources

Throughout, $V\subseteq M_n(F)$ is **singular** if $\det A=0$ for every $A\in V$, and **maximal singular** means inclusion-maximal among singular linear subspaces. Equivalence means $V\mapsto PVQ$ with $P,Q\in GL_n(F)$. Transposition is not included unless explicitly stated. Write
$$\operatorname{Alt}_3(F)=\left\{\begin{pmatrix}0&a&b\\-a&0&c\\-b&-c&0\end{pmatrix}:a,b,c\in F\right\}.$$
Thus “alternating” includes zero diagonal. This matters in characteristic $2$, where $A^T=-A$ alone does not imply zero diagonal or singularity.

The completeness proof in Section 4 is self-contained and does not assume nondegeneracy or invoke an external rank-classification theorem. Eisenbud–Harris is not a proof input in this version.

[Boralevi–van Doornmalen–Draisma–Hochstenbach–Plestenjak, *Uniform determinantal representations*](https://arxiv.org/abs/1607.04873), lines 533–545 of the local TeX, explicitly lists four $N=3$ classes under $g\mathcal A h^{-1}$: three maximal compression spaces and $\operatorname{Alt}_3$.

## 1. The cases $n=1,2$ over every field

For $n=1$, the only singular space is $\{0\}$, and it is maximal because $M_1(F)$ contains $1$.

For $n=2$, there are exactly two equivalence classes, represented by
$$R_2=\left\{\begin{pmatrix}a&b\\0&0\end{pmatrix}\right\},\qquad
L_2=\left\{\begin{pmatrix}0&a\\0&b\end{pmatrix}\right\}.$$
Both have dimension $2$ and generic rank $1$. They are inequivalent: $R_2$ has common left-kernel dimension $1$ and common right-kernel dimension $0$, while for $L_2$ these dimensions are $0,1$. Transposition swaps them.

**Proof.** A maximal singular $V$ is nonzero. If $\dim V=1$, choose a nonzero $A\in V$; it has rank $1$, so after equivalence $A=E_{11}$. Then $\operatorname{span}(E_{11},E_{12})$ is singular and strictly larger, a contradiction. Hence $\dim V\ge2$. Choose nonzero $A\in V$ and again normalize $A=E_{11}$. For every
$$B=\begin{pmatrix}a&b\\c&d\end{pmatrix}\in V,$$
singularity of $\operatorname{span}(A,B)$ gives $\det B=\det(A+B)=0$. But
$$\det B=ad-bc,\qquad \det(A+B)=d+ad-bc,$$
so $d=0$ and $bc=0$. Let $V_b=\{B\in V:b=0\}$ and $V_c=\{B\in V:c=0\}$. These are subspaces and $V=V_b\cup V_c$. A vector space over any field cannot be the union of two proper subspaces: if $B\in V_b\setminus V_c$ and $C\in V_c\setminus V_b$, then $B+C$ lies in neither. Therefore $V=V_b$ or $V=V_c$. In the first case $V$ is contained in the singular space of matrices with second column zero; in the second it is contained in $R_2$. Maximality forces equality. A column swap identifies the first space with $L_2$. $\square$

## 2. Maximal compression spaces over every field

For subspaces $U,W\subseteq F^n$ with $\dim U=\dim W+1$, put
$$C(U,W)=\{A\in M_n(F):A(U)\subseteq W\}.$$
This is singular, since $A|_U:U\to W$ has nonzero kernel. It is maximal singular over **every** field.

**Proof.** Suppose $B\notin C(U,W)$. The induced map $\bar B:U	o F^n/W$ is nonzero. Let $K=\ker\bar B$, choose a complement $L\subseteq U$, and put $r=\dim L\ge1$. Then $\dim K=\dim U-r\le\dim W$, and $B(K)\subseteq W$. Choose an injective linear $J:K\to W$ and define $S:U	o W$ by
$$S(k+l)=J(k)-B(k)\qquad(k\in K,\ l\in L).$$
On $U$, $T:=B+S$ satisfies $T(k+l)=J(k)+B(l)$. If $T(k+l)=0$, reduction modulo $W$ gives $\bar B(l)=0$, hence $l=0$; then $J(k)=0$, hence $k=0$. Thus $T|_U$ is injective and extends to an invertible $T\in GL_n(F)$. Now $A:=T-B$ maps $U$ into $W$, so $A\in C(U,W)$, while $A+B=T$ is invertible. Therefore no outside $B$ can be adjoined. $\square$

For $U=F^b$ and $W=F^a$ in a fixed basis, this is $C(a,b)$ with $b=a+1$; its dimension is $n^2-b(n-a)=n^2-(a+1)(n-a)$.

## 3. The four $3\times3$ representatives

Define
$$C_{01}=\left\{\begin{pmatrix}0&*&*\\0&*&*\\0&*&*\end{pmatrix}\right\},\quad
C_{12}=\left\{\begin{pmatrix}*&*&*\\0&0&*\\0&0&*\end{pmatrix}\right\},\quad
C_{23}=\left\{\begin{pmatrix}*&*&*\\*&*&*\\0&0&0\end{pmatrix}\right\},$$
and $\operatorname{Alt}_3$. Their dimensions are $6,5,6,3$, respectively, and each has generic rank $2$: the generic determinant is identically zero, and respectively the minors $ad-bc$, $ad$, $ae-bd$, and $a^2$ are nonzero. Each minor also has an explicit value $1$ over every field.

The three compression spaces are maximal by Section 2. The alternating space is maximal over every field:

* **If $|F|\ge3$.** Suppose $\operatorname{Alt}_3+FB$ is singular. For fixed $A\in\operatorname{Alt}_3$, $p(s,t)=\det(sA+tB)$ is homogeneous of degree $3$ and vanishes on $F^2$. A nonzero homogeneous $p$ of degree $d$ cannot do this when $|F|\ge d$: $p(0,1)=0$ lowers the degree of $p(1,t)$ to at most $d-1$, while $p(1,t)$ has $|F|$ roots. Hence $p=0$. If $A$ has rank $2$, differentiation gives $\operatorname{tr}(\operatorname{adj}(A)B)=0$.
* Write $A(a,b,c)$ as above and $x=(c,-b,a)^T$. Exact expansion gives
  $$A x=0,\qquad \det A=0,\qquad \operatorname{adj}(A)=xx^T.$$
  Every nonzero $x\in F^3$ occurs, with $A$ of rank $2$. Consequently $x^TBx=\operatorname{tr}(xx^TB)=0$ for every $x\in F^3$. Since $|F|\ge3$ and this quadratic polynomial has degree $2$, it is identically zero. Its coefficients are $b_{ii}$ and $b_{ij}+b_{ji}$, so $B\in\operatorname{Alt}_3$ in every characteristic.
* **If $F=\mathbb F_2$.** The general polynomial argument does not apply. The accompanying exact checker exhausts all $512$ matrices and all outside singular directions; it finds no one-dimensional extension of any of the four representatives. For $\operatorname{Alt}_3$, it tests $336$ outside singular directions and finds $0$ extensions.

### Bases and inequivalence

With $E_{ij}$ the matrix units, bases are
$$\begin{aligned}
C_{01}&:\ {E_{ij}:1\le i\le3,\ 2\le j\le3},\\
C_{12}&:\ {E_{11},E_{12},E_{13},E_{23},E_{33}},\\
C_{23}&:\ {E_{ij}:1\le i\le2,\ 1\le j\le3},\\
\operatorname{Alt}_3&:\ {E_{12}-E_{21},E_{13}-E_{31},E_{23}-E_{32}}.
\end{aligned}$$
The following table is valid in every characteristic. The checker certifies it using integral Smith normal forms whose nonzero diagonal entries are all $1$, not merely a rational rank computation.

| space | dimension | $\dim\bigcap_A\ker A$ | $\dim\bigcap_A\ker A^T$ |
|---|---:|---:|---:|
| $C_{01}$ | 6 | 1 | 0 |
| $C_{12}$ | 5 | 0 | 0 |
| $C_{23}$ | 6 | 0 | 1 |
| $\operatorname{Alt}_3$ | 3 | 0 | 0 |

Both common-kernel dimensions are preserved by $V\mapsto PVQ$. Thus dimension and this table prove all six pairs inequivalent. If $J$ is the anti-diagonal permutation matrix, exact span checks give
$$J C_{01}^T=C_{23},\qquad J C_{12}^T J=C_{12},\qquad \operatorname{Alt}_3^T=\operatorname{Alt}_3.$$
Hence there are three classes if transposition is also allowed, but four under the stated left–right equivalence.

## 4. Self-contained completeness proof for $n=3$

**Theorem.** Over an algebraically closed field $F$, of any characteristic, every maximal singular $V\subseteq M_3(F)$ is equivalent to exactly one of $C_{01},C_{12},C_{23},\operatorname{Alt}_3(F)$. No external classification theorem is used.

We first record two elementary lemmas.

**Lemma 4.1 (rank-$\le1$ spaces).** Over any field, a linear space $\mathcal R$ of rectangular matrices, all of rank at most $1$, has either a common image line or a common kernel hyperplane.

*Proof.* If $\mathcal R=0$, the common-image assertion is trivial. Otherwise fix a rank-one $A=u\phi\in\mathcal R$. For any rank-one $B=x\psi\in\mathcal R$, the matrix $A+B$ has rank at most $1$. If $u,x$ were independent and $\phi,\psi$ were independent, choose vectors on which $(\phi,\psi)$ takes the values $(1,0)$ and $(0,1)$; their images under $A+B$ are $u,x$, a contradiction. Hence $B$ shares either the image line or the kernel hyperplane of $A$. The two corresponding subspaces of $\mathcal R$ cover $\mathcal R$. A vector space cannot be the union of two proper subspaces, by the sum argument in Section 1, so one of them equals $\mathcal R$. $\square$

**Lemma 4.2 (singular pencils).** Over an infinite field, every two-dimensional singular subspace of $M_3(F)$ is contained in one of the three maximal compression spaces.

*Proof.* Let the space be $\operatorname{span}(A,B)$ and put $M=sA+tB$. Since $F$ is infinite, $\det M=0$ as a polynomial. Choose a nonzero homogeneous polynomial vector $u$ of minimal degree $d$ with $Mu=0$; such a vector exists after clearing denominators in a kernel vector over $F(s,t)$, and homogeneity of $M$ allows us to take a homogeneous component. Write
$$u=s^d u_0+s^{d-1}t u_1+\cdots+t^d u_d,\qquad u_i\in F^3.$$
Minimality gives $u_0\ne0$ (otherwise $t$ divides $u$). Comparing coefficients in $Mu=0$ gives
$$Au_0=0,\qquad Au_i=-Bu_{i-1}\ (1\le i\le d),\qquad Bu_d=0.$$
Let $U=\operatorname{span}\{u_0,\ldots,u_d\}$ and $W=A(U)$. Then $A(U)\subseteq W$ and $B(U)\subseteq W$. Since $A:U\to W$ is onto and $u_0$ is a nonzero element of its kernel, $\dim W<\dim U$. If $\dim U=3$, enlarge $W$ to a hyperplane, giving a $C_{23}$-type witness; if $(\dim U,\dim W)=(2,1)$, this is a $C_{12}$-type witness; and if $W=0$, choose a line inside $U$, giving a $C_{01}$-type witness. $\square$

### 4.1. A maximal singular space has rank $2$

A maximal singular $V$ is nonzero. If every element had rank at most $1$, Lemma 4.1 would give either a common image line $L$ or a common kernel hyperplane $H$. In the first case choose any two-dimensional $U$; then $V\subseteq C(U,L)$. In the second choose a line $L\subseteq H$; then $V\subseteq C(L,0)$. Maximality would force equality with a compression space, but both compression spaces contain rank-$2$ matrices. This contradiction proves the rank assertion over every field.

### 4.2. If $V$ contains a rank-one matrix, it is compression

Assume now that $F$ is infinite and $V$ is maximal singular. Normalize a rank-one element to $E_{11}$. For $B\in V$, write
$$B=\begin{pmatrix}a&u^T\\v&Y\end{pmatrix},$$
where $Y$ is the lower-right $2\times2$ block. Since $sE_{11}+B\in V$ for every $s$ and
$$\det(sE_{11}+B)=s\det Y+\det B,$$
infiniteness of $F$ gives $\det Y=0$. Thus the projection of $V$ to $Y$ is a rank-$\le1$ space. Applying Lemma 4.1 to that projection, and transposing $V$ if necessary to interchange its two alternatives, we may assume that all $Y$ have a common image line. A basis change in rows $2,3$, fixing $E_{11}$, therefore puts every $B\in V$ in the form
$$B=\begin{pmatrix}a&b&c\\d&e&f\\g&0&0\end{pmatrix},\qquad \det B=g(bf-ce)=0.$$
If $g=0$ for every $B$, then $V$ has a common left kernel and is contained in $C_{23}$; maximality gives $V=C_{23}$.

Otherwise choose $B_0\in V$ with $g_0\ne0$. Put $Z(B)=\begin{pmatrix}b&c\\e&f\end{pmatrix}$. We claim that $\det Z(B)=0$ for every $B\in V$. This follows from $\det B=0$ when $g\ne0$. If $g=0$ but $\det Z(B)\ne0$, then
$$\det(B+tB_0)=t g_0\det(Z(B)+tZ(B_0))$$
has nonzero coefficient $g_0\det Z(B)$ in degree $1$, so it is a nonzero polynomial; infiniteness gives a $t$ for which $B+tB_0$ is invertible, a contradiction.

Apply Lemma 4.1 once more, now to the projection $B\mapsto Z(B)$. If all $Z(B)$ have a common kernel line $(u,v)^T$, then $w=(0,u,v)^T$ is a common right kernel vector of $V$, so $V$ is contained in a line-to-zero compression space $C_{01}$. If all $Z(B)$ have a common image line $L$, let $U=\operatorname{span}\{e_2,e_3\}$ and let $W=\{(x_1,x_2,0)^T:(x_1,x_2)\in L\}$. Then $\dim U=2$, $\dim W=1$, and $B(U)\subseteq W$ for every $B\in V$; hence $V$ is contained in a $C_{12}$-type compression space. Maximality forces equality in each case. This proves that a maximal singular space containing a rank-one matrix is one of $C_{01},C_{12},C_{23}$. In particular, all degenerate common-kernel and common-image cases are covered directly.

### 4.3. If $V$ has no rank-one matrix, then $\dim V=3$

Every nonzero element of $V$ now has rank $2$. Choose $A\in V$ and normalize it to $J=\operatorname{diag}(1,1,0)$. Write an arbitrary $B\in V$ in block form
$$B=\begin{pmatrix}X&y\\z^T&d\end{pmatrix},$$
with $X\in M_2(F)$ and $y,z\in F^2$. Since $sA+tB\in V$ for all $s,t$, the polynomial $\det(sA+tB)$ is zero. Direct expansion gives
$$\det(sA+tB)=s^2t\,d+st^2\bigl(d\operatorname{tr}X-z^Ty\bigr)
+t^3\bigl(d\det X-z^T\operatorname{adj}(X)y\bigr).$$
Consequently, for every $B\in V$,
$$d=0,\qquad z^Ty=0,\qquad z^T\operatorname{adj}(X)y=0. \tag{4.1}$$

Let $V_0=\{B\in V:y=z=0\}$. Every nonzero $B\in V_0$ has the form $\operatorname{diag}(X,0)$ with $X$ invertible: rank $1$ is excluded by hypothesis. Thus $X(V_0)$ is a linear subspace of $M_2(F)$ all of whose nonzero elements are invertible. Its dimension is at most $1$, because a nonzero homogeneous quadratic in two variables over an algebraically closed field has a nontrivial zero. Since $A\in V_0$, we get $V_0=\operatorname{span}(A)$.

Consider the linear map $\phi:V\to F^2\oplus F^2$, $B\mapsto(y,z)$, whose kernel is $V_0$. On $W=\phi(V)$, the quadratic form $Q(y,z)=z^Ty$ vanishes by (4.1). Its polar form
$$\mathcal B((y,z),(y',z'))=z^Ty'+z'^Ty$$
is nondegenerate on the four-dimensional ambient space, and $Q(w+w')-Q(w)-Q(w')=\mathcal B(w,w')$ shows that $\mathcal B$ vanishes on $W$. Hence $W\subseteq W^\perp$, so $\dim W\le2$. Therefore
$$\dim V=\dim W+\dim V_0\le3.$$
Dimensions $0$ and $1$ are not maximal: every singular matrix has its image contained in a hyperplane, so its span lies strictly inside a full-domain-to-hyperplane compression space. Dimension $2$ is impossible by Lemma 4.2: containment in a maximal compression space would contradict maximality. Thus $\dim V=3$.

### 4.4. The three-dimensional constant-rank-$2$ net is alternating

Choose a basis $A_1,A_2,A_3$ of $V$ and form the linear matrix
$$M(\lambda)=\lambda_1A_1+\lambda_2A_2+\lambda_3A_3,\qquad \lambda\in F^3.$$
Every $M(\lambda)$ with $\lambda\ne0$ has rank $2$. Also $V$ has no common right or left kernel: otherwise it would be contained in a line-to-zero or full-domain-to-hyperplane compression space, and maximality would force it to equal that compression space, which contains rank-one matrices.

We use the following linear-syzygy argument over $R=F[\lambda_1,\lambda_2,\lambda_3]$. Since $F$ is infinite and every evaluation of $M$ is singular, $\det M=0$ as a polynomial. Choose a nonzero homogeneous right kernel vector $p$ of minimal degree $d$ (homogeneous components of a polynomial kernel vector are again kernel vectors, because $M$ is linear and homogeneous). Minimality makes $p$ primitive: a nonconstant common divisor of its components could be cancelled to lower the degree. The columns of $\operatorname{adj}M$ lie in the right kernel, which is one-dimensional over the fraction field, so
$$\operatorname{adj}M=p\,a^T$$
for some rational row vector $a$. Its nonzero entries are homogeneous of degree $2-d$, because the entries of $\operatorname{adj}M$ are quadratic. Primitivity of $p$ implies that every $a_j$ is actually polynomial: a reduced denominator of $a_j$ would divide every component of $p$. From $\operatorname{adj}(M)M=0$ and $p\ne0$, we also get $a^TM=0$. Thus $a^T$ is a polynomial left kernel vector of degree $2-d$. If $e$ is the minimal degree of a nonzero homogeneous left kernel vector, then $e\le2-d$. Absence of common right and left kernels gives $d,e\ge1$, so $d+e\le2$ forces $d=e=1$. Consequently $p$ and $q:=a^T$ are linear and
$$\operatorname{adj}M=p\,q^T. \tag{4.2}$$
For every nonzero $\lambda\in F^3$, $\operatorname{adj}M(\lambda)$ is nonzero of rank $1$; hence $p(\lambda)$ and $q(\lambda)$ are nonzero. Therefore $p(\lambda)=P\lambda$ and $q(\lambda)=Q\lambda$ with $P,Q\in GL_3(F)$.

Put $T=QP^{-1}$ and change the parameter and the left basis to
$$N(\mu)=T^T M(P^{-1}\mu).$$
This represents a space equivalent to $V$, still of constant rank $2$, and the definitions of $p,q$ give
$$N(\mu)\mu=0,\qquad \mu^TN(\mu)=0\qquad(\mu\in F^3). \tag{4.3}$$
Define a trilinear form by
$$\tau(x,y,z)=x^TN(y)z.$$
The two identities in (4.3) say $\tau(x,y,y)=0$ and $\tau(y,y,z)=0$. Polarizing them gives
$$\tau(x,y,z)=-\tau(x,z,y),\qquad \tau(x,y,z)=-\tau(y,x,z).$$
These two transpositions generate all permutations, so $\tau$ is alternating and vanishes whenever any two arguments coincide. On a three-dimensional space such a trilinear form is uniquely determined up to a scalar, including in characteristic $2$: all basis evaluations with a repeated index vanish, and the permutations of $(e_1,e_2,e_3)$ differ only by the prescribed signs. Hence
$$\tau(x,y,z)=c\det(x,y,z)=c\,x^T(y\times z)$$
for some $c\in F$, with $c\ne0$ because $N\ne0$. Since $x,z$ are arbitrary, $N(y)z=c(y\times z)$ for all $y,z$. Thus $N(y)$ is $c$ times the standard cross-product matrix, whose entries are linear in $y$ and whose matrix space is exactly $\operatorname{Alt}_3(F)$. Therefore $V$ is equivalent to $\operatorname{Alt}_3(F)$.

Together, Sections 4.1–4.4 cover every maximal singular $V$; Section 3 supplies maximality and pairwise inequivalence of the four representatives. $\square$

## 5. The Brešar–Šemrl printed list

The local text `sources/BresarSemrl1999.txt`, printed p. 1262 (around lines 285–340), lists only $\operatorname{Alt}_3$, first-column-zero, and the five-dimensional block form, with containment in $Q_1MQ_2$. As a list under left–right equivalence alone, it omits $C_{23}$ (last-row-zero, or equivalently first-row-zero). Indeed $C_{23}$ cannot be contained in the alternating or five-dimensional block class for dimension reasons, and it cannot be contained in a conjugate of $C_{01}$: both have dimension $6$, so containment would force equivalence, while their ordered common-kernel dimensions are $(0,1)$ and $(1,0)$.

If transposition is allowed, $C_{01}$ and $C_{23}$ merge and three classes remain. That explains how a three-form list can arise, but the quoted local sentence does not itself state transposition. Also, Brešar–Šemrl’s surrounding Theorem 2.4 assumes $\operatorname{char}F\ne2$; their determinant computation using $\det(-A)=-\det A$ is not a characteristic-$2$ singularity proof.

## 6. Exact reproduction and scope

From the project root run:
```bash
bash .ultramath/smycxdvql/m10/reproduce.sh
```
This runs `check_bd63_n3.py` using exact SymPy integer/rational arithmetic and exhaustive integer arithmetic modulo $2$, then runs the independent standard-library recomputation `checks/recompute.py`. It writes `exact-output.txt` and `checks/recompute-output.txt`. The checks cover generic determinants and minors, the adjugate identity and quadratic coefficients, the $2\times2$ identities, the block determinant expansion used in Section 4.3, the rank-one normalization in Section 4.2, the cross-product/trilinear identity and a non-scalar net normalization used in Section 4.4, integral bases and Smith normal forms, all inequivalence pairs, transpose relations, and the $\mathbb F_2$ extension tests.

Not claimed here: completeness over non-algebraically-closed or finite fields; an exhaustive classification of all subspaces of $M_3(\mathbb F_2)$; or any $n\ge4$ result. Fillmore–Laurie–Radjavi’s paper was not locally available and is not used as a proof input here.
