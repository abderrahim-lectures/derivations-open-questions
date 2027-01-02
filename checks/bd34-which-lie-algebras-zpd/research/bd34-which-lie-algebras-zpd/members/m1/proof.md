# BD-34 (direction d4): Semidirect families and exact zpd criteria

All fields and vector spaces are over a field $F$ of arbitrary characteristic unless stated otherwise.
For a Lie algebra $L$ put
$$
K'_L=\{x\wedge y\in\Lambda^2L : [x,y]=0\},\qquad
M'_L=\Bigl\{\sum_i x_i\wedge y_i\in\Lambda^2L : \sum_i[x_i,y_i]=0\Bigr\}.
$$
By Lemma 2.2/2.3 of Bresar-Guo-Liu-Lu-Zhao (2019), $L$ is zpd if and only if
$\operatorname{span}K'_L=M'_L$. We use this criterion throughout. (For finite-dimensional $L$
one has $\dim M'_L=\binom{\dim L}{2}-\dim[L,L]$; the formula
$\binom{n}{2}-n+\dim Z(L)$ in the task statement is not correct in general, as also noted in
direction d2, finding f12. None of the arguments below uses the incorrect formula.)

## 1. Codimension-one abelian ideals (almost abelian Lie algebras)

**Theorem 1.1.** Let $L=Fx\oplus V$ with $V$ an abelian ideal and $[x,v]=Av$ for a linear map
$A:V\to V$ (all dimensions, finite or infinite, arbitrary field). Then $L$ is zpd.

*Proof.* Write an arbitrary element of $\Lambda^2L$ as
$x\wedge v+\omega$ with $v\in V$ and $\omega\in\Lambda^2V$. The bracket map sends it to $Av$.
Hence
$$
M'_L=\{x\wedge v+\omega : v\in\ker A,\ \omega\in\Lambda^2V\}=x\wedge\ker A\oplus\Lambda^2V.
$$
Both summands are spanned by elements of $K'_L$: for $v\in\ker A$ one has $[x,v]=0$, so
$x\wedge v\in K'_L$; and for $u,v\in V$ one has $[u,v]=0$, so $\Lambda^2V$ is spanned by
commuting wedges $u\wedge v$. Therefore $M'_L\subseteq\operatorname{span}K'_L$, and the
reverse inclusion is automatic. $\square$

In particular, every Lie algebra with an abelian ideal of codimension at most $1$ is zpd.

## 2. Abelian split extensions with abelian complement of dimension at most two

More generally let $L=A\ltimes V$, where $A$ is an abelian subalgebra, $V$ is an abelian ideal
and $A$ acts on $V$ via the bilinear map
$$
\mu:A\otimes V\to V,\qquad \mu(a\otimes v)=a\cdot v .
$$
Let
$$
S=\operatorname{span}\{a\otimes v-b\otimes w : a,b\in A,\ v,w\in V,\ a\cdot v=b\cdot w\}\subseteq A\otimes V.
$$

**Lemma 2.1.** With the notation above,
$\operatorname{span}K'_L=\Lambda^2A\oplus S\oplus\Lambda^2V$ and
$M'_L=\Lambda^2A\oplus\ker\mu\oplus\Lambda^2V$ inside
$\Lambda^2L=\Lambda^2A\oplus(A\otimes V)\oplus\Lambda^2V$. Consequently $L$ is zpd if and only if
$S=\ker\mu$.

*Proof.* Since $A$ and $V$ are abelian, $\Lambda^2A$ and $\Lambda^2V$ lie in $\operatorname{span}K'_L$
and in $M'_L$ (their brackets vanish). For $a,b\in A$, $u,v\in V$ one has
$$
[a+u,b+v]=a\cdot v-b\cdot u,\qquad
(a+u)\wedge(b+v)\equiv a\otimes v-b\otimes u \pmod{\Lambda^2A+\Lambda^2V}.
$$
Thus the contribution of $K'_L$ to $A\otimes V$ spans exactly $S$. The bracket map is zero on
$\Lambda^2A$ and $\Lambda^2V$ and equals $\mu$ on $A\otimes V$, giving the formula for $M'_L$. $\square$

**Lemma 2.2.** If $\dim A\le 2$ then $S=\ker\mu$ for every action $\mu$.

*Proof.* The case $\dim A\le1$ is immediate from the argument of Theorem 1.1 (or the argument below
with one term). Assume $\dim A=2$ and fix a basis of $A$. Any element of $A\otimes V$ is a sum of
at most two decomposable tensors: $T=a_1\otimes v_1+a_2\otimes v_2$. Suppose $\mu(T)=0$, i.e.
$a_1\cdot v_1+a_2\cdot v_2=0$.
If $a_1,a_2$ are linearly dependent, or one of them is zero, write $T=a\otimes v$ with $a\cdot v=0$;
then $a$ and $v$ commute in $L$, so the class $a\otimes v$ lies in $\operatorname{span}K'_L$, i.e.
$T\in S$.
If $a_1,a_2$ are independent, set $x=a_1-v_2$ and $y=a_2+v_1$ (using $V\subset L$). Then
$$
[x,y]=a_1\cdot v_1-a_2\cdot(-v_2)=a_1\cdot v_1+a_2\cdot v_2=0,
$$
so $x\wedge y\in K'_L$. Modulo $\Lambda^2A+\Lambda^2V$,
$$
x\wedge y=(a_1-v_2)\wedge(a_2+v_1)\equiv a_1\otimes v_1+a_2\otimes v_2=T.
$$
Since $\Lambda^2A,\Lambda^2V\subseteq\operatorname{span}K'_L$, we get $T\in S$. Hence
$\ker\mu\subseteq S$; the reverse inclusion is clear. $\square$

**Theorem 2.3.** Every $L=A\ltimes V$ with $A,V$ abelian and $\dim A\le2$ is zpd, over every field
and for every dimension of $V$.

*Proof.* Combine Lemmas 2.1 and 2.2. $\square$

**Corollary 2.4 (age(1) is not affine).** The 4-dimensional algebra
$\operatorname{age}(1)=b(2)=b\ltimes V(2)$ of Bresar et al. (2019), Corollary 6.5, has no
abelian ideal of codimension $1$, hence is not isomorphic to any $Fx\ltimes V$ with $V$ abelian.

*Proof.* In the basis $H,E,u,v$ with $[H,E]=2E$, $[H,u]=u$, $[H,v]=-v$,
$[E,v]=u$ and all other basic brackets zero, one has
$[L,L]=\operatorname{span}\{E,u,v\}$ (because $[H,E]=2E$, $[H,u]=u$, $[H,v]=-v$,
$[E,v]=u$). Any ideal of codimension $1$ has dimension $3$ and contains $[L,L]$, hence equals
$\operatorname{span}\{E,u,v\}$. This subspace is not abelian since $[E,v]=u\ne0$. Thus no
3-dimensional abelian ideal exists. $\square$

## 3. Exact criterion for the nonabelian 2-dimensional split extension $b\ltimes V$

Let $b_\kappa=\operatorname{span}\{h,e\}$ with $[h,e]=\kappa e$, where $\kappa\in F^\times$
(nonzero). Let $V$ be a $b_\kappa$-module, write
$h\cdot v=Hv$, $e\cdot v=Ev$ for endomorphisms $H,E$ of $V$. The Jacobi identity is equivalent to
$$
[H,E]=\kappa E.
$$
Let $L=b_\kappa\ltimes V$ (semidirect product, $V$ abelian).

**Theorem 3.1.** For every field, every $\kappa\ne0$ and every vector space $V$ (finite or infinite
dimensional), $L=b_\kappa\ltimes V$ is zpd if and only if
$$
K:=\{(w_h,w_e)\in V\oplus V : Hw_h+Ew_e=0\}
$$
equals
$$
U:=\operatorname{span}\{(\alpha z,\beta z)\in V\oplus V : \alpha,\beta\in F,\ z\in V,\ (\alpha H+\beta E)z=0\}.
$$

*Proof.* Write an element of $L$ as $\alpha h+\beta e+u$ with $\alpha,\beta\in F$, $u\in V$.
For two elements $x=\alpha h+\beta e+u$, $y=\alpha'h+\beta'e+v$ the bracket is
$$
[x,y]=\kappa(\alpha\beta'-\beta\alpha')\,e
      +\alpha Hv-\alpha' Hu+\beta Ev-\beta' Eu .
$$
Since $b_\kappa\cap V=\{0\}$ and $\kappa\ne0$, $[x,y]=0$ implies first
$\alpha\beta'=\beta\alpha'$. Hence either one of the $b$-parts is zero or
$(\alpha',\beta')=\lambda(\alpha,\beta)$ for some $\lambda\in F$. In either case
$[x,y]=0$ is equivalent to
$$
(\alpha H+\beta E)(v-\lambda u)=0.
$$
Put $w=\alpha h+\beta e$ and $z=v-\lambda u$. Then
$$
x\wedge y=(w+u)\wedge(\lambda w+v)=w\wedge z+u\wedge v,
$$
where $w\wedge z=(\alpha h+\beta e)\wedge z$ and $u\wedge v\in\Lambda^2V$. Conversely, if
$(\alpha H+\beta E)z=0$, then $\alpha h+\beta e$ commutes with $z$, so
$(\alpha h+\beta e)\wedge z\in K'_L$; and every $u\wedge v\in\Lambda^2V$ lies in $K'_L$ because
$V$ is abelian. Therefore
$$
\operatorname{span}K'_L
 =\Lambda^2V+
 \operatorname{span}\{(\alpha h+\beta e)\wedge z : (\alpha H+\beta E)z=0\}.
\tag{3.1}
$$
On the other hand an element of $\Lambda^2L$ has the form
$a\,h\wedge e+h\wedge w_h+e\wedge w_e+\omega$ with $a\in F$, $w_h,w_e\in V$,
$\omega\in\Lambda^2V$. Its bracket is
$$
a\kappa e+Hw_h+Ew_e\in Fe\oplus V.
$$
Because $Fe\cap V=\{0\}$ and $\kappa\ne0$, vanishing of this bracket forces $a=0$ and
$Hw_h+Ew_e=0$. Thus
$$
M'_L=\Lambda^2V+\{h\wedge w_h+e\wedge w_e : (w_h,w_e)\in K\}.
\tag{3.2}
$$
Comparing (3.1) and (3.2), after identifying $h\wedge w_h+e\wedge w_e$ with $(w_h,w_e)$,
gives $L$ zpd iff $U=K$. $\square$

The proof also gives the decomposition $\operatorname{span}K'_L=\Lambda^2V\oplus U$ and
$M'_L=\Lambda^2V\oplus K$ (direct sums in $\Lambda^2V$ and $b\wedge V$).

### 3.1 Immediate consequences

**Corollary 3.2.** If $E=0$ (and $\kappa\ne0$), then $b_\kappa\ltimes V$ is zpd for every $H$ and
every $V$.

*Proof.* $K=\ker H\oplus V$. The point $[1:0]$ gives $\ker H\oplus\{0\}\subseteq U$,
and the point $[0:1]$ gives $\{0\}\oplus\ker E=\{0\}\oplus V\subseteq U$; hence
$U=\ker H\oplus V=K$. $\square$

**Corollary 3.3.** If $\dim V\le1$, then $b_\kappa\ltimes V$ is zpd.

*Proof.* For $\dim V=1$ the scalars $H,E$ commute, so $[H,E]=\kappa E$ gives $E=0$; apply
Corollary 3.2. $\square$

**Corollary 3.4.** If $E\ne0$ and $H+tE$ is invertible for every $t\in F$ (equivalently, every
linear combination $\alpha H+\beta E$ with $\alpha\ne0$ is invertible), then $L$ is not zpd.
More precisely, $\dim K=m$ and
$U=\{0\}\oplus\ker E$ (with $\dim U=m-\operatorname{rank}E<m$).

*Proof.* Since $H+tE$ is invertible for all $t$, the only projective points at which
$\alpha H+\beta E$ can have nonzero kernel are $[\alpha:\beta]=[0:1]$, where the operator is
$\beta E$; its kernel is $\ker E$. The image of the map
$z\mapsto(\alpha z,\beta z)$ at $[0:1]$ is $\{0\}\oplus\ker E$. Also
$\operatorname{im}H+\operatorname{im}E=V$ (take $t=0$), so
$\dim K=2m-\dim(\operatorname{im}H+\operatorname{im}E)=m$. Since $E\ne0$,
$\operatorname{rank}E\ge1$, hence $\dim U=m-\operatorname{rank}E<m=\dim K$. $\square$

### 3.2 Exact decision algorithm and certificates

For a finite field $F=\mathbb{F}_q$ the criterion of Theorem 3.1 is a finite deterministic
algorithm requiring only exact linear algebra over $\mathbb{F}_q$:
enumerate the $q+1$ points $[\alpha:\beta]\in\mathbb{P}^1(\mathbb{F}_q)$, compute a basis of
$\ker(\alpha H+\beta E)$ by Gaussian elimination, set
$U=\operatorname{span}\{(\alpha z,\beta z)\}$, and compare $\dim U$ with
$\dim K=\dim\ker[H\mid E]$. For $z$ a basis vector of $\ker(\alpha H+\beta E)$ the wedge
$(\alpha h+\beta e)\wedge z$ is a commuting wedge; for $u,v$ basis vectors of $V$ the wedges
$u\wedge v$ are commuting wedges. Thus:
- if $U=K$, the corresponding wedges form an exact basis of $M'_L$, certifying zpd;
- if $U\subsetneq K$, choose a linear functional
  $\lambda=(\lambda_h,\lambda_e)\in (V^*\oplus V^*)$ vanishing on $U$ but not on $K$.
  Define the alternating form $\varphi$ on $L$ by
  $\varphi(h,v)=\lambda_h(v)$, $\varphi(e,v)=\lambda_e(v)$,
  $\varphi(h,e)=0$, $\varphi(u,v)=0$. Then $\varphi$ vanishes on every element of
  $\operatorname{span}K'_L$ (by (3.1)) and does not vanish on
  $M'_L$: for $(w_h,w_e)\in K$ with $\lambda_h(w_h)+\lambda_e(w_e)\ne0$, the element
  $h\wedge w_h+e\wedge w_e$ lies in $M'_L$ and has $\varphi$-value
  $\lambda_h(w_h)+\lambda_e(w_e)\ne0$. This is the required non-zpd certificate.

For a general computable field $F$ one replaces the enumeration of $\mathbb{P}^1(F)$ by the
standard exact Smith-form computation of the polynomial matrix pencil $\alpha H+\beta E$:
compute the generic kernel over the rational-function field $F(t)$ and the kernels at the
finitely many $F$-rational singular parameters (roots over $F$ of the determinantal divisors).
This is exact and terminating. Over algebraically closed fields all singular points are
available; over non-algebraically-closed fields only the $F$-rational projective points
$[\alpha:\beta]\in\mathbb{P}^1(F)$ enter, exactly as in the commuting-pair definition.
No floating point or randomization is used.

## 4. Non-zpd families in every dimension and characteristic

### 4.1 Split extension of the abelian 2-dimensional algebra (direct sums of modules)

**Lemma 4.1.** Let $V=V_1\oplus V_2$ be a direct sum of $b_\kappa$-modules (so $H,E$ are block
diagonal). Then $b_\kappa\ltimes V$ is zpd iff both $b_\kappa\ltimes V_i$ are zpd. More
precisely $K=K_1\oplus K_2$ and $U=U_1\oplus U_2$.

*Proof.* For each $[\alpha:\beta]$,
$\ker(\alpha H+\beta E)=\ker(\alpha H_1+\beta E_1)\oplus\ker(\alpha H_2+\beta E_2)$,
and the image of $(\alpha z,\beta z)$ splits accordingly; summing over all points gives
$U=U_1\oplus U_2$. Also
$Hw_h+Ew_e=0$ splits blockwise, giving $K=K_1\oplus K_2$. $\square$

The trivial module ($H=E=0$) is zpd by Corollary 3.2.

### 4.2 Odd and even characteristic families

**Theorem 4.2.** For every field $F$ and every integer $m\ge2$ there exists an explicit
$(m+2)$-dimensional non-zpd Lie algebra of the form $b_1\ltimes V_m$.

**(A) Characteristic $\ne2$.** Let $V$ have basis $v_1,\dots,v_m$, put
$$
H=\operatorname{diag}(2,1,1,\dots,1),\qquad E v_2=v_1,\quad E v_i=0\ (i\ne2).
$$
Then $[H,E]=E$, $H$ is invertible, $E$ has rank $1$, and every $H+tE$ is upper triangular with
diagonal entries $2,1,\dots,1$, hence invertible for all $t\in F$. By Corollary 3.4,
$L=b_1\ltimes V$ is not zpd. Explicitly,
$\ker E=\operatorname{span}\{v_1,v_3,\dots,v_m\}$,
$$
K=\{(c v_1,\ -(2c)v_2+z) : c\in F,\ z\in\operatorname{span}\{v_1,v_3,\dots,v_m\}\},
\qquad \dim K=m,
$$
while $U=\{0\}\oplus\ker E$ has dimension $m-1$. The alternating form
$$
\varphi(h,v)=0,\qquad
\varphi(e,v)=\text{coefficient of }v_2\text{ in }v,\qquad
\varphi(h,e)=0,\qquad \varphi|_{V\wedge V}=0
$$
vanishes on $\operatorname{span}K'_L$ and takes value $\varphi(\omega)=-2$ on
$$
\omega=h\wedge v_1-2\,e\wedge v_2\in M'_L,\qquad
[\omega]=2v_1-2v_1=0.
$$
Thus $\omega\in M'_L$ is a witness and $\varphi$ a non-zpd certificate.

**(B) Characteristic $2$.** For $m=2$ let $V=\operatorname{span}\{v_1,v_2\}$ and put
$$
H=\begin{pmatrix}0&0\\0&1\end{pmatrix},\qquad
E=\begin{pmatrix}0&1\\1&0\end{pmatrix}.
$$
Then $[H,E]=E$ in characteristic $2$. One computes
$H+tE=\begin{pmatrix}0&t\\ t&1\end{pmatrix}$ with determinant $t^2$; hence it is singular only
at $t=0$, where its kernel is $\operatorname{span}\{v_1\}$, while $E$ is invertible. A direct
computation gives
$$
K=\operatorname{span}\{(v_1,0),\ (v_2,v_1)\}\quad(\dim K=2),\qquad
U=\operatorname{span}\{(v_1,0)\}\quad(\dim U=1).
$$
(Indeed $E v_1=v_2$, $E v_2=v_1$, $Hv_2=v_2$, so $Hw_h+Ew_e=0$ forces
$w_h=x v_1+y v_2$, $w_e=y v_1$; in characteristic $2$ the sign is immaterial.)
The alternating form $\varphi(h,v)=$ coefficient of $v_2$ in $v$,
$\varphi(e,v)=0$ vanishes on $\operatorname{span}K'_L$, while for
$\omega=h\wedge v_2+e\wedge v_1\in M'_L$ (bracket $v_2+v_2=0$) one has $\varphi(\omega)=1$.
Hence $L$ is not zpd. For arbitrary $m\ge2$, take
$V=V_2\oplus F^{m-2}$ with the trivial module $F^{m-2}$ (extend $H,E$ by zero and put
$H=\operatorname{diag}(0,1,0,\dots,0)$, $E$ swapping $v_1,v_2$ and killing the rest). By
Lemma 4.1 and triviality of the trivial module, $L$ remains non-zpd; alternatively the same
form $\varphi$ (zero on the added coordinates) and the same $\omega$ give the certificate.
$\square$

### 4.3 A one-parameter family of 4-dimensional non-zpd Lie algebras and age(1)

For $a\in F\setminus\{0,1\}$ (characteristic arbitrary) define $L_a$ with basis
$h,e,v_1,v_2$ by
$$
[h,e]=e,\quad [h,v_1]=a v_1,\quad [h,v_2]=(a-1)v_2,\quad [e,v_2]=v_1,
$$
all other basic brackets zero. This is $b_1\ltimes V$ with
$H=\operatorname{diag}(a,a-1)$ and $Ev_2=v_1$.

**Theorem 4.3.** For every field, every $a\in F\setminus\{0,1\}$, $L_a$ is not zpd. Over
$\mathbb{C}$ the algebras $L_a$ give infinitely many pairwise non-isomorphic 4-dimensional
non-zpd Lie algebras. The algebra $L_{1/2}$ (over $\mathbb{C}$) is the source paper's
$\operatorname{age}(1)$ after the normalization $h=H/2$; in particular $\operatorname{age}(1)$
is not the unique 4-dimensional non-zpd Lie algebra.

*Proof.* Since $a\ne0,1$, $H$ is invertible and $E$ has rank $1$. Every
$H+tE=\begin{pmatrix}a&t\\0&a-1\end{pmatrix}$ is invertible, so Corollary 3.4 gives non-zpd.
Explicitly $U=\{0\}\oplus\operatorname{span}\{v_1\}$ and
$\dim K=2$, with $\omega=h\wedge v_1-a\,e\wedge v_2\in M'_L$ and
$\varphi(h,\cdot)=0$, $\varphi(e,v)=$ coefficient of $v_2$ in $v$:
$\varphi(\omega)=-a\ne0$.

For non-isomorphism over $\mathbb{C}$: in $L_a$ the nilradical is
$N=\operatorname{span}\{e,v_1,v_2\}$ (a 3-dimensional Heisenberg algebra, characteristic), with
$N'=[N,N]=\operatorname{span}\{v_1\}$ (characteristic) and $L/N$ one-dimensional. The
eigenvalues of $\operatorname{ad}h$ on $N'$ and on $N/N'$ are, respectively,
$\{a\}$ and $\{1,a-1\}$. Any isomorphism $\theta:L_a\to L_{a'}$ maps $N,N'$ to themselves and
sends $h\mapsto c h+n$ with $c\in F^\times$, $n\in N$. On $N'$ we get $a=c a'$; on $N/N'$
the multiset $\{1,a-1\}$ must equal $\{c,c(a'-1)\}$. Hence either $c=1$ and $a'=a$, or
$c=a-1$ and $c(a'-1)=1$, which together with $a=c a'$ gives $a'=a/(a-1)$. Thus $a$ is determined up to the involution $a\mapsto a/(a-1)$, whose orbits are
finite of size at most $2$ and hence still give infinitely many isomorphism classes. The
assertion about $\operatorname{age}(1)$ follows by taking $h=H/2$ in the source basis
$H,E,u,v$: then $\rho(h)=\operatorname{diag}(1/2,-1/2)=\operatorname{diag}(a,a-1)$ with
$a=1/2$, and $[h,E]=E$, $E v=u$. In the original basis the certificate is the alternating
form $\varphi$ with $\varphi(E,v)=1$ and all other basic values $0$, while
$H\wedge u-E\wedge v\in M'_L$ has bracket $[H,u]-[E,v]=u-u=0$ and
$\varphi(H\wedge u-E\wedge v)=-1\ne0$. $\square$

### 4.4 Full 2-dimensional module classification in characteristic $\ne2$

The criterion also recovers and explains the dim-2 classification obtained independently in
direction d13 (member m10, finding f1). Here is the short self-contained argument over any
field of characteristic $\ne2$ (it agrees with d13's normal forms after $a_{\rm d13}=a$).
Let $\dim V=2$, $[H,E]=E$.

- If $E=0$, zpd by Corollary 3.2.
- If $E\ne0$: $\operatorname{tr}E=\operatorname{tr}[H,E]=0$, so Cayley-Hamilton gives
  $E^2=-\det(E)I$. Also $[H,E^2]=[H,E]E+E[H,E]=2E^2$. Since $E^2$ is scalar,
  $0=[H,E^2]=2E^2$; as $\operatorname{char}F\ne2$, $E^2=0$. Thus $E$ is nonzero nilpotent of
  rank $1$. Choose $v_1\in\ker E\setminus\{0\}$ and $v_2$ with $Ev_2=v_1$; then
  $[H,E]=E$ gives
  $$
  H=\begin{pmatrix}a&b\\0&a-1\end{pmatrix}
  $$
  in the basis $(v_1,v_2)$ for some $a,b\in F$.
  If $a\notin\{0,1\}$, $H$ and all $H+tE$ are invertible, so Corollary 3.4 gives non-zpd.
  If $a=0$, then $H=\begin{pmatrix}0&b\\0&-1\end{pmatrix}$ and both $K$ and $U$ equal
  $\operatorname{span}\{(v_1,0),(0,v_1)\}$, so zpd.
  If $a=1$, then $H=\begin{pmatrix}1&b\\0&0\end{pmatrix}$; one computes
  $\dim K=3$, and the kernels of $H+tE$ for $t\in F$ yield the vectors
  $$
  (-(b+t),1,-t(b+t),t)=A_0+tA_1+t^2A_2
  $$
  in the coordinates $(w_{h,1},w_{h,2},w_{e,1},w_{e,2})$, with
  $A_0=(-b,1,0,0)$, $A_1=(-1,0,-b,1)$, $A_2=(0,0,-1,0)$. Since $\operatorname{char}F\ne2$,
  $|F|\ge3$; evaluating the degree-2 polynomial at three distinct scalars shows
  $A_0,A_1,A_2\in U$, and these together with $\ker E$ span $K$. Thus $U=K$ and $L$ is zpd.

So in characteristic $\ne2$ a 2-dimensional module $V$ is zpd iff $E=0$, or $E\ne0$ is
nilpotent and the parameter $a$ above lies in $\{0,1\}$.

## 5. Computational verification

The script `verify_families.py` (in this directory) performs exact deterministic checks, with
no floating point and no randomized steps:
- exact rational (Fraction) verification for the family of Theorem 4.2(A) and Theorem 4.3:
  Lie identities $[H,E]=E$, invertibility of $H$ and of the constant-diagonal upper-triangular
  pencil $H+tE$, dimensions of $K$ and $U$, the witness $\omega\in M'_L$, and
  $\varphi(\omega)\ne0$;
- the $\operatorname{age}(1)$ normalization check ($a=1/2$);
- independent exhaustive enumeration of all pairs in $L$ over $\mathbb{F}_3$ and
  $\mathbb{F}_5$ for $m=2$ and over $\mathbb{F}_3$ for $m=3$, computing $\dim\operatorname{span}K'_L$
  and $\dim M'_L$ directly (confirming non-zpd: for $m=2$ dimensions $2<3$, for $m=3$
  $5<6$);
- characteristic-2 checks over $\mathbb{F}_2$ for the base module $m=2$ and its direct sum with a
  trivial module $m=3$ (dimensions $2<3$ and $6<7$ respectively).

The script `dim2_census.py` additionally applies the criterion of Theorem 3.1 to all 2-dimensional
$b_1$-modules over $\mathbb{F}_2$ and $\mathbb{F}_3$: it finds 40 representation pairs over
$\mathbb{F}_2$ (28 zpd, 12 non-zpd) and 153 pairs over $\mathbb{F}_3$ (129 zpd, 24 non-zpd).
The total counts 40 and 153 agree with the independent classification of direction d13
(member m10, finding f1), and the split agrees with the normal forms in Section 4.4.
All checks pass.

## 6. Remaining wall (exact statement)

1. The criterion of Theorem 3.1 decides zpd for every split extension $b_\kappa\ltimes V$ over
   any field, but does not by itself give a closed-form classification for arbitrary dimension
   $m$ over fields whose pencils have several singular points; that classification is reduced to
   the linear-algebra problem $U=K$.
2. For an abelian algebra $A$ of dimension $3$ or more acting on an abelian ideal $V$, the same
   reduction gives $L$ zpd iff $S=\ker\mu$ (Lemma 2.1), but we did not settle whether
   $S=\ker\mu$ always holds for endomorphisms $\mu:A\times V\to V$; the analogue for a general
   bilinear map $A\times V\to W$ with $\dim W$ larger than $\dim V$ is false (a linear map
   $A\otimes V\to W$ with kernel spanned by a rank-3 tensor and no decomposable kernel vector
   gives a counterexample), so a proof in the endomorphism case would need to use
   $\operatorname{codim} W=\dim V$. This is left as the precise open point of this direction.
3. A general exact decision method for arbitrary finite-dimensional Lie algebras is not claimed
   here; it is being pursued in direction d2.
