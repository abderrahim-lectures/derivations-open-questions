# Nilpotent Lie algebras and the zpd property (BD-34, member m4)

Let $F$ be a field and $L$ a finite-dimensional Lie algebra over $F$. Write
$Z(L)$ for the center. For an alternating bilinear map
$\beta:\Lambda^2 U\to W$ put
$$K_\beta=\ker\beta,\qquad
D_\beta=\{u\wedge v\in\Lambda^2U\mid \beta(u,v)=0\}.$$
Recall that $L$ is zpd iff $\operatorname{span}K'_L=M'_L$, where
$K'_L=\{x\wedge y:[x,y]=0\}$ and
$M'_L=\ker(\Lambda^2L\to[L,L])$ (Bresar--Guo--Liu--Lu--Zhao 2019,
Lemma 2.3).

## 1. Central reduction lemma

**Lemma 1.** Let $Z=Z(L)$, $U=L/Z$, and let
$\beta:\Lambda^2U\to[L,L]$ be induced by the bracket,
$\beta(\bar x\wedge\bar y)=[x,y]$. Then
$$L \text{ is zpd}\quad\Longleftrightarrow\quad
K_\beta=\operatorname{span}D_\beta.$$
This holds over every field and in every finite dimension.

**Proof.** The natural map $\pi:\Lambda^2L\to\Lambda^2U$ has kernel
$Z\wedge L$. Every element of $Z\wedge L$ belongs to both
$\operatorname{span}K'_L$ and $M'_L$, because central elements commute with
everything. Under $\pi$, $M'_L$ maps onto $K_\beta$: indeed
$\pi(\sum x_i\wedge y_i)=\sum\bar x_i\wedge\bar y_i$, and
$\sum[x_i,y_i]=0$ is exactly $\beta(\pi(\sum x_i\wedge y_i))=0$.
Likewise, $\pi(\operatorname{span}K'_L)=\operatorname{span}D_\beta$:
commuting $x,y$ map to $\bar x\wedge\bar y$ with $\beta(\bar x,\bar y)=0$,
and conversely any $u\wedge v\in D_\beta$ lifts to commuting elements
$x,y\in L$. Since both spaces contain $\ker\pi$, equality before quotienting
is equivalent to equality after quotienting. $\square$

Consequently, zpd depends only on the alternating bracket map $\beta$ on
$L/Z(L)$, i.e. only on $\dim L/Z(L)$, $\dim[L,L]$, and $\beta$.

## 2. Elementary decomposability facts

1. If $\dim U\le 3$, every element of $\Lambda^2U$ is decomposable. For
   $\dim U=3$, giving $U$ coordinates $e_1,e_2,e_3$, write
   $\omega=a\,e_1\wedge e_2+b\,e_1\wedge e_3+c\,e_2\wedge e_3$.
   Under the volume isomorphism $\Lambda^2U\cong U^*$, choose a nonzero
   $u\in\ker\omega$; then $\omega\wedge u=0$, which forces $\omega$ to be
   a multiple of $u\wedge v$ for some $v$. (This uses no characteristic
   hypothesis.)

2. For $\omega=\sum_{i<j}a_{ij}e_i\wedge e_j\in\Lambda^2(F^4)$ define the
   Pfaffian
   $$q(\omega)=a_{12}a_{34}-a_{13}a_{24}+a_{14}a_{23}.$$
   Every decomposable $\omega=u\wedge v$ satisfies $q(\omega)=0$ (the
   Plucker relation). Over any field the converse also holds, because the
   associated alternating $4\times4$ matrix has even rank and Pfaffian zero
   forces rank at most $2$.

3. **Hyperplane lemma.** Let $A$ be a nonzero alternating form on a finite-
   dimensional $U$ over any field, and let
   $K_A=\{\omega\in\Lambda^2U:A(\omega)=0\}$. Then $K_A$ is spanned by
   decomposable wedges $u\wedge v$ with $A(u,v)=0$.
   Indeed, put $A$ in canonical form with symplectic pairs
   $x_1,y_1,\dots,x_r,y_r$ satisfying $A(x_i,y_i)=1$, and a radical with
   basis $z_j$. All coordinate wedges except $x_i\wedge y_i$ are isotropic.
   The remaining relations
   $x_i\wedge y_i-x_j\wedge y_j$ are sums of isotropic decomposables, since
   $$(x_i+x_j)\wedge(y_i-y_j)
     =x_i\wedge y_i+x_j\wedge y_i-x_i\wedge y_j-x_j\wedge y_j$$
   and $A(x_i+x_j,y_i-y_j)=1-1=0$. (The identity is valid in every
   characteristic, including char $2$, where $-1=1$.)

4. **Hyperplane determinant lemma (arbitrary field).** Let
   $V=M_2(F)$ and $q(M)=\det M$. For every hyperplane
   $H\subset V$, the matrices $M\in H$ with $\det M=0$ span $H$.
   Proof: write $H=\{M:\operatorname{tr}(BM)=0\}$ for a nonzero
   $2\times2$ matrix $B$. A rank-one matrix $M=uv^T$ lies in $H$ iff
   $v^TBu=0$. Independent invertible changes of bases in the two copies
   of $F^2$ put $B$ in rank normal form.
   - If $\operatorname{rank}B=1$, take $B=\operatorname{diag}(1,0)$.
     The condition is $u_1v_1=0$. Taking $u_1=0$ or $v_1=0$ produces the
     coordinate matrices $E_{12},E_{21},E_{22}$, which span the
     hyperplane $M_{11}=0$.
   - If $\operatorname{rank}B=2$, take $B=I_2$. For every
     $u=(a,b)^T$, the vector $v=(-b,a)^T$ satisfies $v^Tu=0$, and
     $$uv^T=\begin{pmatrix}-ab&a^2\\-b^2&ab\end{pmatrix}.$$
     For $u=(1,0),(0,1),(1,1)$ these matrices give, respectively,
     $E_{12}$, $-E_{21}$, and
     $-E_{11}+E_{12}-E_{21}+E_{22}$. The three displayed rank-one
     matrices therefore span the three-dimensional space of matrices of
     trace zero, which is $H$ when $B=I_2$.
   The argument is valid in every characteristic, including $2$.

## 3. Nilpotent algebras of dimension at most four

**Theorem 1.** Every nilpotent Lie algebra of dimension at most $4$ over an
arbitrary field is zpd.

**Proof.** A nonzero finite-dimensional nilpotent Lie algebra has
$Z(L)\ne0$. Hence $\dim L/Z(L)\le3$. By Lemma 1, it suffices to span
$\ker\beta\subseteq\Lambda^2(L/Z(L))$, and every vector in this exterior
square is decomposable by fact 2.1. $\square$

**Proposition 1 (standard filiform algebras).** For $n\ge2$, let $F_n$ be
the standard filiform Lie algebra with basis $e_1,\dots,e_n$ and nonzero
brackets
$$[e_1,e_i]=e_{i+1}\qquad(2\le i\le n-1).$$
Then $F_n$ is zpd over every field.

**Proof.** For $n=2$ the algebra is abelian, and for $n=3$ it is the
$3$-dimensional Heisenberg algebra. For $n\ge4$, the center is $Fe_n$, and
$U=F_n/Fe_n$ has basis $\bar e_1,\dots,\bar e_{n-1}$. The induced bracket
map satisfies
$$\beta(\bar e_1\wedge\bar e_i)=e_{i+1}\quad(2\le i\le n-1),
\qquad
\beta(\bar e_i\wedge\bar e_j)=0\quad(2\le i<j\le n-1).$$
The elements $e_{i+1}$ ($2\le i\le n-1$) are linearly independent in
$F_n$. Consequently
$$\ker\beta=\operatorname{span}\{\bar e_i\wedge\bar e_j:2\le i<j\le n-1\},$$
which is spanned by the coordinate wedges themselves, all decomposable.
Lemma 1 gives zpd. $\square$

## 4. A five-dimensional nilpotent non-zpd algebra in every characteristic

Define the $5$-dimensional Lie algebra $L_5$ with basis
$e_1,e_2,e_3,e_4,e_5$ and nonzero brackets
$$[e_1,e_2]=e_3,\qquad [e_1,e_3]=e_4,\qquad
  [e_1,e_4]=e_5,\qquad [e_2,e_3]=e_5.$$
All other brackets vanish. Its center is $Fe_5$ (commuting with $e_1$
forces the coefficients of $e_2,e_3,e_4$ to vanish, and then commuting
with $e_2$ forces the coefficient of $e_1$ to vanish), and
$[L_5,L_5]=\operatorname{span}(e_3,e_4,e_5)$; the lower central series has
dimensions $5,3,2,1$, so $L_5$ is nilpotent of class $4$.

For $x=\sum x_ie_i$, $y=\sum y_ie_i$, put
$a_{ij}=x_iy_j-x_jy_i$ ($1\le i,j\le4$). Then
$$[x,y]=a_{12}e_3+a_{13}e_4+(a_{14}+a_{23})e_5.$$
Hence $[x,y]=0$ implies $a_{12}=a_{13}=0$ and $a_{14}+a_{23}=0$. The
$2\times4$ minors satisfy the Plucker identity
$$a_{12}a_{34}-a_{13}a_{24}+a_{14}a_{23}=0,$$
so $a_{14}a_{23}=0$. Together with $a_{23}=-a_{14}$ this gives
$a_{14}^2=0$, hence $a_{14}=0$.

Now define an alternating bilinear form
$\varphi:L_5\times L_5\to F$ by
$$\varphi(e_1,e_4)=1,\qquad
  \varphi(e_i,e_j)=0\ \text{for all other basis pairs }i<j.$$
For any commuting $x,y$ we have
$\varphi(x,y)=a_{14}=0$. Thus $\varphi$ vanishes on all commuting pairs.
On the other hand,
$$\omega=e_1\wedge e_4-e_2\wedge e_3\in M'_{L_5},
\qquad [\omega]=e_5-e_5=0,$$
while $\varphi(\omega)=1\ne0$. Therefore
$\operatorname{span}K'_{L_5}\ne M'_{L_5}$, and $L_5$ is not zpd.
This argument uses no division by $2$ and is valid over every field.

Equivalently, in $U=L_5/Z(L_5)$ with basis $\bar e_1,\dots,\bar e_4$,
the kernel of $\beta$ is
$$K_\beta=\operatorname{span}\{\bar e_1\wedge\bar e_4-\bar e_2\wedge\bar e_3,\
\bar e_2\wedge\bar e_4,\ \bar e_3\wedge\bar e_4\}.$$
The Pfaffian on this kernel equals $-a^2$ on the coefficient of
$\bar e_1\wedge\bar e_4-\bar e_2\wedge\bar e_3$, so decomposable vectors
in $K_\beta$ span only the last two basis vectors.

## 5. Two-step nilpotent algebras

**Theorem 2.** Over an algebraically closed field of arbitrary
characteristic, every two-step nilpotent Lie algebra of dimension at most
$6$ is zpd. The bound $6$ is sharp in every characteristic: the following
$7$-dimensional two-step nilpotent algebra is never zpd.

Let $L_7$ have basis $e_1,e_2,e_3,e_4,w_1,w_2,w_3$ with $w_1,w_2,w_3$
central and nonzero brackets
$$[e_1,e_4]=w_1,\quad [e_2,e_3]=-w_1,\quad
  [e_2,e_4]=w_2,\quad [e_3,e_4]=w_3.$$
Then $Z(L_7)=\operatorname{span}(w_1,w_2,w_3)$ and
$[L_7,L_7]$ also has dimension $3$. (For
$u=a_1e_1+\cdots+a_4e_4$, the condition $[u,e_4]=0$ gives
$a_1=a_2=a_3=0$, and then $[u,e_1]=0$ gives $a_4=0$; hence no nonzero
class modulo the central $W$ is central.) In
$U=L_7/Z(L_7)$ the kernel of $\beta$ is
$$\operatorname{span}\{\bar e_1\wedge\bar e_2,\
 \bar e_1\wedge\bar e_3,\
 \bar e_1\wedge\bar e_4+\bar e_2\wedge\bar e_3\}.$$
For a vector with coefficients
$a_{12},a_{13},a_{14}=c,a_{23}=c,a_{24}=a_{34}=0$, the Pfaffian is
$c^2$; hence every decomposable vector in the kernel has $c=0$, and the
decomposables span only a $2$-dimensional subspace of the $3$-dimensional
kernel. Explicitly, $\varphi(e_1,e_4)=1$ (all other basis values zero)
vanishes on commuting pairs, while
$e_1\wedge e_4+e_2\wedge e_3\in M'_{L_7}$ has value $1$. Thus $L_7$ is
non-zpd over every field.

**Proof of the positive assertion.** Let $L$ be two-step nilpotent,
$n=\dim L\le6$, and $U=L/Z(L)$, $d=\dim U$. Since $[L,L]\subseteq Z(L)$,
we have $w=\operatorname{rank}\beta\le\dim Z(L)=n-d$.

- If $d\le3$, Lemma 1 and fact 2.1 give zpd.
- If $d=4$, then $w\le n-4\le2$. For $w\le1$ this is fact 2.3 (valid in
  every characteristic). For $w=2$, $K_\beta$ has dimension $4$ in
  $\Lambda^2U$ ($\dim\Lambda^2U=6$). The Pfaffian $q$ on $\Lambda^2U$ is a
  nondegenerate quadratic form whose polar form $B$ is nondegenerate.
  The radical of $B|_{K_\beta}$ is
  $K_\beta\cap K_\beta^\perp$, of dimension at most
  $\dim K_\beta^\perp=2$; hence $\operatorname{rank}(B|_{K_\beta})\ge2$.
  We claim that the zero cone of $q|_{K_\beta}$ spans $K_\beta$. Otherwise
  it lies in a hyperplane $\{\ell=0\}\cap K_\beta$; since $F$ is
  algebraically closed and infinite, $\ell$ divides $q|_{K_\beta}$, say
  $q|_{K_\beta}=\ell m$. If $\ell$ and $m$ are independent, the zero cone
  is a union of two distinct hyperplanes and spans $K_\beta$. If they are
  proportional, then $q|_{K_\beta}=c\ell^2$, whose polar form has rank at
  most $1$ (rank $0$ in characteristic $2$), contradicting
  $\operatorname{rank}(B|_{K_\beta})\ge2$. Thus the zero cone spans
  $K_\beta$. By fact 2.2 each zero of $q$ in $\Lambda^2U$ is
  decomposable, proving zpd.
- If $d=5$, then $w\le n-5\le1$, again covered by fact 2.3.
- $d\ge6$ is impossible since $n\le6$ and $Z(L)\ne0$.

Thus all cases are zpd, and $L_7$ shows that dimension $6$ cannot be
raised to $7$. $\square$

**Corollary.** Over any field, every two-step nilpotent Lie algebra of
dimension at most $5$ is zpd. (For $n\le5$, the only case not already
covered by $d\le3$ is $d=4$ and $n-d\le1$, so $w\le1$ and fact 2.3
applies.) Also, the free two-step nilpotent Lie algebra on any generating
space $V$ is zpd over every field. Indeed, its center contains (and in the
free algebra equals) $[L,L]\cong\Lambda^2V$, and with $U=L/Z\cong V$ the
induced map $\beta:\Lambda^2V\to\Lambda^2V$ is the identity, so
$K_\beta=0$.

## 6. All five-dimensional nilpotent algebras over an arbitrary field

**Theorem 3.** Let $F$ be an arbitrary field, and let $L$ be a
$5$-dimensional nilpotent Lie algebra. Then $L$ is not zpd if and only if
$L$ is isomorphic to $L_5$ from Section 4.

**Proof.** Let $z=\dim Z(L)$.

If $z\ge2$, then $\dim L/Z(L)\le3$, so Lemma 1 and fact 2.1 give zpd.
Assume henceforth $z=1$. Since $L$ is nilpotent, its last nonzero lower
central term lies in both $Z(L)$ and $[L,L]$; thus
$Z(L)\subseteq[L,L]$. Put $w=\dim[L,L]$. Then $1\le w\le3$: indeed
$w=4$ would force $L=Fa\oplus[L,L]$, whence the induced map
$\operatorname{ad}a$ on $D/[D,D]$ ($D=[L,L]$) would be surjective and
nilpotent, so $D=[D,D]$, contradicting nilpotency of $D$.

- **$w=1$.** Then $L/Z$ is $4$-dimensional abelian. The map $\beta$ is a
  single alternating form on $U=L/Z$, so its kernel is covered by fact 2.3
  (valid over any field). Hence $L$ is zpd.

- **$w=2$.** Then $U=L/Z$ is $4$-dimensional nilpotent with
  $\dim[U,U]=1$. The derived line is central (otherwise the lower central
  series stabilizes), and the alternating bracket form has rank $2$; hence
  $U\cong H_3\oplus F$ and has a basis with
  $[\bar e_1,\bar e_2]=\bar e_3$ and all other brackets zero. Choose lifts
  $e_1,\dots,e_4$ and absorb central terms so that $[e_1,e_2]=e_3$.
  Writing $Z=Fz$, the other brackets are
  $$[e_1,e_3]=pz,\quad [e_1,e_4]=qz,\quad
    [e_2,e_3]=rz,\quad [e_2,e_4]=sz,\quad [e_3,e_4]=tz.$$
  The Jacobi identity on $(e_1,e_2,e_4)$ gives $t=0$; all other Jacobi
  relations are automatic. Since $w=2$, the tuple $(p,q,r,s)$ is nonzero.
  In coordinates $a_{ij}$ on $\Lambda^2U$, the kernel of $\beta$ is
  $$a_{12}=0,\qquad p\,a_{13}+q\,a_{14}+r\,a_{23}+s\,a_{24}=0,$$
  with $a_{34}$ free. Thus $K_\beta$ is
  $F(e_3\wedge e_4)\oplus H$, where $H$ is a hyperplane in the
  space with coordinates $(a_{13},a_{14},a_{23},a_{24})$ and the
  Pfaffian restricts to $a_{14}a_{23}-a_{13}a_{24}$, which is the
  determinant of
  $\begin{pmatrix}a_{14}&a_{24}\\ a_{13}&a_{23}\end{pmatrix}$.
  By fact 2.4 the determinant-zero vectors in this hyperplane span $H$
  over every field; by fact 2.2 they are decomposable. The extra vector
  $e_3\wedge e_4$ is decomposable. Hence $K_\beta$ is spanned by
  decomposables and $L$ is zpd. (This uses no hypothesis on the field.)

- **$w=3$.** Then $U=L/Z$ is $4$-dimensional with derived dimension $2$.
  It has a basis with
  $$[\bar e_1,\bar e_2]=\bar e_3,\qquad
    [\bar e_1,\bar e_3]=\bar e_4,$$
  all other brackets zero. (Uniqueness: write $D=[U,U]$ and $C=[U,D]$.
  Since $U$ is nilpotent, $C\ne D$; if $C=0$, then $D\subseteq Z(U)$ and
  the bracket would factor through $U/Z(U)$ of dimension at most $2$,
  giving a derived space of dimension at most $1$. Thus $\dim C=1$. Pick
  $z\in C$ and $v\in D\setminus C$. There is $x\in U$ with
  $[x,v]\ne0$. The subspace $D/C$ is one-dimensional and is generated by
  $[x,y]$ for some $y$ completing $x$ modulo $D$; replacing $v$ by
  $[x,y]$ (up to a multiple of $z$) makes $[x,y]=v$. Replacing $y$ by
  $y+tx$ preserving $v=[x,y]$ kills $[y,v]$. Scaling turns
  $[x,v]$ into $z$, giving the displayed basis.) Choose lifts and absorb
  central terms so that
  $[e_1,e_2]=e_3$ and $[e_1,e_3]=e_4$. Then
  $$[e_1,e_4]=\alpha z,\quad [e_2,e_3]=\beta z,\quad
    [e_2,e_4]=\gamma z,\quad [e_3,e_4]=\delta z.$$
  Jacobi on $(e_1,e_2,e_3)$ gives $\gamma=0$, and on $(e_1,e_2,e_4)$
  gives $\delta=0$. Thus $(\alpha,\beta)\ne(0,0)$ (because $w=3$). The
  kernel of $\beta$ is
  $$a_{12}=a_{13}=0,\qquad
    \alpha\,a_{14}+\beta\,a_{23}=0,$$
  with $a_{24},a_{34}$ free.
  - If $\alpha=0$ (and $\beta\ne0$), then $a_{23}=0$ and
    $K_\beta=\operatorname{span}(e_1\wedge e_4,e_2\wedge e_4,
    e_3\wedge e_4)$, spanned by decomposables.
  - If $\beta=0$ (and $\alpha\ne0$), then $a_{14}=0$ and
    $K_\beta=\operatorname{span}(e_2\wedge e_3,e_2\wedge e_4,
    e_3\wedge e_4)$, spanned by decomposables.
  - If $\alpha\beta\ne0$, then $a_{23}=-(\alpha/\beta)a_{14}$. For a
    decomposable vector in $K_\beta$, the Pfaffian is
    $a_{14}a_{23}=-(\alpha/\beta)a_{14}^2$; hence $a_{14}=0$ and
    $a_{23}=0$. Therefore decomposables in $K_\beta$ span only the
    $2$-dimensional space
    $\operatorname{span}(e_2\wedge e_4,e_3\wedge e_4)$, so $L$ is not
    zpd. Rescaling a basis preserving the two defining brackets (take
    $e_1'=e_1$, $e_2'=(\alpha/\beta)e_2$, and scale $e_3',e_4',z$
    accordingly) normalizes $\alpha=\beta\ne0$, after which dividing the
    central basis vector by this common scalar gives $\alpha=\beta=1$.
    Thus every such $L$ is isomorphic to $L_5$.

This exhausts all cases. $\square$

## 7. Exact checks and reproduction

The deterministic exact checker `check_nilpotent.py` in this directory:

- constructs $L_5$ and $L_7$ from their structure constants;
- verifies skew-symmetry, the Jacobi identity, center dimensions and
  derived dimensions using exact rational (`Fraction`) linear algebra;
- computes the induced bracket matrix and its kernel on
  $\Lambda^2(L/Z(L))$ over $\mathbb Q$ and over $\mathbb F_p$ for
  $p=2,3,5$;
- exhaustively enumerates all residual commuting pairs over
  $\mathbb F_2,\mathbb F_3,\mathbb F_5$, verifies that the alternating
  certificate vanishes on every commuting pair, and compares
  $\dim\operatorname{span}D_\beta$ with $\dim K_\beta$;
- checks the explicit element of $M'$ on which the certificate is
  nonzero.

Run from this directory:
```
python3 check_nilpotent.py
```
The observed output is:
```
L5 over Q: skew=True, Jacobi=True, dimZ=1, dimDerived=3, dimK_U=3
L7 over Q: skew=True, Jacobi=True, dimZ=3, dimDerived=3, dimK_U=3
L5 over F_2: ... dimK_U=3, commuting_pairs=64, dimSpanK_U=2 -> non-zpd
L5 over F_3: ... commuting_pairs=513, dimSpanK_U=2 -> non-zpd
L5 over F_5: ... commuting_pairs=6625, dimSpanK_U=2 -> non-zpd
L7 (2-step) over F_2: ... commuting_pairs=64, dimSpanK_U=2 -> non-zpd
L7 (2-step) over F_3: ... commuting_pairs=513, dimSpanK_U=2 -> non-zpd
L7 (2-step) over F_5: ... commuting_pairs=6625, dimSpanK_U=2 -> non-zpd
ALL CHECKS PASSED
```

The universal proofs above do not depend on the enumeration; the finite
enumeration is an independent exact certificate check.

## 8. Exact boundary of this run

- Over every field: all nilpotent Lie algebras of dimension $\le4$ are
  zpd, while the explicit $5$-dimensional nilpotent algebra $L_5$ is not
  zpd.
- Over an arbitrary field: the complete list of $5$-dimensional
  nilpotent non-zpd Lie algebras consists of the single isomorphism class
  $L_5$.
- For two-step nilpotent algebras over an algebraically closed field of
  arbitrary characteristic: all algebras of dimension $\le6$ are zpd, and
  the explicit $7$-dimensional algebra $L_7$ shows sharpness.
- Not settled here: all nilpotent dimensions $\ge6$ beyond the two-step
  boundary above, and two-step nilpotent algebras over non-algebraically-
  closed fields in the critical case $\dim L/Z=4$, $\dim[L,L]=2$
  (equivalently, $4$-dimensional subspaces of $\Lambda^2(F^4)$ whose
  Pfaffian zero cone may lack enough rational points).
