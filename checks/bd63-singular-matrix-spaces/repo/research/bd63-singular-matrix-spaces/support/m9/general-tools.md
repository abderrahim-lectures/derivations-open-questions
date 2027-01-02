# BD-63: general tools, scalar extension, and exact maximality tests

**Scope.** This note does not propose an $n\leq4$ classification. It proves the
field-independent dimension bound, separates pointwise from polynomial
singularity, gives an elementary adjugate obstruction to extensions, and records
the exact Eisenbud--Harris primitive-space terminology. It also gives an exact
$5$-dimensional maximal singular subspace of $M_3(\mathbf F_2)$ that is not
singular after scalar extension. All computations are reproduced by
`check_general_tools.py`.

Throughout $F$ is a field and $V\subseteq M_n(F)$ is a **linear** subspace.
The two notions below must not be identified over small finite fields.

* $V$ is **singular** if $\det A=0$ for every $A\in V$.
* If $A_1,\dots,A_d$ is a basis of $V$, then $V$ is **geometrically singular**
  if
  $$p_V(X_1,\dots,X_d):=\det(X_1A_1+\cdots+X_dA_d)$$
  is the zero polynomial. Equivalently, $V_{\bar F}:=\bar F\otimes_FV$ is a
  singular subspace of $M_n(\bar F)$.

The second condition is basis-independent. **Maximal** always means
inclusion-maximal among singular linear subspaces over the stated field, not
maximal-dimensional.

## 1. Left--right equivalence, transpose, and usable invariants

For $P,Q\in GL_n(F)$, put $V'=PVQ$. The identities
$$\det(PAQ)=\det(P)\det(A)\det(Q),\qquad
\ker(PAQ)=Q^{-1}\ker A$$
show that singularity, geometric singularity, maximality, dimension, the maximum
rank, and the full rank distribution are left--right invariant. Moreover, for
$$K(V)=\bigcap_{A\in V}\ker A,\qquad I(V)=\sum_{A\in V}\operatorname{im}A,$$
one has
$$K(PVQ)=Q^{-1}K(V),\qquad I(PVQ)=P I(V).$$
Thus $\dim K(V)$ and $\dim I(V)$ are invariants. The determinant polynomial is
also invariant up to a nonzero scalar and the linear coordinate change caused by
a change of basis of $V$:
$$p_{PVQ}=(\det P\,\det Q)\,p_V.$$
In particular, a space with $p_V\ne0$ cannot be left--right equivalent to a
geometrically singular space.

Transpose preserves singularity and maximality because $\det A^T=\det A$, but it
is **not** an additional left--right equivalence. It interchanges common-kernel
and common-left-kernel formulations. Similarity $V\mapsto PVP^{-1}$ is a proper
subrelation of $PVQ$ and gives a different classification problem.

For example, in dimension $n\geq2$, let
$$\mathcal K_n=\{A:Ae_1=0\}\quad\text{(first column zero)},\qquad
\mathcal H_n=\{A:e_1^TA=0\}\quad\text{(first row zero)}.$$
Both have dimension $n(n-1)$ and contain $\operatorname{diag}(0,1,\dots,1)$, of
rank $n-1$. They are singular. Also $\dim K(\mathcal K_n)=1$ whereas
$K(\mathcal H_n)=0$: for every $x\ne0$, a matrix with first row zero and
suitably chosen remaining rows satisfies $Ax\ne0$. Hence $\mathcal K_n$ and
$\mathcal H_n$ are not left--right equivalent, although
$\mathcal K_n^T=\mathcal H_n$.

## 2. The exact finite-field polynomial threshold

The following elementary lemma is the reason that field cardinality appears in
maximality criteria.

### Lemma 2.1 (vanishing on a finite grid)

Let $F=\mathbf F_q$.

1. A polynomial of total degree $<q$ that vanishes on all of $F^m$ is zero.
2. A **homogeneous** polynomial of degree $d\leq q$ that vanishes on all of $F^m$
   is zero.

**Proof.** Part 1 follows by induction on $m$: for each fixed value of the other
variables, the last univariate polynomial has more roots than its degree. For
part 2, induct on $m$. The case $m=1$ is evaluation at $1$. Write
$$p(x',x_m)=\sum_{j=0}^{d}x_m^j p_{d-j}(x'),$$
where $p_i$ is homogeneous of degree $i$. Since $p(x',0)=p_d(x')$ vanishes
everywhere, induction gives $p_d=0$. Consequently every remaining term contains
$x_m$, so $p(x',1)$ has degree at most $d-1<q$. It vanishes on $F^{m-1}$, hence
is zero by part 1; homogeneity then gives $p=0$. $\square$

For an infinite field the same conclusion holds with no degree restriction.
Since $p_V$ is homogeneous of degree $n$, we obtain the following precise
transfer statement.

### Proposition 2.2

If $F$ is infinite, or $F=\mathbf F_q$ with $q\geq n$, then a singular linear
subspace $V\subseteq M_n(F)$ is geometrically singular. If $q<n$, this
implication can fail.

The sharpness example is Draisma's diagonal family. Let $c_1,\dots,c_q$ list
$\mathbf F_q$, set $n=q+1$, and define
$$A=\operatorname{diag}(1,\dots,1,0),\qquad
B=\operatorname{diag}(c_1,\dots,c_q,1).$$
For $W=\langle A,B\rangle$,
$$\det(sA+tB)=t\prod_{i=1}^q(s+c_it).$$
This is a nonzero homogeneous polynomial of degree $q+1=n$, but it vanishes at
every $(s,t)\in\mathbf F_q^2$: if $t=0$ this is immediate, and otherwise
$s/t=-c_i$ for some $i$. Thus $W$ is singular but not geometrically singular.
The checker prints and evaluates the cases $q=2,3,5$ exactly.

## 3. A complete extension test, and its finite-field version

Fix a basis $A_1,\dots,A_d$ of $V$, take $B\in M_n(F)$, and write
$$p_{V,B}(x,t):=\det\!\left(\sum_{i=1}^dx_iA_i+tB\right).$$
Then, over **every** field,
$$V+FB\text{ is singular}\quad\Longleftrightarrow\quad
p_{V,B}(x,t)=0\text{ for every }(x,t)\in F^{d+1}. \tag{*}$$
If $F$ is infinite or $|F|\geq n$, Lemma 2.1 makes this equivalent to the
polynomial identity $p_{V,B}=0$. Consequently, under that field hypothesis,
$$V\text{ is maximal}\quad\Longleftrightarrow\quad
p_{V,B}\ne0\text{ for every }B\notin V.$$
When $|F|<n$, the polynomial identity is sufficient but not necessary for a
pointwise extension. One must use (*) itself, or an equivalent exhaustive
finite-grid test.

This yields a simple exact certificate format over a finite field: for each coset
$V+B\ne V$, exhibit $A\in V$ and $t\in F$ with $\det(A+tB)\ne0$. If no such
coset remains, $V$ is maximal. Checking only one-dimensional extensions
suffices, since every strictly larger linear subspace contains one.

### 3.1. An exact maximality certificate for the exceptional $J_3(\mathbf F_2)$

In $M_3(\mathbf F_2)$, let
$$W=\langle E_{11}+E_{22},\ E_{21},\ E_{22}+E_{33},\ E_{31},\ E_{32}\rangle.$$
This is the known exceptional space $J_3(\mathbf F_2)$, not a newly claimed
class. Indeed, de Seguins Pazzis defines $J_3(\mathbf F_2)$ as the lower
triangular trace-zero matrices
$$\begin{pmatrix}a&0&0\\c&b&0\\d&e&a+b\end{pmatrix};$$
the substitutions $a=x$, $b=x+z$, $c=y$, $d=u$, $e=v$ identify it with $W$.
The new computation here is the explicit outside-coset witness certificate and
its scalar-extension interpretation.
Its general element is
$$M(x,y,z,u,v)=
\begin{pmatrix}
x&0&0\\
y&x+z&0\\
u&v&z
\end{pmatrix},\qquad
\det M=xz(x+z).$$
Thus $\dim W=5$, every $\mathbf F_2$-point of $W$ is singular, but $p_W$ is not
the zero polynomial. The exact rank distribution of its $32$ elements is
$$\begin{array}{c|cccc}\operatorname{rank}&0&1&2&3\\ \hline
\#&1&5&26&0.\end{array}$$

There are $512-32=480$ matrices outside $W$. The file
`bd63-f2-maximal-witnesses.txt` lists, for every such matrix $X$, a matrix
$Y=X+A$ with $A\in W$ and $\det Y=1$ in $\mathbf F_2$. Therefore none of the
$480$ spaces $W+\mathbf F_2X$ is singular, and $W$ is maximal. Of the $480$
witnesses, $312$ have $Y\ne X$; the others are already invertible themselves.

On the other hand, for $\lambda\in\mathbf F_4\setminus\{0,1\}$,
$$M(1,0,\lambda,0,0)=\operatorname{diag}(1,1+\lambda,\lambda)$$
has determinant $\lambda(1+\lambda)\ne0$. Hence even $W_{\mathbf F_4}$ is not
singular. This proves all of the following without appeal to a classification:

* maximality over $F$ does not imply geometric singularity;
* the algebraically closed $n=3$ list is not a complete list over $\mathbf F_2$;
* having dimension $5$, the same as a full compression space $C(1,2)$ in
  $M_3$, does not rescue equivalence: $W$ cannot be $P\!-\!Q$ equivalent to any
  geometrically singular space, because $p_W\ne0$.

## 4. Adjugate/rank-neutral directions: what they prove and what they do not

For $A,B\in M_n(F)$, expand formally
$$\det(A+tB)=\sum_{k=0}^n c_k(A,B)t^k.$$
The first two coefficients are
$$c_0(A,B)=\det A,\qquad c_1(A,B)=\operatorname{tr}(\operatorname{adj}(A)B).$$
The second identity is the formal derivative of the determinant, valid in every
characteristic. If $\operatorname{rank}A=n-1$, then
$\operatorname{adj}(A)=v\ell$ for nonzero $v\in\ker A$ and a nonzero row vector
$\ell$ with $\ell A=0$. Hence
$$\operatorname{tr}(\operatorname{adj}(A)B)=\ell Bv,$$
and
$$\operatorname{tr}(\operatorname{adj}(A)B)=0
\quad\Longleftrightarrow\quad B\ker A\subseteq\operatorname{im}A. \tag{**}$$
If $\operatorname{rank}A\leq n-2$, then $\operatorname{adj}(A)=0$, so such
points give no first-order information.

Assume now that $V$ contains a rank $n-1$ matrix and define the linear space
$$\operatorname{RND}_F(V):=\{B:B\ker A\subseteq\operatorname{im}A
\text{ for every }A\in V\text{ of rank }n-1\}.$$
Equivalently, intersect the hyperplanes $c_1(A,B)=0$.

### Theorem 4.1 (first-order obstruction)

Let $F$ be infinite, or let $|F|\geq n$, and let $V$ be singular of maximum rank
$n-1$. Then:

1. $V\subseteq\operatorname{RND}_F(V)$;
2. if $V+FB$ is singular, then $B\in\operatorname{RND}_F(V)$;
3. therefore $\operatorname{RND}_F(V)=V$ implies that $V$ is maximal.

**Proof.** By Proposition 2.2, singularity of $V+FB$ implies that
$\det(sA+tB)$ is identically zero for all $A\in V$. Setting $s=1$ and taking the
coefficient of $t$ gives $c_1(A,B)=0$. This proves part 2; part 1 is the case
$B\in V$, and part 3 is immediate. $\square$

There is also a scalar-extension version with **no cardinality assumption**. If
$V$ is geometrically singular, define $\operatorname{RND}_{\bar F}(V)$ using all
rank $n-1$ matrices in $V_{\bar F}$. Every direction $B\in M_n(\bar F)$ giving a
geometrically singular line extension lies in it. Consequently
$\operatorname{RND}_{\bar F}(V)=V_{\bar F}$ implies maximality of $V_{\bar F}$
among singular $\bar F$-subspaces.

**This does not, by itself, imply maximality of $V$ over $F$.** If $|F|<n$, an
$F$-pointwise extension need not be geometrically singular, so it need not give
an extension over $\bar F$. The descent is valid if $F$ is infinite or
$|F|\geq n$, by Proposition 2.2, but is false without such a hypothesis, as
Counterexample 4.3 shows.

This is an elementary determinant-only formulation of Draisma's rank-neutral
direction criterion. It does not say that the condition is necessary. More
importantly, membership in the tangent intersection is not sufficient for an
extension: higher coefficients $c_2,\dots,c_n$ may obstruct it.

### Counterexample 4.2 (all fields)

Let $n=3$, $A=E_{12}+E_{23}$, and $V=FA$. Every nonzero matrix in $V$ has rank
$2$. Since $A^2=E_{13}$ and $A^3=0$,
$$\operatorname{adj}(xA)=x^2E_{13},\qquad
\operatorname{tr}(\operatorname{adj}(xA)I)=0.$$
Thus $I\in\operatorname{RND}_F(V)$. But
$$\det(xA+tI)=t^3,$$
so $V+FI$ is not singular over any field. First-order neutrality is only a
filter. Under Theorem 4.1's field hypothesis, an exact pointwise-maximality
proof can use the stronger equality $\operatorname{RND}=V$. The algebraic-closure
version addresses geometric maximality only. For pointwise maximality over a
small finite field one must analyze higher-coefficient conditions or, exactly,
use the finite-grid test (*); even the $F$-rational equality
$\operatorname{RND}_F(V)=V$ has not been shown to be sufficient there. Checking
a few tangent hyperplanes and finding their intersection nonempty is never a
completeness argument.

Draisma explicitly lists the discrepancy between rank-criticality and
$V=\operatorname{RND}(V)$ as a question for further investigation; this note
makes no necessity claim.

### Counterexample 4.3 (geometric maximality does not descend to $\mathbf F_2$)

Let $F=\mathbf F_2$ and let $V\subset M_4(F)$ consist of
$$M(a,b,c,d)=
\begin{pmatrix}
c&d&0&0\\
0&0&c&d\\
a&0&b&0\\
0&a&0&b
\end{pmatrix}.$$
This is the reduction of Eisenbud--Harris's displayed family (12). Exact
expansion gives $\det M=0$ identically, and $M(0,1,0,1)$ has rank $3$. Over
$\bar{\mathbf F}_2$, its adjugate is
$$\operatorname{adj}M=
\begin{pmatrix}
abd&b^2d&bcd&bd^2\\
abc&b^2c&bc^2&bcd\\
a^2d&abd&acd&ad^2\\
a^2c&abc&ac^2&acd
\end{pmatrix}.$$
The tangent polynomial $\operatorname{tr}(\operatorname{adj}(M)X)$ must vanish
at every rank-$3$ parameter point. Since that locus is nonempty and Zariski-open,
all its coefficient linear forms vanish. There are $12$ coefficient forms, and
exact row reduction over $\mathbf F_2$ gives rank $12$. Hence
$\dim\operatorname{RND}_{\bar F}(V)=16-12=4$. The four basis vectors of $V$
satisfy them, so $\operatorname{RND}_{\bar F}(V)=V_{\bar F}$, and the first
paragraph above proves $V_{\bar F}$ geometrically maximal.

Nevertheless, put
$$B=\begin{pmatrix}
0&0&0&0\\
0&1&0&0\\
0&1&0&0\\
0&0&0&0
\end{pmatrix}.$$
Then $B\notin V$, because every matrix in $V$ has zero $(2,2)$ entry, but exact
expansion in characteristic $2$ gives
$$\det(M+tB)=tbc(b+c).$$
This is a nonzero polynomial vanishing at every point of $\mathbf F_2^5$ (all
$32$ evaluations are checked). Thus $V+\mathbf F_2B$ is a strictly larger
singular space over $\mathbf F_2$. Geometric maximality over the algebraic
closure therefore does not repair the small-field descent without the
cardinality hypothesis.

## 5. Sharp dimension bound over an arbitrary field

### Theorem 5.1

Every singular linear subspace $V\subseteq M_n(F)$, over any field $F$, has
$$\dim V\leq n(n-1).$$
The spaces $\mathcal K_n$ and $\mathcal H_n$ show that the bound is sharp.

The proof below uses only finite-dimensional linear algebra and does not extend
scalars. The key extraction step is isolated because it is also easy to verify
exhaustively on small matrix spaces.

### Lemma 5.2 (extraction)

Write $A\in M_n(F)$ with upper-left $(n-1)\times(n-1)$ block $K$. If
$$\operatorname{rank}A<n\quad\text{and}\quad
\operatorname{rank}(A+E_{nn})<n,$$
then $\operatorname{rank}K<n-1$.

**Proof.** Suppose $K$ were invertible. The first $n-1$ rows of $A$ are then
linearly independent. Since both $A$ and $A+E_{nn}$ are singular, each of their
last rows is a linear combination of those same first $n-1$ rows. Subtracting
shows that the last row of $E_{nn}$ is also such a combination. Its nonzero
combination coefficients give a nonzero row vector $y$ with $y^TK=0$, a
contradiction. $\square$

### Proof of Theorem 5.1

Induct on $n$; the case $n=1$ is immediate. Regard matrices as maps $U\to X$,
where $\dim U=\dim X=n$. For $0\ne y\in X$, define
$$S_y:=V\cap\operatorname{Hom}(U,Fy).$$
If $S_y=0$ for some $y$, then
$$\dim V\leq n^2-\dim\operatorname{Hom}(U,Fy)=n(n-1).$$
If $\dim S_y=n$ for every nonzero $y$, then $V$ contains every rank-one map
$f\otimes y$, hence all of $\operatorname{Hom}(U,X)$, contrary to singularity.
It remains to consider $0<d:=\dim S_y<n$ for some $y$.

Choose a nonzero $f\otimes y\in S_y$. Choose bases so that $f(e_n)=1$,
$f(e_i)=0$ for $i<n$, and $y$ is the last output basis vector. Then
$E_{nn}\in V$. For $A\in V$, let $K(A)$ be its upper-left
$(n-1)\times(n-1)$ block and let $C(A)$ be the remaining first $n-1$ entries of
its last column. Both $A$ and $A+E_{nn}$ belong to $V$ and are singular, so
Lemma 5.2 gives $\operatorname{rank}K(A)<n-1$. Thus $K(V)$ is a singular
subspace of $M_{n-1}(F)$, and induction gives
$$\dim K(V)\leq(n-1)(n-2).$$
The kernel of $A\mapsto(K(A),C(A))$ is exactly $S_y$: it consists precisely of
the maps in $V$ whose first $n-1$ rows vanish, equivalently whose image lies in
$Fy$. Therefore
$$\begin{aligned}
\dim V
&\leq \dim K(V)+(n-1)+d\\
&\leq(n-1)(n-2)+(n-1)+(n-1)=n(n-1).
\end{aligned}$$
This completes the proof. $\square$

### Equality in the bound

Dieudonné's equality theorem, restated with the affine exceptional case made
explicit in de Seguins Pazzis's Theorem 1.1, says that an affine singular space
of dimension $n(n-1)$ has a common nonzero kernel vector, or its transpose does,
with the sole exceptional affine alternative $n=|F|=2$. That alternative is not
a linear subspace. Consequently, a **linear** $V$ of dimension $n(n-1)$ is,
after left--right equivalence, either $\mathcal K_n$ or $\mathcal H_n$:
containment in the corresponding full space followed by equality of dimensions
proves equality. For $n\geq2$, these are precisely two left--right equivalence
classes, distinguished by $\dim K(V)$, and transpose interchanges them. Their
maximality also follows directly from Theorem 5.1.

The equality statement in this paragraph is cited, not reproved here. The
inequality and sharpness are fully proved above.

## 6. Degeneracy, primitive parts, and compression: exact terminology

### Proposition 6.1 (degenerate maximal spaces are compression spaces)

Let $V$ be maximal singular over an arbitrary field, with $K(V)$ and $I(V)$ as
in Section 1.

1. If $K(V)\ne0$, choose $0\ne x\in K(V)$. Then
   $$V=\{A:Ax=0\},\qquad K(V)=Fx.$$
2. If $I(V)\ne F^n$, choose a hyperplane $H$ containing $I(V)$. Then
   $$V=\{A:\operatorname{im}A\subseteq H\},\qquad I(V)=H.$$

**Proof.** Both displayed full spaces are singular and contain $V$, so the
equalities with $V$ follow immediately from inclusion-maximality. For the full
space in part 1, the common kernel is exactly $Fx$; for the full space in part
2, the total image is exactly $H$. $\square$

Thus, before applying a theorem with a nondegeneracy hypothesis, every
**degenerate maximal** input can be removed as one of these two full compression
types. No scalar-extension, cardinality, or prior rank-$n-1$ assertion is needed
for this reduction.

### Primitive parts after Eisenbud--Harris

Eisenbud--Harris work over an **algebraically closed field** in Section 1 of
their paper. Let $M\subseteq\operatorname{Hom}(U,X)$ have maximum rank $k$.
For subspaces $U'\subseteq U$ and $X'\subseteq X$, let
$$\pi=\pi_{U',X'}:\operatorname{Hom}(U,X)\longrightarrow
\operatorname{Hom}(U',X/X')$$
be restriction followed by quotient. Their definition, equation (7) on page 139,
is that $M$ is **primitive** if there is no pair
$(U',X')\ne(U,X)$ such that
$$\operatorname{rank}\bigl(\pi^{-1}(\pi(M))\bigr)=\operatorname{rank}(M). \tag{7}$$
The saturation $\pi^{-1}(\pi(M))$ is essential; omitting it changes the
definition. If $M$ is not primitive, one can iterate such projections until
$M'=\pi(M)$ is primitive; $M'$ is called a **primitive part**. Primitive parts
need not be unique.

If $k'=\operatorname{rank}\pi(M)$, the block-matrix construction behind
Eisenbud--Harris's displayed rank formula, with the ambient rank included, gives
$$\operatorname{rank}\pi^{-1}(\pi(M))
=\min\!\left\{\dim U,\dim X,\;
k'+\operatorname{codim}U'+\dim X'\right\}.$$
Indeed, $\operatorname{rank}A\leq\operatorname{rank}\pi(A)+
\operatorname{codim}U'+\dim X'$ proves the upper bound. Conversely, put a
rank-$k'$ member of $\pi(M)$ in normal form and fill the remaining arbitrary
blocks with independent coordinate pivots on a complement of $U'$ and into $X'$;
this attains the sum, or the full ambient rank when the sum exceeds it. The cap
is essential. For example, if $U'=0$ and $X'$ is a hyperplane in square
size $n\geq3$, the saturation is all of $M_n$ and has rank $n$, whereas the
uncapped sum is $2n-1$. Whenever
$k'+\operatorname{codim}U'+\dim X'\leq\min(\dim U,\dim X)$,
condition (7) is the compression equality
$$k=k'+\operatorname{codim}U'+\dim X';$$
in general one must retain the capped equation. In the rank-$n-1$ application
below, condition (7) forces the uncapped branch, since $n-1<n$.
A compression space in their sense is one whose primitive part is zero. It need
not itself be a full space of all maps satisfying a compression condition;
full maximal compression spaces are a special case.

For a singular $n\times n$ space of maximum rank $k=n-1$, if a primitive part
is zero, put $a=\dim X'$ and $b=\dim U'$. Then $k'=0$ and
$$n-1=(n-b)+a,\qquad\text{so }b=a+1.$$
Moreover $M$ maps $U'$ into $X'$, so $M$ is contained in the full compression
space $C(a,a+1)$. Since $b=a+1$, that full space is singular. Thus, if $M$ is
maximal, the containment already forces $M=C(a,a+1)$. Proving maximality of the
full compression space itself is a separate question, but is not needed for this
deduction.

This reduction does not claim that a primitive part of a maximal singular space
is itself maximal, nor that it is unique, nor that bounded-rank classification
automatically settles inclusion-maximality. Those steps require separate
arguments. Likewise, applying Eisenbud--Harris to a finite field requires a
scalar-extension argument; their algebraic-closedness hypothesis is not
removable merely by restating the matrix normal forms.

## 7. Exact checker and reproduction

From this member's directory, run:

```bash
python3 check_general_tools.py | tee general-tools-exact-output.txt
```

The command uses only SymPy symbolic integer arithmetic and exact prime-field
elimination. It checks:

* the tangent counterexample $\operatorname{tr}(\operatorname{adj}(xA)I)=0$
  but $\det(xA+tI)=t^3$;
* Counterexample 4.3 in full: $\det M=0$, a rank-$3$ witness, the rank-$12$
  adjugate system and its four-dimensional nullspace, $B\notin V$, the line
  determinant $tbc(b+c)$, and all $32$ of its $\mathbf F_2$ evaluations;
* the diagonal families for $q=2,3,5$, including every finite-grid evaluation;
* the $\mathbf F_2$ space $W$, its rank distribution and determinant polynomial,
  and all $480$ maximality witnesses;
* Lemma 5.2 exhaustively for $(n,q)=(2,2),(2,3),(3,2),(3,3),(4,2)$, totaling
  $6+15+248+4563+34624$ tested matrices;
* dimensions, generic ranks, and the common-kernel invariant for
  $\mathcal K_n,\mathcal H_n$ with $n=2,3,4$.

The finite checks of Lemma 5.2 are supplemental; the general proof is given
above. The output ends with `ALL CERTIFICATES PASSED`. The witness file has 480
records and SHA-256
`459496ef6db1d7a482efe63c226a13501e0dcfcd568c90da9f25e6b0a3648d24`.

## Sources checked

* Clément de Seguins Pazzis,
  [The classification of large spaces of matrices with bounded rank](https://arxiv.org/abs/1004.0298), Theorems 4 and 5 and the displayed
  definition $J_3(\mathbf F_2)=T_3^-(\mathbf F_2)\cap\mathfrak{sl}_3(\mathbf F_2)$
  in §1.3. The parameter identification in §3.1 above was checked directly
  against that display. The independent witness proof does not use Theorem 5.
* Jan Draisma, [Small maximal spaces of non-invertible matrices](https://arxiv.org/abs/math/0407240), Proposition `SuffRND`, the finite-field
  `ex:2dim`, and the closing question about the RND discrepancy. Local source:
  `research/bd63-singular-matrix-spaces/literature/draisma.tex`.
* David Eisenbud and Joe Harris,
  [Vector spaces of matrices of low rank](https://doi.org/10.1016/0001-8708(88)90054-0), page 139, equation (7), including the algebraic-closedness
  assumption on page 136 and the nonuniqueness warning on page 140. Local PDF
  and text are in `research/bd63-singular-matrix-spaces/literature/`.
* Clément de Seguins Pazzis,
  [A connection between Schur and Dieudonné's theorems on spaces of bounded rank matrices](https://arxiv.org/abs/2409.19631), Theorems 1.1 and 2.1. Local source:
  `research/bd63-singular-matrix-spaces/literature/dsp2024/main.tex`.

No completeness claim for $n=4$, no classification for $n\geq5$, and no Lean
formalization is made here.
