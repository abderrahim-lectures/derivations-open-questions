# Zero-Jordan-product preservers on $M_2$ and $M_3$

This note settles the surjective additive (equivalently, in prime characteristic, linear) case in matrix sizes $n=2$ and $n=3$, where Corollary 7.21 of Bresar--Chebotar--Martindale stops at $n\ge 4$, and records the exact characteristic-$2$ obstruction in size $2$.  All finite computations quoted below use exact integer arithmetic and are reproduced in `verify_finite.py` / `verify_finite.out`.

## 0. Definitions and the known theorem

Let $A,B$ be associative algebras (or rings). Put
$$x\circ y=xy+yx.$$
A map $\alpha:A\to B$ is **zero-Jordan-product preserving** if
$$x\circ y=0\quad (x,y\in A)\quad\Longrightarrow\quad \alpha(x)\circ\alpha(y)=0.$$
It is **additive** if it is a homomorphism of additive groups.  A **Jordan homomorphism** is an additive map preserving $\circ$; a **Jordan automorphism** is a bijective Jordan homomorphism.  A **unital** Jordan homomorphism satisfies $\alpha(1)=1$.

The known matrix theorem (Chebotar--Ke--Lee--Zhang 2006; Functional Identities, Lemma 7.19, Theorem 7.20, Corollary 7.21) says the following.

* If $R,Q$ are unital rings with $1/2$, $B=M_n(R)$ with $n\ge 3$, and $\alpha:B\to Q$ is additive and zero-Jordan-product preserving, then $\alpha$ preserves all finite sums of Jordan products: $\sum_i x_i\circ y_i=0$ implies $\sum_i \alpha(x_i)\circ\alpha(y_i)=0$.  In particular,
  $$\alpha(x)\circ\alpha(y)= \frac12\,\alpha(1)\circ\alpha(x\circ y)\qquad(x,y\in B). \tag{0.1}$$
* If moreover $B^\alpha$ is $4$-free in $Q$, then $x^\alpha=\lambda x^\sigma$ with $\lambda$ central in $Q$ and $\sigma$ a Jordan homomorphism.
* For $B=Q=M_n(R)$ surjective, $4$-freeness is automatic for $n\ge 4$, giving $x^\alpha=\lambda x^\sigma$ with $\lambda\in Z(M_n(R))$ and $\sigma$ a Jordan homomorphism.

Equation (0.1) follows because $(\tfrac12 I)\circ(x\circ y)=x\circ y$ and $\alpha$ preserves equal Jordan products.

---

## 1. A quadratic-cone lemma

Let $F$ be a field with $\operatorname{char}F\ne2$, and let
$$H=\mathfrak{sl}_2(F)=\{A\in M_2(F):\operatorname{tr}A=0\},\qquad q(A)=\det A.$$
If $A=aI+A_0$ and $B=bI+B_0$ ($a,b\in F$, $A_0,B_0\in H$), then $A\circ B$ decomposes as
$$A\circ B=(2ab+\operatorname{tr}(A_0B_0))I+2aB_0+2bA_0. \tag{1.1}$$
In particular, for $A_0,B_0\in H$,
$$A_0\circ B_0=\operatorname{tr}(A_0B_0)I,\qquad A_0^2=-\det(A_0)I. \tag{1.2}$$
A $2\times2$ matrix $N$ satisfies $N^2=0$ iff $\operatorname{tr}N=0$ and $\det N=0$.  The square-zero matrices span $H$: this is immediate for $a_{12},a_{21}$ and for $a_{11}-a_{22}$, since
$$\begin{pmatrix}1&1\\-1&-1\end{pmatrix}^2=0,\qquad
\begin{pmatrix}1&-1\\1&-1\end{pmatrix}^2=0,
\quad\text{and their sum is }2(a_{11}-a_{22}). \tag{1.3}$$

### Lemma 1.1 (cone preservers)
Assume $\operatorname{char}F\ne2$, $T\in\operatorname{GL}(H)$ is $F$-linear, and
$$q(TA)=0\quad\text{whenever }q(A)=0.$$
Then there exists $\lambda\in F^*$ such that
$$q(TA)=\lambda q(A)\qquad(A\in H). \tag{1.4}$$

#### Proof
Choose coordinates $A=\begin{pmatrix}z&x\\-y&-z\end{pmatrix}$, for which $q=\det A=xy-z^2$.  The $F$-points of the conic $q=0$ are
$$[x:y:z]=[s^2:t^2:st],\qquad [s:t]\in\mathbf P^1(F),$$
including $[1:0:0]$ at $t=0$ and $[0:1:0]$ at $s=0$.

Put $R(s,t)=q(TA(s,t))$ after the above parametrization.  Since $A(s,t)^2=0$ and hence $q(A(s,t))=0$, the quadratic form $q\circ T$ vanishes on this conic, so $R$ is a binary quartic vanishing at every point of $\mathbf P^1(F)$.  If $|F|>4$ (in particular if $F$ is infinite), a quartic cannot have more than four roots, hence $R\equiv0$.  The substitution map from quadratic forms in $(x,y,z)$ to binary quartics in $(s,t)$ sends
$$x^2,y^2,z^2,xy,xz,yz\longmapsto s^4,t^4,s^2t^2,s^2t^2,s^3t,st^3,$$
whose kernel is exactly the one-dimensional space $\mathbf F\,(xy-z^2)=\mathbf F\,q$.  Therefore $q\circ T=\mu q$.  Since $T$ is invertible and $q$ is nonzero, $\mu\ne0$.

For $F=\mathbf F_3$, $\mathbf P^1(\mathbf F_3)$ has only four points, but direct exact enumeration over all $|GL_3(3)|=11232$ matrices gives exactly $48$ invertible matrices preserving the $8$ nonzero points of the cone, and each is a similitude $q(TA)=\lambda q(A)$.  This is checked in `verify_finite.py` (`check_f3_cone_similitudes`).  $\square$

---

## 2. Size $n=2$, characteristic $\ne2$: the standard theorem holds

### Theorem 2.1
Let $F$ be a field, $\operatorname{char}F\ne2$, and let $\alpha:M_2(F)\to M_2(F)$ be $F$-linear (automatic for every additive map when $F$ is a prime field $\mathbf Q$ or $\mathbf F_p$).  If $\alpha$ preserves zero Jordan products and is surjective, then
$$\alpha(X)=\lambda\,\sigma(X)\qquad(X\in M_2(F)) \tag{2.1}$$
for some $\lambda\in F^*$ and some unital Jordan automorphism $\sigma$ of $M_2(F)$.  Equivalently, after choosing a basis,
$$\sigma(X)=A X A^{-1}\quad\text{or}\quad \sigma(X)=A X^{\mathsf T}A^{-1}$$
for some $A\in GL_2(F)$.  Conversely, every map of the form (2.1) has the required property.

#### Proof
Let $\mathcal C=\{N\in M_2(F):N^2=0\}$ and let $H=\{A:\operatorname{tr}A=0\}$.

**Step 1: $\alpha(H)=H$ and $\alpha$ kills no nonzero $H$-element.**  If $N^2=0$, then $N\circ N=2N^2=0$, so $\alpha(N)^2=0$.  Thus $\alpha(\mathcal C)\subseteq\mathcal C\subseteq H$.  By (1.3), $\mathcal C$ spans $H$, so $\alpha(H)\subseteq H$.  Since $\alpha$ is a linear bijection, $\alpha(H)=H$.  Put $L=\alpha|_H$; then $L\in GL(H)$ and $L$ maps the cone $q=0$ into itself.  Lemma 1.1 gives a $\lambda\in F^*$ with
$$\det(L(A))=\lambda\det A\qquad(A\in H). \tag{2.2}$$
Consequently the polar form is scaled by $\lambda$:
$$\operatorname{tr}(L(A)L(B))=\lambda\operatorname{tr}(AB)\qquad(A,B\in H). \tag{2.3}$$

**Step 2: the image of $1$.**  Write uniquely
$$\alpha(I)=cI+C,\qquad c\in F,\ C\in H.$$
Choose $a\in F^*$ and put $A=\operatorname{diag}(a,-a)\in H$.  Then
$$X=aI+A=\operatorname{diag}(2a,0),\qquad Y=aI-A=\operatorname{diag}(0,2a)$$
satisfy $X\circ Y=0$.  Put $\beta=\alpha(I)=cI+C$ and $M=a\beta$, $N=L(A)$.  By (1.2),
$$\alpha(X)=M+N,\qquad \alpha(Y)=M-N.$$
Since $2\ne0$, $(M+N)\circ(M-N)=2(M^2-N^2)$, so the preservation condition is $M^2=N^2$.  Now
$$M^2=a^2(c^2-\det C)I+2a^2c\,C,\qquad N^2=-\det(N)I=\lambda a^2 I,$$
where the last equality uses $\det A=-a^2$ and (2.2).  Comparing the $FI$- and $H$-components (the sum $FI\oplus H$ is direct because $\operatorname{char}F\ne2$) gives
$$cC=0,\qquad c^2-\det C=\lambda. \tag{2.4}$$
If $c=0$, then $\alpha(FI)\subseteq H$ and $\alpha(H)=H$, so $\operatorname{im}\alpha\subseteq H$, contradicting surjectivity (if $C=0$, then (2.4) gives $\lambda=0$, also impossible).  Therefore $c\ne0$, and (2.4) gives $C=0$ and $\lambda=c^2$.

**Step 3: $\sigma=c^{-1}\alpha$ is a Jordan automorphism.**  Define $\sigma(X)=c^{-1}\alpha(X)$.  Then $\sigma(I)=I$ and $\sigma|_H=c^{-1}L$ preserves the polar form by (2.3) and (2.2) with $\lambda=c^2$.  If $X=aI+A$, $Y=bI+B$ with $A,B\in H$, then (1.1) gives
$$\sigma(X)\circ\sigma(Y)
 = (2ab+\operatorname{tr}(\sigma A\,\sigma B))I+2a\sigma B+2b\sigma A
 = \sigma\bigl((2ab+\operatorname{tr}(AB))I+2aB+2bA\bigr)
 = \sigma(X\circ Y).$$
Thus $\sigma$ is a unital bijective Jordan homomorphism, i.e. a Jordan automorphism of $M_2(F)$.

**Step 4: Jordan automorphisms of $M_2(F)$.**  A classical elementary fact (and a special case of the Herstein--Jacobson theorem) says that a unital Jordan automorphism of $M_2(F)$, $\operatorname{char}F\ne2$, is an automorphism or an anti-automorphism.  Here is a short proof.  A Jordan automorphism preserves squares and hence sends the two primitive orthogonal idempotents $e_{11},e_{22}$ to a pair of orthogonal primitive idempotents summing to $I$; after conjugating by an inner automorphism we may assume $\sigma(e_{11})=e_{11}$ and $\sigma(e_{22})=e_{22}$.  The square-zero elements in the off-diagonal Peirce space of $e_{11}$ are precisely the two lines $Fe_{12}$ and $Fe_{21}$.  Preservation of square-zero and of the anticommutator $e_{12}\circ e_{21}=I$ shows that $\sigma$ either fixes both lines, in which case $\sigma(e_{12})=t e_{12}$, $\sigma(e_{21})=t^{-1}e_{21}$ and $\sigma=\operatorname{Ad}_{\operatorname{diag}(t,1)}$, or swaps them, in which case $\sigma$ is $\operatorname{Ad}_{\operatorname{diag}(t,1)}$ composed with transposition.  Hence $\sigma$ is an automorphism or anti-automorphism.  The converse is clear. $\square$

### Corollary 2.2 (finite-field count)
For $F=\mathbf F_q$ with $q$ odd, the number of $F$-linear bijective preservers of $M_2(\mathbf F_q)$ is
$$2(q-1)q(q^2-1). \tag{2.5}$$
Indeed, $|PGL_2(q)|=q(q^2-1)$, the automorphism and anti-automorphism cosets are disjoint and each has that size, and $\lambda\in F^*$.  For $q=3$ this predicts $2\cdot2\cdot3\cdot8=96$.  An independent exhaustive check of all $3^{16}=43\,046\,721$ linear endomorphisms of $M_2(\mathbf F_3)$ gives $1617$ preservers in total, with rank distribution
$$1,\ 320,\ 624,\ 576,\ 96\quad(\text{ranks }0,1,2,3,4),$$
hence exactly $96$ bijective ones; see `enum_m2f3.c` and `enum_m2f3.out`.

#### Remark 2.3 (two nonstandard phenomena when surjectivity is dropped)
1. On any $M_2(F)$, image contained in a square-zero line gives trivial preservers $\alpha(X)=f(X)N$ with $N^2=0$.
2. There are rank-$3$ preservers with image $H$ that are not scalar multiples of Jordan maps.  Explicitly, let $\operatorname{char}F\ne2$, let $C\in H$ with $\det C\ne0$, and let $L\in GL(H)$ satisfy
   $$\det(L(A))=-\det(C)\det(A).$$
   Define
   $$\alpha(aI+A)=aC+L(A)\qquad(a\in F,A\in H). \tag{2.6}$$
   A direct check using the zero-pair list in (1.1) shows that $\alpha$ preserves zero Jordan products: for an orthogonal pair $A,B\in H$ the images stay orthogonal by the similitude property, while a nonzero pair with both scalar parts is a scalar multiple of $(X,\operatorname{adj}X)$ and gives
   $$(aC+L(A))\circ(aC-L(A))=2\bigl((aC)^2-L(A)^2\bigr)=0.$$
   Its image is $H$, so it is never surjective and is not of the form $\lambda\sigma$ (its value at $I$ is $C\in H$, not scalar).
   For $F=\mathbf F_3$, take $C=\operatorname{diag}(1,-1)$ ($\det C=2$, $-\det C=1$) and $L=\operatorname{id}$; this is verified exhaustively on all $81$ matrices in `verify_finite.py` (`check_m2_f3_exotic_rank3`).

---

## 3. Size $n=2$, characteristic $2$: complete linear classification

In characteristic $2$, $x\circ y=xy+yx=xy-yx=[x,y]$.  Thus preserving zero Jordan products is exactly preserving commuting pairs.

### Theorem 3.1
Let $F$ be a field with $\operatorname{char}F=2$, and let $\alpha:M_2(F)\to M_2(F)$ be an $F$-linear map (automatic for additive maps when $F=\mathbf F_2$).  Then $\alpha$ is a bijective zero-Jordan-product preserver if and only if
$$\alpha(I)=\lambda I\quad\text{for some }\lambda\in F^*.\tag{3.1}$$
(Equivalently, $\alpha(\langle I\rangle)=\langle I\rangle$.)  In particular there are far more such maps than scalar multiples of Jordan automorphisms.

#### Proof
Necessity: $I$ commutes with every matrix.  If $\alpha$ is onto, then $\alpha(I)$ commutes with all of $M_2(F)$, hence lies in $Z(M_2(F))=FI$.  Since $\alpha$ is injective, $\alpha(I)\ne0$, so (3.1) holds.

Sufficiency: Suppose $\alpha(I)=\lambda I\ne0$ and $\alpha$ is an $F$-linear bijection.  For any non-scalar $X\in M_2(F)$, its centralizer is $F[X]=FI+FX$ (its minimal polynomial has degree $2$): indeed, if $Y$ commutes with $X$ and $X$ is not scalar, comparing in a basis in which $X$ is cyclic shows $Y\in F X+FI$.  Hence
$$X\circ Y=0\iff Y\in FI+FX.$$
Since $\alpha(\mu I)=\mu\alpha(I)=\mu\lambda I$ and $\alpha(FX)=F\alpha(X)$, we get
$$Y\in FI+FX \iff \alpha(Y)\in FI+F\alpha(X)\iff \alpha(X)\circ\alpha(Y)=0.$$
For scalar $X$ both sides are automatic.  Thus $\alpha$ preserves zero Jordan products. $\square$

### Corollary 3.2 (counts)
Let $F=\mathbf F_q$ with $q=2^m$.  The number of $F$-linear bijective zero-Jordan-product preservers of $M_2(F)$ is
$$(q-1)\,q^3\,|GL_3(q)|. \tag{3.2}$$
For $F=\mathbf F_2$ this is $1\cdot 8\cdot 168=1344$.  Exact exhaustive enumeration of all $65\,536=2^{16}$ additive maps $M_2(\mathbf F_2)\to M_2(\mathbf F_2)$ gives:

* total additive preservers: $9088$;
* ranks: rank $4$: $1344$, rank $3$: $4872$, rank $2$: $2646$, rank $1$: $225$, rank $0$: $1$;
* all $1344$ bijective preservers fix $I$ and are precisely all additive bijections with $\alpha(I)=I$;
* only $48$ are Jordan maps (verified in the same exhaustive enumeration), so $1296$ bijective additive preservers are not of Jordan type at scalar $1$.

These numbers are reproduced by `verify_finite.py` (`enumerate_m2_f2`).  Note that $48$ agrees with the fact that the unital Jordan maps detected by the associative Jordan product in char $2$ are not simply automorphisms and anti-automorphisms, because $x\circ x=0$ loses the square.

### Explicit nonstandard counterexample over $\mathbf F_2$
Define
$$\alpha(X)=X+\operatorname{tr}(X)\,E_{12}\qquad(X\in M_2(\mathbf F_2)),\tag{3.3}$$
where $E_{12}=\begin{pmatrix}0&1\\0&0\end{pmatrix}$.  Since $\operatorname{tr}(E_{12})=0$, the map $\alpha$ is an involution ($\alpha^2=\operatorname{id}$), hence a bijective additive map, and $\alpha(I)=I$.  By Theorem 3.1 it preserves zero Jordan products.  It is not a Jordan map: taking $X=E_{22}$ and $Y=E_{21}$, one has
$$\alpha(E_{22}\circ E_{21})=\alpha(E_{21})=E_{21},$$
whereas
$$\alpha(E_{22})\circ\alpha(E_{21})=(E_{22}+E_{12})\circ E_{21}=I+E_{21}\ne E_{21}$$
(explicitly, in the coordinates $(a,b,c,d)$ of $\begin{pmatrix}a&b\\c&d\end{pmatrix}$, the two sides are $(0,0,1,0)$ and $(1,0,1,1)$).  As $\mathbf F_2^*=\{1\}$, this also shows directly that (3.3) is not of the form $\lambda\sigma$ with $\sigma$ Jordan.

---

## 4. Size $n=3$, characteristic $\ne2$: the standard theorem also holds

The point here is that the $4$-freeness hypothesis used for general $n$ is not needed for surjective endomorphisms of $M_3$ in characteristic $\ne2$.

### Lemma 4.1 (linear preservers of the rank-one nilpotent cone)
Let $F$ be a field with $\operatorname{char}F\ne2$, put
$$H=\{X\in M_3(F):\operatorname{tr}X=0\},\qquad \mathcal C=\{N\in H:N^2=0\}.$$
If $T\in GL(H)$ is $F$-linear and $T(\mathcal C)\subseteq\mathcal C$, then there exist $A\in GL_3(F)$ and $\lambda\in F^*$ such that either
$$T(X)=\lambda A X A^{-1}\qquad(X\in H) \tag{4.1}$$
or
$$T(X)=\lambda A X^{\mathsf T}A^{-1}\qquad(X\in H). \tag{4.2}$$

#### Proof
For $3\times3$ matrices, $N^2=0$ implies $\operatorname{rank}N\le1$ (because $\operatorname{im}N\subseteq\ker N$), and conversely every rank-one matrix $uv^{\mathsf T}$ with $v^{\mathsf T}u=0$ is square-zero.  The set $\mathcal C$ is irreducible of affine dimension $4$ when the field is infinite; hence an invertible linear image of it inside itself has the same dimension and equals it.  For finite fields injectivity between finite sets of the same cardinality gives the same conclusion.  Thus $T(\mathcal C)=\mathcal C$ (the equality is not strictly needed for the finite-subspace argument below, but simplifies the incidence map).

The maximal linear subspaces contained in $\mathcal C$ have dimension $2$, and are exactly the two families
$$P_u=\{u v^{\mathsf T}:v\in F^3,\ v^{\mathsf T}u=0\},\qquad
Q_v=\{u v^{\mathsf T}:u\in F^3,\ v^{\mathsf T}u=0\}, \tag{4.3}$$
indexed by lines $[u],[v]\in\mathbf P^2(F)$.  Indeed, if $A=uv^{\mathsf T}$ and $B=u'v'^{\mathsf T}$ lie in a linear subspace of $\mathcal C$, then $(A+B)^2=AB+BA=0$.  If $u,u'$ are independent and $v,v'$ are independent, this forces $v^{\mathsf T}u'=v'^{\mathsf T}u=0$, so both $v,v'$ lie in the $1$-dimensional space $\langle u,u'\rangle^\perp$, a contradiction.  Hence every nonzero pair in the subspace shares its image line or its coimage line, and dimension at most $2$; the spaces (4.3) attain dimension $2$.

Therefore $T$ permutes the set $\{P_u,Q_v\}$ of maximal subspaces.  The intersection graph of these subspaces is the point-line incidence graph of the projective plane: $P_u\cap Q_v$ is one-dimensional exactly when $v^{\mathsf T}u=0$, and is zero otherwise.  This bipartite graph is connected, so $T$ either preserves the two families globally or swaps them globally.

In the first case it induces a projective collineation of $\mathbf P^2(F)$ and its dual.  By the fundamental theorem of projective geometry there are $A\in GL_3(F)$ and $\sigma\in\operatorname{Aut}(F)$ such that the induced maps are $[u]\mapsto[A\sigma(u)]$ and $[v]\mapsto[A^{-\mathsf T}\sigma(v)]$.  Here is the justification of the companion automorphism and the inverse-transpose linear part.  If the dual family had companion $\tau$ and invertible linear part $B$, put $h=\tau\sigma^{-1}$ and $C=B^{\mathsf T}A$.  Incidence preservation says
$$r^{\mathsf T}z=0\quad\Longrightarrow\quad h(r)^{\mathsf T}Cz=0.$$
As $r$ runs over $z^\perp$, the vector $h(r)$ runs over the plane $h(z)^\perp$ (because $h$ is a field automorphism applied entrywise and preserves the dot product equation).  Hence $Cz$ spans the orthogonal complement of $h(z)^\perp$, so $Cz$ is proportional to $h(z)$ for every $z\in F^3$.  Every field automorphism fixes $0$ and $1$, so testing $z=e_1,e_2,e_3$ and then $e_1+e_2,e_1+e_3$ first shows that $C$ is a scalar matrix.  Now take arbitrary $t\in F$ and $z=e_1+t e_2$: since $Cz=\lambda z$ is proportional to $h(z)=(1,h(t),0)^{\mathsf T}$, the proportionality factor must be $1$, giving $h(t)=t$.  Thus $h=\operatorname{id}_F$, i.e. $\tau=\sigma$, and $C$ is scalar, so $B$ is a scalar multiple of $A^{-\mathsf T}$ (absorbed into $c$ below).  After replacing $T$ by $X\mapsto A^{-1}T(X)A$, we obtain, on rank-one nilpotents,
$$T'(uv^{\mathsf T})=c(u,v)\,\sigma(u)\sigma(v)^{\mathsf T},\qquad v^{\mathsf T}u=0, \tag{4.4}$$
where $\sigma$ is applied entrywise and $c(u,v)\in F^*$.  For fixed $u$, linearity on $P_u$ and independence of two vectors in $u^\perp$ show that $c(u,v)$ is independent of the line $[v]$; choosing a line different from $[v]$ also handles scalar multiples of $v$.  Thus $c(u,v)=c(u)$.  Applying the same argument on each $Q_v$ shows that it depends only on the line $[v]$, and incidence between $P_u$ and $Q_v$ together with connectedness of the incidence graph forces a single constant $\lambda\in F^*$.  Hence
$$T'(X)=\lambda\,\sigma(X)\qquad(X\in\mathcal C). \tag{4.5}$$
The rank-one nilpotents span $H$ (the matrices $E_{ij}$ for $i\ne j$ and $E_{11}-E_{22}$ all lie in their span), so (4.5) holds on all of $H$.  Since $T'$ is $F$-linear, for every $r\in F$ and every nonzero $X\in\mathcal C$,
$$\lambda\sigma(rX)=T'(rX)=rT'(X)=r\lambda\sigma(X),$$
so $\sigma(r)=\sigma(1)r=r$ (entrywise $\sigma(rX)=\sigma(r)\sigma(X)$ and $\sigma(1)=1$).  Thus $\sigma=\operatorname{id}_F$, and $T'=\lambda\,\operatorname{id}_H$, which gives (4.1).

If $T$ swaps the two families, composing with the transpose map (which also preserves $\mathcal C$ and swaps the families) reduces to the first case and gives (4.2). $\square$

### Theorem 4.2
Let $F$ be a field with $\operatorname{char}F\ne2$.  Let $\alpha:M_3(F)\to M_3(F)$ be surjective and $F$-linear (this is automatic for additive maps when $F=\mathbf Q$ or $F$ is a prime field).  If $\alpha$ preserves zero Jordan products, then
$$\alpha(X)=\lambda\,\sigma(X)\qquad(X\in M_3(F)) \tag{4.6}$$
for some $\lambda\in F^*$ and some unital Jordan automorphism $\sigma$ of $M_3(F)$.  Every unital Jordan automorphism of $M_3(F)$, $\operatorname{char}F\ne2$, is an automorphism or an anti-automorphism of the associative algebra (Jacobson--Herstein).

#### Proof
Let $H=\{X:\operatorname{tr}X=0\}$ and $\mathcal C$ be the square-zero cone.

**Step 1: reduction to the identity on $H$.**  If $N^2=0$, then $N\circ N=0$, so $\alpha(N)^2=0$.  Thus $\alpha(\mathcal C)\subseteq\mathcal C\subseteq H$.  The rank-one nilpotents span $H$, so $\alpha(H)\subseteq H$; surjectivity and linear dimension give $\alpha(H)=H$.  Hence $T=\alpha|_H\in GL(H)$ satisfies the hypotheses of Lemma 4.1; after composing $\alpha$ with an automorphism or anti-automorphism of $M_3(F)$ (which preserves and reflects the zero-Jordan-product relation), we may assume
$$\alpha(X)=\lambda X\qquad(X\in H) \tag{4.7}$$
with $\lambda\ne0$.

**Step 2: force $\alpha(I)$ to be scalar.**

*If $\operatorname{char}F=3$*: then $\operatorname{tr}(I)=3=0$, so $I\in H$ and (4.7) immediately gives $\alpha(I)=\lambda I$.

*If $\operatorname{char}F\ne3$*: write uniquely $\alpha(I)=cI+C$ with $C\in H$.  For any $X=\operatorname{diag}(a,-a,0)$ ($a\ne0$) set
$$Y=I+Y_0,\qquad Y_0=\operatorname{diag}(-1,-1,2)\in H.$$
Then $X\circ Y=2X+X\circ Y_0=0$.  Using (4.7), the preservation property gives
$$0=\alpha(X)\circ\alpha(Y)
 =\lambda X\circ\bigl(cI+C+\lambda Y_0\bigr)
 =\lambda\bigl(X\circ C+2(c-\lambda)X\bigr).$$
As $X$ varies over all conjugates of $\operatorname{diag}(a,-a,0)$ ($a\in F^*$), these matrices span $H$: the diagonal elements give $E_{11}-E_{22}$, and conjugating by $I+tE_{12}$ gives
$$(I+tE_{12})\operatorname{diag}(1,-1,0)(I+tE_{12})^{-1}
 =\operatorname{diag}(1,-1,0)-2tE_{12},$$
hence all $E_{ij}$ ($i\ne j$) lie in the span.  Consequently
$$X\circ C=\kappa X\qquad\text{for all }X\in H,\quad \kappa=2(\lambda-c).$$
Taking $X=E_{ij}$ ($i\ne j$), direct matrix computation forces $C$ to be diagonal and the diagonal entries $\gamma_1,\gamma_2,\gamma_3$ to satisfy $\gamma_i+\gamma_j=\kappa$ for all $i\ne j$; hence all $\gamma_i$ are equal to some $\gamma$ and $\kappa=2\gamma$.  Since $\operatorname{tr}C=0$, we get $3\gamma=0$.  As $\operatorname{char}F\ne3$, $\gamma=0$, so $C=0$ and $\kappa=0$; then $2(\lambda-c)=0$ gives $c=\lambda$.  Thus again $\alpha(I)=\lambda I$.

**Step 3: use the known degree-$2$ Jordan-product identity.**  Since $n=3\ge3$ and $1/2\in F$, Lemma 7.19 quoted in Section 0 applies to $\alpha$: it preserves all finite sums of Jordan products.  Hence, with $u=\alpha(I)=\lambda I$,
$$\alpha(X)\circ\alpha(Y)=\frac12\,u\circ\alpha(X\circ Y)
 =\lambda\,\alpha(X\circ Y)\qquad(X,Y\in M_3(F)).$$
Define $\sigma=\lambda^{-1}\alpha$.  Then
$$\sigma(X)\circ\sigma(Y)=\sigma(X\circ Y)\qquad(X,Y\in M_3(F)).$$
Since $\alpha$ is a linear bijection and $\sigma(I)=I$, $\sigma$ is a unital Jordan automorphism.  Undoing the composition with the automorphism/anti-automorphism from Step 1 gives (4.6).  Finally, the Jacobson--Herstein theorem identifies every unital Jordan automorphism of $M_3(F)$ ($\operatorname{char}F\ne2$) with an associative automorphism or anti-automorphism. $\square$

### Corollary 4.3
On $M_2(F)$ and $M_3(F)$, $\operatorname{char}F\ne2$, the conclusion of Corollary 7.21 holds for every $F$-linear surjective map, and hence for every additive surjective map when $F=\mathbf Q$ or $F$ is a prime field.  No counterexample exists in these dimensions under the stated hypotheses; the $n\ge4$ bound in the general theorem is a limitation of the $4$-freeness proof, not of the assertion in dimensions $2,3$ (except for characteristic $2$, where Theorem 3.1 and the explicit map (3.3) show a drastic failure).

---

## 5. Scope and open points

* The results above cover **surjective** additive/F-linear maps.  Non-surjective maps have trivial square-zero-image families, and Remark 2.3 exhibits a rank-$3$ nonstandard preserver on $M_2(F)$ in odd characteristic.
* For non-prime fields $F$ (e.g. $\mathbf F_4$), an additive map is only $\mathbf F_p$-linear.  Theorems 2.1 and 4.2 are stated for $F$-linear maps there; classifying merely $\mathbf F_p$-linear additive maps on $M_n(\mathbf F_{p^m})$ is a separate problem (the characteristic-$2$ case of size $2$ is additionally constrained by Theorem 3.1 when $F$-linear).
* Characteristic $2$ and size $n\ge3$ is not treated here; there $x\circ y=[x,y]$, so the problem becomes linear commutativity preservation, which has different exceptional families (see findings of other members).
* No Lean formalization is claimed.

## 6. Exact finite checks

Run `python3 verify_finite.py` in this directory (and optionally compile `enum_m2f3.c` with `gcc -O3`).  All programs use only exact integer arithmetic.  The Python output is:

```
M2(F2) exhaustive (zpairs, good, bijective, Jordan, ranks): (88, 9088, 1344, 48, {0: 1, 1: 225, 2: 2646, 3: 4872, 4: 1344})
explicit F2 non-Jordan witness: ((0, 0, 0, 1), (0, 0, 1, 0), (0, 0, 1, 0), (1, 0, 1, 1), (0, 0, 1, 0))
M2(F3) rank-3 exotic (pairs, rank): (417, 3)
sl2(F3) cone lemma (nonzero cone, |GL3|, preservers): (8, 11232, 48)
conic parametrization over F5 (projective points checked): 6
```

The first line is an exhaustive check of all $65\,536$ additive endomorphisms of $M_2(\mathbf F_2)$ (the number $88$ is the number of ordered zero-Jordan-product pairs, including zero pairs).  The fourth line verifies the only small-field exception in Lemma 1.1 by enumerating all of $GL_3(\mathbf F_3)$, and the final line checks the conic parametrization used in Lemma 1.1 over $\mathbf F_5$.  Finally, `enum_m2f3.out` records the exhaustive $M_2(\mathbf F_3)$ count quoted in Corollary 2.2.
