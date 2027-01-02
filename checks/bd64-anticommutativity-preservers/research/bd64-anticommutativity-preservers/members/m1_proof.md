# Zero-Jordan-product preservers on square-zero local algebras and exterior algebras

**Author:** member `m1` of swarm `smycx8gwo` (direction `d8`).
**Scope.** This note settles a family of associative algebras that is disjoint from
the full-matrix theorem of Chebotar--Ke--Lee--Zhang (and from triangular/incidence
algebras): finite-dimensional local algebras with square-zero radical, and exterior
algebras.  The results include a complete classification of linear maps from every
square-zero local algebra to an arbitrary algebra, a complete classification of
*arbitrary* self-maps of square-zero local algebras, a classification of linear maps
from exterior algebras to square-zero local algebras, and three explicit failures of
the standard form `T=lambda*sigma` when additivity or surjectivity is dropped or when
the source is an exterior algebra.

## 0. Conventions and exact definition

Let $K$ be a field.  An algebra is a unital associative $K$-algebra.  We write
$1$ for its identity.  The Jordan product is always
$$x\circ y=xy+yx .$$
A map $T:A\to B$ between $K$-algebras **preserves zero Jordan products** (is a
*zJ-preserver*) if
$$x\circ y=0 \quad\Longrightarrow\quad T(x)\circ T(y)=0 \qquad(x,y\in A). \tag{0.1}$$
No additivity, surjectivity or unitality is assumed unless explicitly stated.
A linear map $\sigma:A\to B$ is a **Jordan homomorphism** if
$\sigma(x\circ y)=\sigma(x)\circ\sigma(y)$ for all $x,y\in A$ (in
characteristic $\ne2$, for linear maps this is equivalent to
$\sigma(x^2)=\sigma(x)^2$ by polarization).

A map called **linear** below is $K$-linear.  For $K$ a prime field $\mathbb F_p$ or
$K=\mathbb Q$, every additive group homomorphism between $K$-vector spaces is
$K$-linear: this is immediate for $\mathbb F_p$, and over $\mathbb Q$ use
$nT(x/n)=T(x)$.  Thus every statement stated for linear maps holds verbatim for
additive maps over prime fields or $\mathbb Q$.  General additive-but-not-linear
maps over fields such as $\mathbb R$ are not covered (see the wall in Section 10).

All vector spaces in the structural theorems may be finite-dimensional; we say where
finite dimension is used.  All explicit finite checks use exact modular arithmetic.

---

## 1. Square-zero local algebras: definition and zero-pair structure

Let $V$ be a $K$-vector space.  Define
$$L_V\;=\;K1\oplus V,\qquad V^2=0,$$
with multiplication
$$(a1+u)(b1+v)=ab\,1+av+bu \qquad(a,b\in K,\ u,v\in V). \tag{1.1}$$
This is a commutative unital local algebra with maximal ideal (radical) $V$ and
$V^2=0$.  For $\dim V=1$ it is the dual numbers $K[\varepsilon]/(\varepsilon^2)$,
and for $\dim V=2$ it is $K[x,y]/(x,y)^2$.

### Proposition 1.1 (zero-Jordan pairs in $L_V$; $\operatorname{char}K\ne2$)
For $x=a1+u$ and $y=b1+v$ in $L_V$,
$$x\circ y=2\bigl(ab\,1+av+bu\bigr).$$
Consequently $x\circ y=0$ if and only if $ab=0$ and $av+bu=0$.  If $x,y$ are both
nonzero, this happens exactly when $x,y\in V$.  Thus the set of ordered
zero-Jordan pairs is
$$\{(0,y):y\in L_V\}\ \cup\ \{(x,0):x\in L_V\}\ \cup\ \{(u,v):u,v\in V\}. \tag{1.2}$$

**Proof.** The formula for $x\circ y$ is immediate from (1.1).  If $a\ne0$, then
$ab=0$ forces $b=0$, and then $av+bu=av=0$ forces $v=0$, so $y=0$.  Symmetrically
$b\ne0$ forces $x=0$.  Hence for nonzero $x,y$ one has $a=b=0$, i.e. $x,y\in V$;
conversely $V\circ V\subseteq V^2=0$. $\square$

### Proposition 1.2 (char 2)
If $\operatorname{char}K=2$, then $L_V$ is commutative, so
$$x\circ y=2xy=0\qquad\text{for all }x,y\in L_V. \tag{1.3}$$
Thus the source relation is universal.

---

## 2. Arbitrary maps from $L_V$ to an arbitrary algebra

### Theorem 2.1 (exact criterion without additivity; $\operatorname{char}K\ne2$)
Let $B$ be any associative $K$-algebra and $T:L_V\to B$ an arbitrary map.  Then $T$
preserves zero Jordan products if and only if
$$\begin{aligned}
\text{(i)}&\quad T(u)\circ T(v)=0 &&\text{for all }u,v\in V,\\
\text{(ii)}&\quad T(0)\circ T(y)=0 &&\text{for all }y\in L_V.
\end{aligned} \tag{2.1}$$
There is no further condition.  In particular additivity is not needed for this
criterion.

**Proof.** By (1.2), the only source zero pairs are $(u,v)\in V\times V$,
$(0,y)$ and $(x,0)$.  Since the Jordan product is symmetric in its arguments,
$(0,y)$ and $(x,0)$ both give (ii), while $V\times V$ gives (i). $\square$

### Theorem 2.2 (complete classification of linear maps; $\operatorname{char}K\ne2$)
Let $B$ be any associative $K$-algebra and let $T:L_V\to B$ be $K$-linear.  Put
$W=T(V)$.  Then $T$ preserves zero Jordan products if and only if
$$W\circ W=0,\quad\text{i.e.}\quad w\circ w'=0\ \text{for all }w,w'\in W. \tag{2.2}$$
Equivalently, every such $T$ has the unique normal form
$$T(a1+u)=a\,c+\phi(u) \qquad(a\in K,\ u\in V), \tag{2.3}$$
where $c=T(1)\in B$ is arbitrary and $\phi:V\to W$ is a surjective linear map onto a
Jordan-zero subspace $W\subseteq B$.  There is no condition on $c$ and no relation
between $c$ and $W$.

If in addition $T$ is surjective onto $B$, then
$$B=W+Kc, \qquad W\circ W=0, \qquad W=\operatorname{im}\phi,\quad \dim W\le\dim V. \tag{2.4}$$
Conversely, every choice of a Jordan-zero subspace $W\subseteq B$, an element $c\in B$
with $B=W+Kc$, and a surjective linear map $\phi:V\to W$ produces a surjective
zJ-preserver by (2.3).  Thus (2.4) is a complete classification of possible
surjective linear zJ-preservers out of $L_V$.

**Proof.** Since $T$ is linear, $T(0)=0$ and condition (ii) of (2.1) is automatic.
Condition (i) says precisely that the linear subspace $W=T(V)$ satisfies
$W\circ W=0$.  Writing $T(a1+u)=ac+T(u)$ gives (2.3).  The surjectivity statements
are immediate from $\operatorname{im}T=Kc+W$ and the rank-nullity fact that a linear
surjection $V\twoheadrightarrow W$ exists exactly when $\dim W\le\dim V$. $\square$

> **Consequence.** The classification is genuinely broad: over a field with $2\ne0$,
> a linear map out of $L_V$ may send the radical $V$ to *any* Jordan-zero subspace of
> the target and may send $1$ to an arbitrary target element.  For target $B=L_V$
> this still forces $T(V)\subseteq V$ (see Theorem 3.1), but for $B=M_n(K)$ it permits
> any Jordan-zero subspace $W$ (for example a strictly block-upper-triangular
> square-zero subspace), and for an exterior target $B=\Lambda(U)$ it permits the
> odd-parity subspace $\bigoplus_{d\text{ odd}}E_d$ (Section 5).

---

## 3. Self-maps of $L_V$: arbitrary and linear

### Theorem 3.1 (all arbitrary self-maps; $\operatorname{char}K\ne2$)
An arbitrary map $T:L_V\to L_V$ preserves zero Jordan products if and only if
$$\begin{aligned}
\text{(a)}&\quad T(V)\subseteq V,\\
\text{(b)}&\quad T(0)\in V,\\
\text{(c)}&\quad T(0)=0\quad\text{or}\quad T(L_V)\subseteq V.
\end{aligned} \tag{3.1}$$
The condition (a) includes $u=0$, so (b) is partly redundant, but (b) also follows
directly from $T(0)^2=0$; we keep it for clarity.

**Proof.** Necessity of (a): for $u\in V$, we have $u\circ u=2u^2=0$.  Hence
$T(u)\circ T(u)=2T(u)^2=0$, so $T(u)^2=0$ in $L_V$.  An element $a1+w$ of $L_V$
satisfies $(a1+w)^2=a^2 1+2aw$, hence its square is zero only if $a=0$ (as $K$ is a
field and $2\ne0$ is not even needed for this step), i.e. $T(u)\in V$.  This proves
(a).  Pairing $0$ with $0$ gives $T(0)^2=0$, hence $T(0)\in V$: (b).
Pairing $0$ with every $y$ gives $T(0)\circ T(y)=0$.  Write $T(0)=c\in V$ and
$T(y)=b1+w$.  Then
$$c\circ(b1+w)=2c(b1+w)=2bc .$$
Since $2\ne0$ and $K$ is a field, this vanishes for all $y$ iff either $c=0$ or every
scalar part $b$ is zero, which is (c).
Conversely, assume (a),(b),(c).  For a source zero pair in $V\times V$, (a) gives
images in $V$, whose products vanish because $V^2=0$.  For a pair $(0,y)$, either
$T(0)=0$ and there is nothing to prove, or $T(0)\ne0$, in which case (c) gives
$T(y)\in V$ and again $T(0)\circ T(y)\in V^2=0$.  By (1.2) these are all source zero
pairs. $\square$

### Corollary 3.2 (linear self-maps)
A $K$-linear map $T:L_V\to L_V$ preserves zero Jordan products iff
$$T(V)\subseteq V, \tag{3.2}$$
with $T(1)\in L_V$ completely arbitrary.  If $T$ is also surjective, then necessarily
$T(0)=0$ and
$$T(V)=V, \qquad T(1)=a1+w\ \text{with }a\ne0,\ w\in V. \tag{3.3}$$
(Equivalently, $T(1)$ is a unit of $L_V$ and $T|_V$ is any surjective linear
endomorphism of $V$.)

**Proof.** For linear $T$, $T(0)=0$, so Theorem 3.1 leaves only $T(V)\subseteq V$;
conversely Theorem 2.2 with target $L_V$ also shows that any subspace
$W\subseteq L_V$ with $W\circ W=0$ lies in $V$, because every element of such a $W$
has square zero.  If $T$ is surjective, write $T(1)=a1+w$ and $W=T(V)\subseteq V$.
Then $\operatorname{im}T=K(a1+w)+W$.  If $a=0$, this lies in $V$, not surjective.
Thus $a\ne0$.  Because $a1+w$ is not in $V$ and $W\subseteq V$, the sum is direct of
dimensions $1+\dim W$; surjectivity onto $L_V=K1\oplus V$ forces $W=V$.  The converse
is immediate. $\square$

### Theorem 3.3 (surjective linear self-maps always have the standard form)
Let $\operatorname{char}K\ne2$, and let $T:L_V\to L_V$ be a surjective $K$-linear
zJ-preserver.  Set $\lambda=T(1)=a1+w$ (so $a\ne0$ by (3.3)).  Define
$$\sigma:L_V\to L_V,\qquad \sigma(1)=1,\quad
\sigma(u)=a^{-1}T(u)\ \ (u\in V). \tag{3.4}$$
Then $\sigma$ is a unital $K$-algebra endomorphism (hence a Jordan homomorphism),
$\lambda$ is central in $L_V$, and
$$T=\lambda\,\sigma. \tag{3.5}$$
Conversely, if $\sigma:L_V\to L_V$ is a unital algebra endomorphism and
$\lambda\in L_V$ has nonzero scalar part, then $\lambda\sigma$ is a linear
zJ-preserver, and it is surjective iff $\sigma(V)=V$.

**Proof.** By (3.3), $T(V)\subseteq V$ and $T|_V$ is onto $V$, so $\sigma(V)\subseteq V$
and $\sigma(V)=V$ (when surjectivity is included).  Additivity and linearity of
$\sigma$ are clear.  For $x=b1+v$, $y=c1+u$,
$$\begin{aligned}
\sigma(xy)&=\sigma(bc\,1+bu+cv)
=bc\,1+b\,\sigma(u)+c\,\sigma(v),\\
\sigma(x)\sigma(y)&=(b1+\sigma(v))(c1+\sigma(u))
=bc\,1+b\,\sigma(u)+c\,\sigma(v)+\sigma(v)\sigma(u).
\end{aligned}$$
Since $\sigma(v)\sigma(u)\in V^2=0$, we get $\sigma(xy)=\sigma(x)\sigma(y)$.
Also $(\lambda\sigma)(b1+v)=(a1+w)(b1+a^{-1}T(v))=ab\,1+bw+T(v)=T(b1+v)$:
the product $w\,a^{-1}T(v)$ is zero because both factors lie in $V$.
Finally $L_V$ is commutative, so $\lambda$ is central.  The converse is immediate:
a unital algebra endomorphism preserves Jordan products, and a scalar $\lambda$ scales
Jordan products by $\lambda^2$ (or simply check (1.1)); surjectivity of
$\lambda\sigma$ with $\lambda$ having nonzero scalar part means scalar part is
covered and $\lambda\sigma(V)=\lambda\sigma(V)=a\,\sigma(V)$ covers $V$ iff
$\sigma(V)=V$. $\square$

### Corollary 3.4 (also between different square-zero local algebras)
Let $\operatorname{char}K\ne2$ and let $T:L_V\to L_U$ be a surjective $K$-linear
zJ-preserver between two square-zero local algebras (possibly with different
radicals).  Then
$$T(1)=a1+b\quad(a\in K^\times,\ b\in U),\qquad T(V)=U, \tag{3.6}$$
and, setting $\sigma(1)=1$ and $\sigma(v)=a^{-1}T(v)$ for $v\in V$, the map
$\sigma:L_V\to L_U$ is a surjective unital algebra homomorphism and
$$T=(a1+b)\sigma. \tag{3.7}$$
Conversely every such pair $(\sigma,a1+b)$ gives a surjective linear zJ-preserver.
The proof is the same direct-sum argument as in Theorem 3.3: Theorem 2.2 puts
$T(V)$ in the target radical $U$, and surjectivity onto $K1\oplus U$ forces
$T(V)=U$ and the scalar part $a\ne0$.

### 3.5 Characteristic 2 for $L_V$
If $\operatorname{char}K=2$, then by Proposition 1.2 the source Jordan product
vanishes identically, and the target $L_V$ also has vanishing Jordan product.  Hence
**every** function $L_V\to L_V$ (linear or not) preserves zero Jordan products.  For
a target $B$ over characteristic $2$, a map $T:L_V\to B$ preserves zero Jordan
products iff $T(x)\circ T(y)=0$ for all $x,y$, i.e. iff the image of $T$ is a pairwise
commuting subset of $B$ (because in characteristic 2,
$uv+vu=uv-vu$ is the commutator).  For linear $T$ this says $\operatorname{im}T$ is a
commutative linear subspace of $B$; if $T$ is surjective this says exactly that $B$
is commutative.  This is a complete answer in the square-zero local setting in
characteristic 2.

---

## 4. Exterior algebras: zero-pair lemma and the square-zero span

Let $U$ be a finite-dimensional $K$-vector space of dimension $m$, and let
$$E=\Lambda(U)=\bigoplus_{d=0}^{m} E_d,\qquad E_d=\Lambda^d U, \tag{4.1}$$
with $E_0=K1$ and $E_+=\bigoplus_{d\ge1}E_d$.  Assume
$\operatorname{char}K\ne2$ in Section 4--Section 5 until stated otherwise.

### Lemma 4.1 (scalar nonzero elements pair only with $0$)
Let $x\in E$ have nonzero degree-$0$ component.  If $x\circ y=0$, then $y=0$.

**Proof.** Write $x=a1+x_+$ with $a\in K\setminus\{0\}$, $x_+\in E_+$.  Suppose
$y\ne0$ and let $d\ge0$ be the least homogeneous degree in which $y$ has a nonzero
component $y_d$.  The degree-$d$ component of $xy+yx$ receives:
- from $a1\cdot y$ and $y\cdot a1$: $2a\,y_d$;
- from $x_+\cdot y$ and $y\cdot x_+$: only components of degree $\ge d+1$,
because $x_+$ has degree at least $1$.
Hence the degree-$d$ component of $x\circ y$ is $2a\,y_d$.  Since $2a\ne0$, it cannot
vanish, contradiction. $\square$

### Lemma 4.2 (span of the square-zero elements)
Let
$$N(E)=\{z\in E:z^2=0\}.$$
Then
$$\operatorname{span}_K N(E)=E_+. \tag{4.2}$$
In particular every homogeneous positive-degree monomial belongs to $N(E)$, and every
element of $N(E)$ has zero scalar component.

**Proof.** If $z=a1+z_+$ with $z_+\in E_+$, then the degree-$0$ component of $z^2$ is
$a^2$, so $z^2=0$ forces $a=0$; hence $N(E)\subseteq E_+$.  Conversely, every
homogeneous basis monomial $p=e_{i_1}\wedge\cdots\wedge e_{i_d}$ with $d\ge1$ is
decomposable and hence satisfies $p\wedge p=0$ (each basis vector occurs twice in the
wedge product).  The positive-degree monomials form a basis of $E_+$, so
$E_+\subseteq\operatorname{span}N(E)$.  This proves (4.2). $\square$

> **Warning.** Lemma 4.2 is a statement about the **linear span** of square-zero
> elements, not about the set $E_+$ being square-zero.  For $m\ge3$, $E_+$ is not
> closed under squaring and not Jordan-zero; see (5.5).

---

## 5. Linear maps from an exterior algebra to $L_V$

### Theorem 5.1 (complete classification; $\operatorname{char}K\ne2$)
Let $E=\Lambda(U)$ with $\dim U=m\ge0$, let $V$ be any $K$-vector space and let
$T:E\to L_V$ be a $K$-linear map.  Fix $T(1)=a1+w$ ($a\in K,w\in V$).  Then $T$
preserves zero Jordan products if and only if
$$T(E_+)\subseteq V. \tag{5.1}$$
Equivalently, there is a linear map $\psi:E_+\to V$ and $w\in V$, $a\in K$, such that
$$T(b1+z)=b(a1+w)+\psi(z)\qquad(b\in K,\ z\in E_+). \tag{5.2}$$
There is no condition on $a$, $w$ or $\psi$ beyond landing in $V$.

The map $T$ is surjective onto $L_V=K1\oplus V$ if and only if
$$a\ne0\quad\text{and}\quad \psi:E_+\twoheadrightarrow V \tag{5.3}$$
(in particular $\dim V\le\dim E_+=2^m-1$).  Hence, for fixed $m$, surjective linear
zJ-preservers $E\to L_V$ exist exactly for $\dim V\le2^m-1$, and are classified by
$a\in K^\times$, $w\in V$, and a linear surjection $\psi:E_+\twoheadrightarrow V$.

**Proof.**
*Necessity of (5.1).*  Let $p$ be any positive-degree basis monomial of $E$.  Then
$p^2=0$, so $p\circ p=2p^2=0$.  Preservation gives
$T(p)\circ T(p)=2T(p)^2=0$, hence $T(p)^2=0$ in $L_V$.  As observed above,
$T(p)^2=0$ forces $T(p)\in V$.  Since the positive monomials span $E_+$ and $T$ is
linear, $T(E_+)\subseteq V$.

*Sufficiency.*  Let $x,y\in E$ satisfy $x\circ y=0$.  If $x=0$ or $y=0$, linearity
gives $T(0)=0$ and the conclusion.  If both are nonzero, Lemma 4.1 says neither can
have nonzero scalar component (otherwise the other would be $0$), so
$x,y\in E_+$.  Then $T(x),T(y)\in V$, and $T(x)\circ T(y)\in V^2=0$.

The form (5.2) is just the decomposition $E=K1\oplus E_+$.  For surjectivity, the
image is
$$\operatorname{im}T=K(a1+w)+\psi(E_+).$$
If $a=0$, this is contained in $V$ and cannot equal $L_V$.  If $a\ne0$, the vector
$a1+w$ has nonzero scalar part, so its span intersects $V$ trivially; hence
$\dim\operatorname{im}T=1+\dim\psi(E_+)$, and equality with $L_V=K1\oplus V$ holds
exactly when $\psi(E_+)=V$.  This proves (5.3); the inequality
$\dim V\le\dim E_+=2^m-1$ is then immediate, and existence of a surjection
$\psi$ for every such $V$ is standard linear algebra. $\square$

### Theorem 5.2 (when is a map in (5.2) of standard form $\lambda\sigma$?)
Assume the map $T$ in (5.2) is surjective, so $a\ne0$ and
$\psi:E_+\twoheadrightarrow V$.  Then $T=\lambda\sigma$ for some $\lambda\in Z(L_V)=L_V$
and some linear Jordan homomorphism $\sigma:E\to L_V$ if and only if
$$\psi\bigl(J(E_+)\bigr)=0,\qquad
J(E_+):=\operatorname{span}_K\{x\circ y:x,y\in E_+\}. \tag{5.4}$$
When (5.4) holds, one may take $\lambda=T(1)=a1+w$ and
$\sigma(1)=1,\ \sigma|_{E_+}=a^{-1}\psi$.

**Proof.** Suppose $T=\lambda\sigma$ with $\sigma$ a linear Jordan homomorphism and
$\lambda\in L_V$.  Since $T$ is surjective, $T(1)=a1+w$ has nonzero scalar part, so
$T(1)\ne0$.  The element $\sigma(1)$ satisfies
$\sigma(1)=\sigma(1^2)=\sigma(1)^2$, hence is idempotent.  The local algebra $L_V$
has only the idempotents $0$ and $1$ (if $(c1+u)^2=c1+u$, comparing scalar parts gives
$c^2=c$, so $c=0$ or $1$; in either case $2cu=0$ and $2\ne0$ forces $u=0$).  Since
$\lambda\sigma(1)=T(1)\ne0$, we must have $\sigma(1)=1$, and then
$\lambda=T(1)=a1+w$.

For every positive-degree basis monomial $p$, $p^2=0$, so
$\sigma(p)^2=\sigma(p^2)=0$, hence $\sigma(p)\in V$; by linearity
$\sigma(E_+)\subseteq V$.  Now
$$T(p)=(a1+w)\sigma(p)=a\,\sigma(p)$$
because $w\sigma(p)\in V^2=0$.  Thus $\sigma|_{E_+}=a^{-1}\psi$.
For $x,y\in E_+$, both $\sigma(x),\sigma(y)$ lie in $V$, so
$\sigma(x)\circ\sigma(y)\in V^2=0$.  The Jordan identity for $\sigma$ therefore
requires
$$\sigma(x\circ y)=\sigma(x)\circ\sigma(y)=0,$$
i.e. $a^{-1}\psi(x\circ y)=0$ for all $x,y\in E_+$, which is (5.4).

Conversely, if (5.4) holds, define $\sigma$ by $\sigma(1)=1$ and
$\sigma|_{E_+}=a^{-1}\psi$.  Then $\sigma(E_+)\subseteq V$, so for
$x=b1+z,y=c1+w'\in E$,
$$\begin{aligned}
\sigma(x\circ y)
&=\sigma\bigl(2bc\,1+2bw'+2cz+z\circ w'\bigr)\\
&=2bc\,1+2b\sigma(w')+2c\sigma(z)+a^{-1}\psi(z\circ w')\\
&=2bc\,1+2b\sigma(w')+2c\sigma(z).
\end{aligned}$$
On the other hand, since $L_V$ is commutative and $\sigma(z)\sigma(w')\in V^2=0$,
$$\begin{aligned}
\sigma(x)\circ\sigma(y)
&=(b1+\sigma(z))\circ(c1+\sigma(w'))\\
&=2(b1+\sigma(z))(c1+\sigma(w'))\\
&=2bc\,1+2b\sigma(w')+2c\sigma(z).
\end{aligned}$$
Thus $\sigma$ is a Jordan homomorphism, and by construction
$\lambda\sigma=T$ with $\lambda=a1+w$. $\square$

### Corollary 5.3 (explicit linear surjective preserver not in standard form)
Let $K$ have characteristic $\ne2$, let $E=\Lambda(K^3)$ with basis
$1,e_1,e_2,e_3,e_{12},e_{13},e_{23},e_{123}$, and let
$L=K[\varepsilon]/(\varepsilon^2)$ with basis $1,\varepsilon$.  Define the
$K$-linear map $T:E\to L$ by
$$T(1)=1,\qquad T(e_{123})=\varepsilon,\qquad
T(p)=0\ \text{for all other positive-degree monomials }p. \tag{5.5}$$
Then:
1. $T$ is surjective;
2. $T$ preserves zero Jordan products;
3. $T$ is **not** of the form $\lambda\sigma$ with $\lambda\in Z(L)=L$ and
   $\sigma:E\to L$ a linear Jordan homomorphism.

**Proof.** Surjectivity is clear: $T(1)=1$, $T(e_{123})=\varepsilon$.  Condition (5.1)
holds because $T(E_+)\subseteq K\varepsilon=V$, so $T$ is a zJ-preserver by
Theorem 5.1.  For non-standardness, note that
$e_{12}\circ e_3=2e_{123}\ne0$ while $T(e_{12})=T(e_3)=0$, so
$$T(e_{12}\circ e_3)=2\varepsilon\ne0
\quad\text{but}\quad T(e_{12})\circ T(e_3)=0.$$
Thus $T$ itself is not a Jordan homomorphism.  By the proof of Theorem 5.2, any
standard representation $T=\lambda\sigma$ with $T$ surjective would force
$\lambda=T(1)=1$ and $\sigma=T$, impossible.  Equivalently, $\psi$ sends
$e_{123}=\frac12 e_{12}\circ e_3$ to $1\ne0$, violating (5.4). $\square$

> **Meaning.** Corollary 5.3 is a counterexample to extending the conclusion
> "`T=lambda*Jordan homomorphism`" from $M_n(R)$, $n\ge4$, to all finite-dimensional
> algebras, **even for surjective linear maps over every field of characteristic
> not 2**.  The obstruction is precisely that the target has a nonzero square-zero
> radical and the source has nonzero Jordan products in positive degree.

---

## 6. Target full matrix algebras: an elementary no-surjection theorem

### Theorem 6.1 (no linear surjection $L_V\twoheadrightarrow M_n(K)$ for $n\ge2$)
Let $\operatorname{char}K\ne2$ and $n\ge2$.  There is no surjective $K$-linear
zJ-preserver $T:L_V\to M_n(K)$ (for any $V$, finite- or infinite-dimensional).

**Proof.** Suppose $T$ is such a map and put $W=T(V)$.  By Theorem 2.2,
$W\circ W=0$.  For $w\in W$, taking $w'=w$ gives
$0=w\circ w=2w^2$, hence $w^2=0$ since $\operatorname{char}K\ne2$.  Every nilpotent
matrix has trace $0$, so
$$W\subseteq \mathfrak{sl}_n(K)=\{A\in M_n(K):\operatorname{tr}A=0\},
\qquad \dim\mathfrak{sl}_n(K)=n^2-1.$$
Moreover $W\ne\mathfrak{sl}_n(K)$: for $n\ge2$, the matrix
$D=\operatorname{diag}(1,-1,0,\dots,0)$ has trace $0$ but
$D^2=\operatorname{diag}(1,1,0,\dots,0)\ne0$; since every element of $W$ has square
zero, $D\notin W$.  Hence $\dim W\le n^2-2$.  But
$$\operatorname{im}T=K\,T(1)+W$$
has dimension at most $1+\dim W\le n^2-1<n^2=\dim M_n(K)$, contradicting
surjectivity. $\square$

The case $n=1$ is exceptional: $M_1(K)=K$, and mapping $V$ to $0$ and $1$ to $1$
gives a surjective zJ-preserver $L_V\to K$.  Also note that Theorem 6.1 uses only the
elementary facts $w^2=0\Rightarrow\operatorname{tr}w=0$ and
$\mathfrak{sl}_n\not\subseteq\{A:A^2=0\}$; no classification of square-zero matrix
subspaces is needed.

---

## 7. Surjection from a square-zero local algebra onto an exterior algebra

### Theorem 7.1 (target exterior algebra; $\operatorname{char}K\ne2$)
Let $E=\Lambda(U)$ with $\dim_K U=m<\infty$.  There exists a surjective $K$-linear
zJ-preserver $L_V\twoheadrightarrow E$ for some square-zero local algebra $L_V$ if
and only if $m\le2$.

More precisely:
- If $m\ge3$, there is **no** surjective linear zJ-preserver from any $L_V$ onto $E$.
- If $m\le2$, choose any $V$ of dimension $\dim E_+=2^m-1$ (so $V=0$ for $m=0$,
  $\dim V=1$ for $m=1$, $\dim V=3$ for $m=2$), choose a linear isomorphism
  $\phi:V\to E_+$, and define
  $$T:L_V\to E,\qquad T(a1+u)=a1+\phi(u). \tag{7.1}$$
  Then $T$ is a surjective linear zJ-preserver.
- For $m=2$, every surjective linear preserver $T:L_V\to E$ must satisfy
  $T(V)=E_+$ and $T(1)=a1+w$ with $a\ne0$, $w\in E_+$; conversely every such choice
  yields one.  Equivalently, its restriction to $V$ is a surjection onto the
  three-dimensional radical $E_+$.

**Proof.** Suppose $T:L_V\to E$ is a surjective linear zJ-preserver.  Let
$W=T(V)$ and $c=T(1)$.  By Theorem 2.2, $W\circ W=0$; hence for every $w\in W$,
$0=w\circ w=2w^2$, so $W\subseteq N(E)=\{z:z^2=0\}$.  Surjectivity gives
$E=Kc+W$.

First, $c\notin W$: otherwise $E=W$ would consist entirely of square-zero elements,
contradicting $1^2=1\ne0$.  Thus $W$ is a hyperplane of $E$:
$\dim W=\dim E-1$.  By Lemma 4.2, $W\subseteq N(E)\subseteq E_+$ and
$\dim E_+=\dim E-1$; consequently
$$W=E_+. \tag{7.2}$$
Since $W\circ W=0$ by construction, (7.2) forces $E_+\circ E_+=0$.

Now assume $m\ge3$.  Choose linearly independent $e_1,e_2,e_3\in U$, and put
$e_1\in E_1$ and $e_2\wedge e_3\in E_2$.  Then both lie in $E_+$, and
$$e_1\circ(e_2\wedge e_3)
=2\,e_1\wedge e_2\wedge e_3\ne0 \tag{7.3}$$
because $e_2\wedge e_3$ has even degree and commutes with $e_1$ in the graded
exterior algebra, and $2\ne0$ in $K$.  This contradicts $E_+\circ E_+=0$.  Hence no
surjection exists for $m\ge3$.

For $m=2$, let $U$ have basis $e_1,e_2$.  Then
$E_+=\operatorname{span}\{e_1,e_2,e_1\wedge e_2\}$, and one checks directly:
$e_1\circ e_2=0$, $e_1\circ(e_1\wedge e_2)=0$,
$e_2\circ(e_1\wedge e_2)=0$, and all self-products vanish because every positive
monomial squares to $0$; hence $E_+\circ E_+=0$.  For $m=1$, $E_+$ is spanned by
$e$ with $e^2=0$, so $E_+\circ E_+=0$.  For $m=0$, $E_+=0$.  Thus for $m\le2$ the
construction (7.1) is a zJ-preserver by Theorem 2.2 (target $B=E$, subspace
$W=E_+$ is Jordan-zero), and it is visibly surjective.  The classification for
$m=2$ follows from the hyperplane argument above: any surjective $T$ has
$W:T(V)=E_+$; and $T(1)$ must have nonzero scalar part since $E_++K T(1)=E$ and
$E_+\subset E_+$.  Conversely those conditions give $W=T(V)=E_+$ Jordan-zero and
surjectivity. $\square$

### 7.2 Characteristic 2 for exterior algebras
If $\operatorname{char}K=2$, then the exterior algebra $E=\Lambda(U)$ is commutative:
the defining relations $v^2=0$ imply $uv+vu=(u+v)^2-u^2-v^2=0$, and $-1=+1$.
Hence $x\circ y=2xy=0$ for all $x,y\in E$.  Therefore:
- every self-map $E\to E$ (linear or not) preserves zero Jordan products;
- for a target $B$ over characteristic $2$, a map $T:E\to B$ is a zJ-preserver iff
  $T(x)\circ T(y)=0$ for all $x,y$, i.e. iff its image is pairwise commuting;
- for linear $T$, this says that $\operatorname{im}T$ is a commutative linear
  subspace of $B$; if $T$ is surjective, this holds iff $B$ is commutative.

### 7.3 Exact linear self-maps of the two-generator exterior algebra
Now let $m=2$, so $E=\Lambda(K^2)$ has basis
$1,x,y,z=x\wedge y$, with $x^2=y^2=z^2=0$, $xy=-yx=z$, and
$zx=xz=zy=yz=0$.  Put $J=E_+=\operatorname{span}\{x,y,z\}$.  Directly from
these relations,
$$J\circ J=0. \tag{7.4}$$
(It is enough to check the basis pairs: $x\circ y=0$, $x\circ z=y\circ z=0$ and
all self-products vanish.)  Moreover, every element of $N(E)$ lies in $J$ by
Lemma 4.2, while $J\circ J=0$.

**Theorem 7.3.** Assume $\operatorname{char}K\ne2$ and $E=\Lambda(K^2)$.
1. A linear map $T:E\to E$ preserves zero Jordan products iff
   $$T(J)\subseteq J, \tag{7.5}$$
   with $T(1)$ completely arbitrary.  Indeed, the nonzero zero-Jordan pairs are
   exactly $J\times J$ (by Lemma 4.1 and (7.4)); preservation says $T(J)$ is
   contained in a Jordan-zero subspace, and every vector $w$ of such a subspace has
   $w^2=0$, hence lies in $N(E)\subseteq J$.  Conversely (7.4) gives sufficiency.
2. If such a $T$ is surjective, then necessarily
   $$T(1)=a1+w\quad(a\in K^\times,\ w\in J),\qquad T(J)=J. \tag{7.6}$$
   Thus every choice of $a\ne0$, $w\in J$, and a surjective linear map
   $T|_J:J\to J$ gives a surjective linear zJ-preserver, and these are all of them.
3. Write $Z(E)=K1\oplus Kz$.  For a surjective linear zJ-preserver $T$, there exist
   $\lambda\in Z(E)$ and a linear Jordan homomorphism $\sigma:E\to E$ with
   $T=\lambda\sigma$ if and only if $T(1)$ is central, equivalently iff the
   $J$-component $w$ of $T(1)=a1+w$ lies in $Kz$.  In that case one may take
   $\lambda=T(1)$ and $\sigma(1)=1,\ \sigma|_J=a^{-1}T|_J$; this $\sigma$ is
   always a Jordan homomorphism because $J\circ J=0$.
4. An explicit nonstandard surjective linear zJ-preserver is
   $$T(1)=1+x,\qquad T(u)=u\quad(u\in J). \tag{7.7}$$
   It satisfies $T(J)=J$ and is invertible (its matrix in the basis $1,x,y,z$ is
   unitriangular), so it preserves zero Jordan products by (7.5), and is surjective.
   It is not of the form $\lambda\sigma$ with $\lambda\in Z(E)$ and $\sigma$ a
   Jordan homomorphism: surjectivity forces $\sigma(1)=1$ (the only nonzero
   idempotent of the local algebra $E$) and hence $\lambda=T(1)=1+x$, which is not
   central since $x\notin Z(E)$.

**Proof.** Statement 1 is immediate from Lemma 4.1, $J\circ J=0$, and the fact that
$w^2=0$ implies $w\in E_+$ (Lemma 4.2).  Statement 2 follows from
$\operatorname{im}T=K T(1)+T(J)$ and $T(J)\subseteq J$: surjectivity onto
$K1\oplus J$ forces the scalar part of $T(1)$ to be nonzero and forces $T(J)=J$.
For statement 3, if $T(1)=a1+w$ with $w\in Kz$ and $a\ne0$, put $\lambda=a1+w\in
Z(E)$ and define $\sigma$ as in the statement.  Since $\sigma(J)\subseteq J$ and
$J\circ J=0$, for $u,v\in E$, writing $u=b1+j,v=c1+k$ with $j,k\in J$ gives
$j\circ k=0$ and
$$\sigma(u\circ v)=2bc\,1+2b\sigma(k)+2c\sigma(j)
=\sigma(u)\circ\sigma(v);$$
moreover $\lambda\sigma$ agrees with $T$ because $zJ=0$.  Conversely, any standard
representation forces $\sigma(1)$ to be a nonzero idempotent, hence $\sigma(1)=1$,
and $\lambda=T(1)$ must be central.  Since $Z(E)=K1\oplus Kz$, this is $w\in Kz$.
Statement 4 is the special case $a=1,w=x$. $\square$

### Corollary 7.4 (maps from $\Lambda(K^2)$ to arbitrary $B$)
Let $\operatorname{char}K\ne2$, $E=\Lambda(K^2)$, and $J=E_+$.  By Lemma 4.1 and
(7.4), the ordered zero-Jordan pairs in $E$ are exactly
$\{(0,y)\}\cup\{(x,0)\}\cup\{J\times J\}$.  Hence the same proof as
Theorems 2.1--2.2 gives:
- an arbitrary map $T:E\to B$ preserves zero Jordan products iff
  $T(u)\circ T(v)=0$ for all $u,v\in J$ and $T(0)\circ T(y)=0$ for all $y\in E$;
- a linear map $T:E\to B$ preserves zero Jordan products iff
  $W=T(J)$ satisfies $W\circ W=0$; it has the normal form
  $T(a1+u)=a c+\phi(u)$ ($c=T(1)$ arbitrary, $\phi:J\twoheadrightarrow W$);
- if $T$ is linear and surjective onto $B$, then $B=W+Kc$, $W\circ W=0$ and
  $\dim W\le\dim J=3$.

Thus the entire linear/surjective classification of target maps out of
$\Lambda(K^2)$ is explicitly reduced to Jordan-zero subspaces of $B$.

In particular, taking $B=E$ and using that a Jordan-zero subset of $E$ consists
entirely of square-zero elements and hence lies in $J$, an **arbitrary** self-map
$T:\Lambda(K^2)\to\Lambda(K^2)$ preserves zero Jordan products if and only if
$$T(J)\subseteq J,\qquad T(0)\in J,\qquad
\bigl[T(0)=0\ \text{or}\ T(E)\subseteq J\bigr]. \tag{7.8}$$
This is the exact analogue of Theorem 3.1 for the four-dimensional exterior algebra
$\Lambda(K^2)$.  Consequently every surjective arbitrary self-map is described by
$T(0)=0$, $T(J)\subseteq J$, and surjectivity; already a simple swap-type
perturbation of values outside $J$ gives nonlinear surjective examples (compare
Example 8.1).

---

## 8. Counterexamples showing where additivity or surjectivity is essential

These examples are in addition to Corollary 5.3 (surjective linear, non-standard,
different source/target).

### Example 8.1 (surjective nonlinear self-map; dual numbers, any char $\ne2$)
Let $D=K[\varepsilon]/(\varepsilon^2)=L_V$ with $V=K\varepsilon$.  Define
$T:D\to D$ by swapping $1$ and $1+\varepsilon$ and fixing every other element:
$$T(1)=1+\varepsilon,\qquad T(1+\varepsilon)=1,\qquad
T(z)=z\ \text{ for all }z\notin\{1,1+\varepsilon\}. \tag{8.1}$$
Then:
- $T(0)=0$ and $T(V)\subseteq V$ (indeed $T$ fixes $0$ and $\varepsilon$);
- $T$ is a bijection;
- by Theorem 3.1, $T$ preserves zero Jordan products;
- $T$ is not additive: $T(2)=2$ while $T(1)+T(1)=2+2\varepsilon\ne2$.
Thus a surjective bijective zJ-preserver on a two-dimensional commutative local
algebra need not be of the form $\lambda\sigma$ with linear (equivalently additive)
$\sigma$.

### Example 8.2 (linear additive, non-surjective, not standard; $\dim V\ge2$)
Let $\operatorname{char}K\ne2$ and let $V$ have basis $u,w$.  Define the $K$-linear
map $T:L_V\to L_V$ on the basis by
$$T(1)=u,\qquad T(u)=u,\qquad T(w)=w. \tag{8.2}$$
Since $T(V)=\operatorname{span}\{u,w\}=V$, Theorem 3.1/Corollary 3.2 shows that $T$
preserves zero Jordan products.  It is not surjective because
$\operatorname{im}T\subseteq V$, missing $1$.

Suppose $T=\lambda\sigma$ for some $\lambda\in L_V$ and linear Jordan homomorphism
$\sigma:L_V\to L_V$.  Since $T(1)=u\ne0$, we have $\sigma(1)\ne0$.  As $\sigma(1)$
is an idempotent in $L_V$, $\sigma(1)=1$.  Then $\lambda=T(1)=u\in V$.  For any
$x\in V$, $x^2=0$ gives $\sigma(x)^2=\sigma(x^2)=0$, so $\sigma(x)\in V$; hence
$$\lambda\sigma(x)=u\,\sigma(x)\in V^2=0.$$
But $T(u)=u\ne0$, contradiction.  Thus surjectivity cannot be dropped from the
standard-form theorem even for linear maps on this commutative local algebra.

### Example 8.3 (surjective linear non-standard) is Corollary 5.3 above.
It shows that even *surjective linear* maps need not obey the standard form once
the source is not a full matrix algebra of size $\ge4$.

---

## 9. Exact finite certificates

The companion file `verify_exact.py` performs the following exact computations
(integer arithmetic modulo primes, no floating point, no randomized checks):

1. Over $\mathbb F_3$, for $L_V$ with $\dim V=2$ (dimension $3$), it enumerates all
   $3^9=19\,683$ linear endomorphisms and verifies:
   - exactly $2\,187$ preserve zero Jordan products, precisely those with
     $T(V)\subseteq V$ (Theorem 3.1/Corollary 3.2);
   - all $864$ surjective such maps factor as $\lambda\sigma$ with $\sigma$ a unital
     algebra endomorphism (Theorem 3.3).
2. Over $\mathbb F_2$, it checks all $4^4=256$ arbitrary functions on the dual
   numbers, confirming that every function is a preserver (Proposition 1.2/§3.5).
3. Over $\mathbb F_3$, for $E=\Lambda(\mathbb F_3^3)$ and
   $L=\mathbb F_3[\varepsilon]/(\varepsilon^2)$, it verifies:
   - the exterior table is associative on all $8^3=512$ basis triples;
   - all positive monomials square to zero and $E_+\circ E_+\ne0$ via
     $e_1\circ(e_2\wedge e_3)=2e_{123}\ne0$;
   - the span of all square-zero elements in $E$ has dimension $7=E_+$;
   - the map $T$ of (5.5) is surjective and preserves all zero-Jordan pairs
     (it checks $1\,607\,445$ zero-Jordan pairs by computing the full kernel of
     $y\mapsto x\circ y$ for every one of the $6\,561$ elements $x\in E$);
   - $T$ is not Jordan, and no unit $\lambda$ makes $\lambda^{-1}T$ Jordan;
4. Over $\mathbb F_3$, it checks by exhaustive search that the linear map (8.2)
   preserves zero Jordan products and is not $\lambda\sigma$ for any central
   $\lambda$ and linear Jordan homomorphism $\sigma$;
5. Over $\mathbb F_3$, it checks the nonlinear swap (8.1) is a bijection preserving
   all $81$ ordered source pairs and is not additive;
6. It verifies $E_+$ is Jordan-zero for $\Lambda(K^2)$, checks the explicit
   unipotent preserver $T(1)=1+x,\ T|_J=\mathrm{id}$ of Theorem 7.3 on all $837$
   ordered zero-Jordan pairs in $\Lambda(\mathbb F_3^2)$, and checks the
   trace/square arithmetic used in the $M_2$ obstruction.

The script prints `ALL EXACT CHECKS PASSED`.

---

## 10. What is proved, what is not, and walls

### Proved / settled
- Exact zero-Jordan pair structure of every square-zero local algebra $L_V$ in char
  $\ne2$, and its universal vanishing in char $2$ (Prop. 1.1–1.2).
- Complete classification of **all arbitrary maps** $L_V\to B$ (Theorem 2.1) and of
  all linear maps/surjective linear maps $L_V\to B$ in terms of Jordan-zero subspaces
  $W\subseteq B$ and one arbitrary vector $c$ (Theorem 2.2).
- Complete classification of all arbitrary self-maps $L_V\to L_V$ (Theorem 3.1), and
  of linear/surjective linear self-maps (Corollary 3.2, Theorem 3.3); in the
  surjective linear self-map case the standard form $\lambda\sigma$ always holds.
- Characteristic-2 classification for $L_V$ (all maps for self-target; commuting
  image in general) (§3.5).
- Exact classification of linear maps from every exterior algebra
  $E=\Lambda(U)$ to every $L_V$ (Theorem 5.1), including exact surjectivity
  criterion and dimension bound; exact criterion for being of standard form
  (Theorem 5.2); explicit surjective linear nonstandard example (Cor. 5.3).
- Complete classification of linear self-maps of the two-generator exterior
  algebra $\Lambda(K^2)$ (Theorem 7.3), including exact criterion for the standard
  form $\lambda\sigma$ and the explicit unipotent nonstandard surjection
  $T(1)=1+x,\ T|_J=\mathrm{id}$.
- No linear surjection $L_V\to M_n(K)$ for any $n\ge2$ and char $\ne2$
  (Theorem 6.1).
- Exact threshold for existence of a linear surjection from some $L_V$ onto
  $\Lambda(U)$: exists iff $\dim U\le2$ (Theorem 7.1).
- Explicit failures when additivity is dropped (Example 8.1), when surjectivity is
  dropped (Example 8.2), and when the source algebra is exterior rather than
  $M_n,n\ge4$ (Corollary 5.3).
- Exhaustive exact finite-field checks in `verify_exact.py`.

### Not settled / walls
1. **Self-maps of $E=\Lambda(U)$ in dimension $m\ge3$, and arbitrary maps for
   $m\ge2$.**  Theorem 7.3 settles linear self-maps for $m=2$ completely (and $m=1$
   reduces to $L_K$).  For $m\ge3$, Lemma 4.1 and Lemma 4.2 give strong necessary
   constraints (images of positive monomials must be square-zero, and images of odd
   elements must be pairwise Jordan-orthogonal), but we do not give a complete
   structural classification.
2. **General additive (not $K$-linear) maps over fields not $\mathbb Q,\mathbb F_p$.**
   The structural proofs above use $K$-linearity to pass from basis monomials to all
   of $E_+$.  For additive group endomorphisms over $\mathbb R$ or a number field
   not $\mathbb Q$, no classification is claimed; over prime fields and $\mathbb Q$,
   additivity implies linearity and all results apply.
3. **Arbitrary maps between different square-zero local algebras $L_V\to L_W$**
   are covered by the set-theoretic criterion (2.1) but not by a finite normal form;
   for linear maps they are completely covered by Theorem 2.2.
4. **The full BD-64 problem** for arbitrary rings/algebras, non-unital cases,
   characteristic 2 matrix algebras, and $M_2/M_3$ is outside this direction and is
   being worked on by other swarm members.  No claim of literature novelty is made
   beyond the exact statements proved here; these results are elementary structural
   settlements offered as contributions to the classification program.
