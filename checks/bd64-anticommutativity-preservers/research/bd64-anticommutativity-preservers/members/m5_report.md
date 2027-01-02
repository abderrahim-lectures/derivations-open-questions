# Zero-Jordan-product preservers on $T_2(K)$ and on direct products of fields

Member `m5` (`smycx8gwo`), direction `d7` (revised).

## 1. Definitions and conventions

Let $A,B$ be associative rings (not necessarily unital). Their **Jordan
product** is
\[
  x\circ y:=xy+yx .
\]
A map $\alpha:A\to B$ **preserves zero Jordan products** if
\[
  x\circ y=0\quad\Longrightarrow\quad \alpha(x)\circ\alpha(y)=0 .
\]
We do not assume that $\alpha$ is unital or surjective. "Additive" means
additive with respect to ring addition. Following the convention used in the
cited Bresar sources, a **Jordan homomorphism** is an additive map $\sigma$
satisfying
\[
  \sigma(x\circ y)=\sigma(x)\circ\sigma(y)
  \qquad(\forall x,y).
\]
In rings without $2$-torsion this is equivalent to preserving squares; in
characteristic $2$ the definitions differ (square preservation implies
preservation of $\circ$ by linearization, but preserving $\circ$ only gives
$2(\sigma(x^2)-\sigma(x)^2)=0$). All characteristic-$2$ Jordan statements
below use this product-preserving definition.

Write $T_2(K)$ for upper triangular $2\times2$ matrices over a field $K$, in
coordinates
\[
  (a,b,c):=\begin{pmatrix} a&c\\ 0&b\end{pmatrix},\qquad
  E:=(1,0,0),\ F:=(0,1,0),\ N:=(0,0,1),\ I:=E+F=(1,1,0).
\]
For $x=(a,b,c)$ and $y=(a',b',c')$ direct matrix multiplication gives
\begin{equation}\label{eq:J}
  x\circ y
  =\bigl(2aa',\ 2bb',\ (a+b)c'+(a'+b')c\bigr).
\end{equation}
All statements below concern $K$-linear maps between $K$-vector spaces. If
$K$ is a prime field ($\mathbf F_p$ or $\mathbf Q$), every additive map is
automatically $K$-linear. For a non-prime field, additivity alone is *not*
enough, as the explicit derivative map in Remark 2.2 shows.

---

## 2. A three-relator criterion under $K$-linearity

Let $K$ be a field and let $\alpha:T_2(K)\to T_2(K)$ be **$K$-linear**. Put
\[
  A:=\alpha(E),\qquad B:=\alpha(F),\qquad C:=\alpha(N).
\]
Then
\begin{equation}\label{eq:three}
  \boxed{\ \alpha\text{ preserves zero Jordan products}
  \iff A\circ B=0,\quad C\circ C=0,\quad (A-B)\circ C=0.\ }
\end{equation}

### Proof

If $\alpha$ preserves zero Jordan products, apply the hypothesis to the
three zero pairs
\[
  E\circ F=0,\qquad N\circ N=0,\qquad (E-F)\circ N=0;
\]
this gives the three displayed relations.

Conversely assume the three relations and put $x=(a,b,c)$, $y=(a',b',c')$.
Because $\alpha$ is $K$-linear,
\[
  \alpha(x)=aA+bB+cC,\qquad \alpha(y)=a'A+b'B+c'C .
\]
Since $A\circ B=0$, $C\circ C=0$, and $(A-B)\circ C=0$, we have
$A\circ C=B\circ C=:X$. Bilinearity of $\circ$ gives
\begin{equation}\label{eq:expand}
  \alpha(x)\circ\alpha(y)
  =aa'\,A\circ A+bb'\,B\circ B
   +\bigl((a+b)c'+(a'+b')c\bigr)\,X .
\end{equation}
Now suppose $x\circ y=0$. By \eqref{eq:J}, the last scalar coefficient in
\eqref{eq:expand} is zero. If $\operatorname{char}K\ne2$, the first two
equations in \eqref{eq:J} give $aa'=bb'=0$, so
\eqref{eq:expand} vanishes. If $\operatorname{char}K=2$, then
$A\circ A=2A^2=0$ and $B\circ B=2B^2=0$, so the first two terms vanish
identically while the third vanishes because its coefficient does. Hence
$\alpha(x)\circ\alpha(y)=0$. $\square$

### Remark 2.1 (prime fields and $K$-linearity)

If $K=\mathbf F_p$ or $K=\mathbf Q$, every additive map is $K$-linear, so
\eqref{eq:three} applies to all additive maps for such $K$. Over a general
field, the theorem is stated for $K$-linear maps.

### Remark 2.2 (additivity alone does not make \eqref{eq:three} sufficient)

Let $K=\mathbf F_3(t)$ and let $\phi:K\to K$ be formal differentiation
$\phi(f)=f'$. Define the additive map
\[
  \alpha:T_2(K)\to T_2(K),\qquad
  \alpha(a,b,c):=\phi(c)\,E .
\]
Then $A=\alpha(E)=0$, $B=\alpha(F)=0$, $C=\alpha(N)=\phi(1)E=0$, so all
three relators in \eqref{eq:three} hold. However, for
\[
  x=(1,0,t)=E+tN,\qquad y=(0,1,-t)=F-tN,
\]
one checks from \eqref{eq:J} that $x\circ y=0$, while
\[
  \alpha(x)=E,\qquad \alpha(y)=-E,\qquad
  \alpha(x)\circ\alpha(y)=E\circ(-E)=E\ne0
  \quad(\operatorname{char}K=3).
\]
Thus $\alpha$ is additive and does not preserve zero Jordan products. This
is why $K$-linearity (or a prime field, where additivity implies it) is a
real hypothesis in Section 2 and cannot be replaced by additivity merely on
a $K$-basis.

---

## 3. Odd characteristic: exact classification, including non-surjective maps

Assume now that $\operatorname{char}K\ne2$ and that $\alpha:T_2(K)\to T_2(K)$
is $K$-linear. Write
$A=(a_1,a_2,a_3)$, $B=(b_1,b_2,b_3)$, $C=(c_1,c_2,c_3)$.

For $C\circ C=0$, formula \eqref{eq:J} yields $2c_1^2=2c_2^2=0$; since $K$ is
a field and $2\ne0$, $c_1=c_2=0$. Thus
\[
  C=\gamma N,\qquad \gamma\in K.
\]
Now $(A-B)\circ C=0$ is equivalent to
\[
  \gamma\bigl((a_1+a_2)-(b_1+b_2)\bigr)=0,
\]
and $A\circ B=0$ is equivalent to
\[
  a_1b_1=0,\qquad a_2b_2=0,\qquad
  (a_1+a_2)b_3+(b_1+b_2)a_3=0 .
\]
Hence we have the following exact description.

### Theorem 3.1 (all $K$-linear preservers on $T_2$, char $\ne2$)

Let $K$ be a field of characteristic $\ne2$, and let
$\alpha:T_2(K)\to T_2(K)$ be $K$-linear (automatic for additive maps when
$K$ is prime). Then $\alpha$ preserves zero Jordan products iff there exist
$A=(a_1,a_2,a_3)$, $B=(b_1,b_2,b_3)\in K^3$ and $\gamma\in K$ satisfying
\[
  a_1b_1=0,\quad a_2b_2=0,\quad
  (a_1+a_2)b_3+(b_1+b_2)a_3=0,\quad
  \gamma(a_1+a_2-b_1-b_2)=0,
\]
such that
\[
  \alpha(a,b,c)=aA+bB+c\,\gamma N
  =\bigl(aa_1+bb_1,\ aa_2+bb_2,\ aa_3+bb_3+c\gamma\bigr).
\]
No condition on $A\circ A$ or $B\circ B$ is needed. This includes all ranks
$0,1,2,3$ and all non-surjective maps.

### Corollary 3.2 (surjective maps: standard form extends to $T_2$)

Let $K$ be a field of characteristic $\ne2$ and let
$\alpha:T_2(K)\to T_2(K)$ be surjective $K$-linear and zero-Jordan-product
preserving. Then there is $t\in K^\times$ with $\alpha(I)=tI$ and an
invertible Jordan automorphism $\sigma$ such that
\[
  \alpha(x)=\lambda\,\sigma(x)\quad\text{with }\lambda=tI\in Z(T_2(K)).
\]
Explicitly, exactly one of the following two forms occurs:
\[
  \alpha(a,b,c)=\bigl(t a,\ t b,\ h(a-b)+\gamma c\bigr),
\]
or
\[
  \alpha(a,b,c)=\bigl(t b,\ t a,\ h(a-b)+\gamma c\bigr),
\]
where $t,\gamma\in K^\times$ and $h\in K$. Every map of either form
preserves zero Jordan products. Over $K=\mathbf F_q$ ($q$ odd) there are
exactly $2q(q-1)^2$ such maps.

#### Proof

Relative to the bases $E,F,N$, the matrix of $\alpha$ has columns $A,B,C$:
\[
  M=\begin{pmatrix}
    a_1&b_1&0\\
    a_2&b_2&0\\
    a_3&b_3&\gamma
  \end{pmatrix},
  \qquad \det M=\gamma(a_1b_2-b_1a_2).
\]
Surjectivity means $\gamma\ne0$ and $a_1b_2-b_1a_2\ne0$. Then
$\gamma(a_1+a_2-b_1-b_2)=0$ gives
$a_1+a_2=b_1+b_2=:t$. Together with
$a_1b_1=a_2b_2=0$ and $a_1b_2-b_1a_2\ne0$, this leaves two alternatives:
\[
  a_1=b_2=t\ne0,\quad a_2=b_1=0,
\]
or
\[
  a_2=b_1=t\ne0,\quad a_1=b_2=0.
\]
Finally $t(a_3+b_3)=0$, so $b_3=-a_3$; setting $h=a_3$ gives the two forms.

For the first form, define
\[
  \sigma(a,b,c)=\bigl(a,\ b,\ (h/t)(a-b)+(\gamma/t)c\bigr),
\]
and for the second,
\[
  \sigma(a,b,c)=\bigl(b,\ a,\ (h/t)(a-b)+(\gamma/t)c\bigr).
\]
In both cases a direct substitution in \eqref{eq:J} gives
$\sigma(x\circ y)=\sigma(x)\circ\sigma(y)$. Moreover $\sigma(I)=I$ and the determinant of $\sigma$ in the basis
$(E,F,N)$ is $\gamma/t$ in the first case and $-\gamma/t$ in the second
case, so in either case it is nonzero. Thus $\sigma$ is an invertible
Jordan automorphism under the product-preserving definition. Since $\alpha=t\sigma=(tI)\sigma$
and $tI$ is central, $\alpha$ has the standard form. $\square$

### Remark 3.3 (surjectivity is indispensable, even on $T_2$)

Over any field of characteristic $\ne2$, define
\[
  \alpha_0:T_2(K)\to T_2(K),\qquad \alpha_0(a,b,c):=c\,N .
\]
Its image is contained in $KN$, and $N\circ N=0$; hence any two elements of
the image have zero Jordan product, so $\alpha_0$ preserves zero Jordan
products. It is not of the form $\lambda\sigma$ with
$\lambda\in Z(T_2(K))=KI$ and $\sigma$ a Jordan homomorphism:
$\alpha_0\ne0$ forces $\lambda=tI$ with $t\ne0$, and then
$\sigma(E)=\sigma(F)=0$, $\sigma(N)=t^{-1}N$. Since $E\circ N=N$,
\[
  \sigma(E\circ N)=\sigma(N)=t^{-1}N
  \ne 0=\sigma(E)\circ\sigma(N),
\]
contradicting preservation of $\circ$. Thus dropping surjectivity destroys
the standard form even for triangular $2\times2$ matrices.

---

## 4. Characteristic $2$: exact criterion by a rank-$1$ alternative

Now let $\operatorname{char}K=2$ and let $\alpha:T_2(K)\to T_2(K)$ be
$K$-linear (for $K=\mathbf F_2$ this is equivalent to additivity). Formula
\eqref{eq:J} becomes
\[
  x\circ y=\bigl(0,\ 0,\ \tau(x)\nu(y)+\tau(y)\nu(x)\bigr),
  \quad
  \tau(a,b,c):=a+b,\quad \nu(a,b,c):=c .
\]
Set
\[
  q:T_2(K)\longrightarrow K^2,\qquad q(x):=(\tau(x),\nu(x)).
\]
The map $q$ is surjective with kernel
\[
  \ker q=\{\,(a,a,0):a\in K\,\}=KI .
\]
Put $L:=q\circ\alpha:T_2(K)\to K^2$. Since in a $2$-dimensional vector space
two vectors are linearly dependent iff their determinant vanishes, the
condition that $\alpha$ preserves zero Jordan products is exactly
\begin{equation}\label{eq:det}
  \det(q(x),q(y))=0\quad\Longrightarrow\quad \det(Lx,Ly)=0
  \qquad(\forall x,y).
\end{equation}

### Theorem 4.1 (characteristic $2$ criterion)

Let $K$ be a field of characteristic $2$ and $\alpha:T_2(K)\to T_2(K)$ be
$K$-linear. Then $\alpha$ preserves zero Jordan products iff either
\[
  \boxed{\ \text{(i)}\quad \alpha(I)\in KI\ }
\]
or
\[
  \boxed{\ \text{(ii)}\quad \operatorname{rank}_K L\le1,\quad
  L(x)=(\tau(\alpha x),\nu(\alpha x)).\ }
\]

#### Proof

If $L(I)=0$, then $L$ kills $\ker q=KI$ and therefore factors through
$q:T_2(K)/KI\xrightarrow{\sim}K^2$. A linear map sends dependent vectors to
dependent vectors, so \eqref{eq:det} holds. Note that $L(I)=0$ is equivalent
to $\tau(\alpha(I))=\nu(\alpha(I))=0$, i.e. to $\alpha(I)\in KI$ (in
characteristic $2$, $\tau(y_1,y_2,y_3)=y_1+y_2=0$ means $y_1=y_2$).

Suppose now $L(I)\ne0$. Since $q(I)=0$, condition \eqref{eq:det} applied to
$(x,y)=(I,y)$ says $\det(L(I),L(y))=0$ for every $y$. In $K^2$ the
orthogonal complement of a nonzero vector for the alternating determinant
form is its one-dimensional span; hence $L(y)\in K L(I)$ for every $y$, so
$\operatorname{rank}L\le1$. Conversely, rank $\le1$ clearly implies
\eqref{eq:det}. $\square$

For $K=\mathbf F_2$ this criterion gives exactly
\[
  (2q^4-q^2)q^3=q^5(2q^2-1)=224\quad(q=2)
\]
$K$-linear preservers, matching the exhaustive check below.

### Corollary 4.2 (invertible maps in characteristic $2$)

An invertible $K$-linear $\alpha:T_2(K)\to T_2(K)$ preserves zero Jordan
products iff $\alpha(I)\in KI$. Indeed invertibility excludes rank $L\le1$
because $q$ is surjective, so Theorem 4.1 forces $\alpha(I)\in KI$; its
scalar is then nonzero.

### Explicit counterexample over $\mathbf F_2$ under the product-preserving definition

On $T_2(\mathbf F_2)$ define the linear map by
\[
  \alpha(E)=E+N,\qquad
  \alpha(F)=F+N,\qquad
  \alpha(N)=F .
\]
In coordinates,
\[
  \alpha(E)=(1,0,1),\quad
  \alpha(F)=(0,1,1),\quad
  \alpha(N)=(0,1,0).
\]
In the basis $(E,F,N)$ its matrix has determinant $1$, so $\alpha$ is
invertible; and
\[
  \alpha(I)=\alpha(E)+\alpha(F)=(1,1,0)=I\in\mathbf F_2 I .
\]
By Corollary 4.2, $\alpha$ preserves zero Jordan products. It is **not** a
Jordan homomorphism even in the product-preserving sense: for $E$ and $N$,
\[
  \alpha(E\circ N)=\alpha(N)=F,
\]
whereas
\[
  \alpha(E)\circ\alpha(N)=(E+N)\circ F=N\ne F
\]
(the Jordan product in $T_2(K)$ has zero diagonal entries in characteristic $2$, while $F$ has diagonal entry $1$). The center of
$T_2(\mathbf F_2)$ is $\{0,I\}$. Since $\alpha\ne0$ and is invertible, a
representation $\alpha=\lambda\sigma$ with central $\lambda$ would force
$\lambda=I$ and then $\sigma=\alpha$, which is impossible. Thus the
standard form fails in characteristic $2$ already for $T_2$.

In fact, exhaustive exact enumeration shows: among the $24$ invertible
preservers over $\mathbf F_2$, exactly $4$ preserve $\circ$ and hence are
Jordan homomorphisms; the other $20$ are nonstandard. More generally, among
all $224$ preservers over $\mathbf F_2$, exactly $48$ preserve $\circ$ and
are standard under the product-preserving definition.

---

## 5. Direct products of fields

The standard form allows a central multiplier, not merely a scalar-field
multiplier. For direct products of fields in odd characteristic, the
central-multiplier form survives all $K$-linear preservers.

### Theorem 5.1 (direct products of fields, char $\ne2$, $K$-linear)

Let $K$ be a field with $\operatorname{char}K\ne2$, and let
$A=K^n$, $B=K^m$ ($n,m\ge1$). A $K$-linear map
$\alpha:K^n\to K^m$, with coordinate functionals
$\ell_r(x)=\sum_{i=1}^n c_{ri}x_i$, preserves zero Jordan products iff for
each $r$ there is at most one index $i_r$ with $c_{ri_r}\ne0$.

For $n=m$, every such map can be written $\alpha=\lambda\,\sigma$ with
$\lambda\in Z(A)=A$ and $\sigma:A\to A$ a (not necessarily unital) Jordan
homomorphism in the product-preserving sense; explicitly
$\sigma_r(x)=x_{i_r}$ when row $r$ is nonzero and $\sigma_r(x)=0$
otherwise. A surjective $\alpha$ is exactly a monomial map
\[
  \alpha(x)_r=c_r\,x_{\pi(r)}\qquad(c_r\in K^\times,\ \pi\in S_n),
\]
and is $\lambda$ times the permutation automorphism.

#### Proof

In $K^n$, $x\circ y=2(x_1y_1,\ldots,x_ny_n)$; since $2\ne0$, this is zero
iff $x_i y_i=0$ for all $i$. If row $r$ had two nonzero entries $c_{ri},c_{rj}$
with $i\ne j$, taking $x=e_i$ and $y=e_j$ would give
$\ell_r(x)\ell_r(y)=c_{ri}c_{rj}\ne0$, contradicting preservation.
Conversely, if each row has support at most one, then $x_i y_i=0$ for all $i$
implies $\ell_r(x)\ell_r(y)=c_{ri_r}^2 x_{i_r}y_{i_r}=0$ or the row is zero.
The factorization with $\lambda_r=c_{ri_r}$ and coordinate projections is
immediate, and $\sigma$ preserves $\circ$ because
$\sigma(x\circ y)_r=2x_{i_r}y_{i_r}=2\sigma_r(x)\sigma_r(y)
=(\sigma(x)\circ\sigma(y))_r$ (with zero coordinates also clear).
Surjectivity for a square matrix forces a permutation of the basis
coordinates with nonzero coefficients. $\square$

In characteristic $2$, a commutative product has $x\circ y=2xy=0$ for all
$x,y$. Consequently every additive map from $K^n$ to itself is itself a
Jordan homomorphism in the product-preserving sense, and the standard form
holds vacuously as $\alpha=1\cdot\alpha$. Thus there is no direct-product
obstruction in that case.

---

## 6. Reproducible exact checks

The script `verify_t2.py` uses only Python integers and exact arithmetic; its
output is in `verification_t2.txt`.

1. It exhaustively enumerates all $p^9$ linear maps $T_2(\mathbf F_p)\to
   T_2(\mathbf F_p)$ for $p=2,3$ and tests every zero pair. Counts and ranks
   agree exactly with the three-relator criterion \eqref{eq:three}:
   * $p=2$: $224$ preservers, rank distribution
     $\{0:1,\,1:49,\,2:150,\,3:24\}$;
   * $p=3$: $219$ preservers, rank distribution
     $\{0:1,\,1:74,\,2:120,\,3:24\}$.
   For $p=3$, the $24=2\cdot3\cdot2^2$ rank-$3$ maps match Corollary 3.2.
2. It exhaustively verifies, among all $512$ linear maps over $\mathbf F_2$,
   that the characteristic-$2$ criterion of Theorem 4.1 holds for exactly the
   same $224$ maps.
3. It verifies that the explicit $\mathbf F_2$ map
   $\alpha(E)=E+N,\ \alpha(F)=F+N,\ \alpha(N)=F$ preserves all zero pairs,
   has rank $3$, fixes $I$, and fails product preservation:
   $\alpha(E\circ N)=\alpha(N)=F\ne N=\alpha(E)\circ\alpha(N)$.
4. It verifies under the product-preserving definition that among the $224$
   preservers over $\mathbf F_2$, exactly $48$ preserve $\circ$, and among
   the $24$ invertible ones exactly $4$ preserve $\circ$ (so $20$ are
   nonstandard).
5. It verifies the degenerate $\mathbf F_3$ map
   $\alpha(a,b,c)=cN$ from Remark 3.3 preserves all zero pairs.

The derivative counterexample of Remark 2.2 is an exact symbolic identity over
$\mathbf F_3(t)$ and is written out explicitly there.

---

## 7. Scope and unresolved items

* Theorem 3.1 is an exact classification for $T_2(K)$ over fields of
  characteristic $\ne2$, for $K$-linear maps (which includes all additive maps
  when $K$ is prime or $\mathbf Q$).
* Theorem 4.1 is exact for $K$-linear maps in characteristic $2$ (in
  particular all additive maps over $\mathbf F_2$). The standard-form question
  in characteristic $2$ must use the product-preserving definition; our
  explicit $\mathbf F_2$ example and exhaustive counts settle it for
  $T_2(\mathbf F_2)$.
* For non-prime fields, additive maps that are not $K$-linear (such as formal
  differentiation in Remark 2.2) are not classified; additivity alone fails
  already the sufficiency direction of \eqref{eq:three}.
* Triangular algebras $T_n$ with $n\ge3$, incidence algebras, arbitrary rings
  with nilpotents or without $1/2$, and non-additive maps are not settled by
  this note.
