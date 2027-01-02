# BD-64, member m6: structural positive results and sharpness of the hypotheses

All rings below are associative.  A unital ring is said to contain \(1/2\)
if 2 is a unit in it.  For \(x,y\) in an associative ring write
\[
  x\circ y=xy+yx .
\]
A map \(\alpha:A\to B\) is **additive** if it is a homomorphism of abelian
groups (not assumed linear over a field).  A **Jordan homomorphism** is an
additive map satisfying
\[
  \alpha(x\circ y)=\alpha(x)\circ\alpha(y)
\]
for all \(x,y\).  An **additive zero-Jordan-product preserver** satisfies
\[
  x\circ y=0\quad\Longrightarrow\quad \alpha(x)\circ\alpha(y)=0. \tag{ZJ}
\]
Important: in characteristic 2 the minus and plus signs coincide, so
\[
  x\circ y=xy+yx=xy-yx=[x,y];
\]
thus in characteristic 2, (ZJ) is exactly preservation of zero commutators.

## 1. The exact known statements used

Let \(R,Q\) be unital rings with \(1/2\), let \(B=M_n(R)\), \(n\ge 3\), and let
\(\alpha:B\to Q\) be additive.  Lemma 7.19 of
`books/functional-identities-2007.txt` (also `books/zero-product-determined-algebras-2021.txt`,
Section 7.2) states:

> **Lemma 7.19.** If \(\alpha\) is zero-Jordan-product preserving, then
> \[
>   \sum_{t=1}^m x_t\circ y_t=0
>   \quad\Longrightarrow\quad
>   \sum_{t=1}^m \alpha(x_t)\circ\alpha(y_t)=0
>   \qquad(x_t,y_t\in B). \tag{1.1}
> \]
> In particular, equal Jordan products are sent to equal Jordan products.

The proof uses the matrix-unit anticommutation relations and \(n\ge3\); no
hypothesis on the image enters.  For completeness, the elementary key steps
are: for \(a,b\in R\) and matrix units \(e_{ij}\),
\[
  a e_{ij}\circ b e_{kl}=0\quad\text{if }i\ne l,\ j\ne k,
\]
and then comparison of zero Jordan products involving \(e_{kk}\), \(e_{ii}\),
and \(e_{ij}\) yields the three identities underlying (1.1); the details are
the proof of Lemma 7.19 in the source just cited.

Next, a subset \(S\subseteq Q\) is **4-free** in \(Q\) if every functional
identity in four variables on \(S\) with coefficients in the center has only
standard solutions (the formal definition is Definition 3.1 of the same
book).  The book proves that \(M_n(R)\) itself is 4-free for \(n\ge4\).
Theorem 7.20 says:

> **Theorem 7.20.** Let \(R,Q\) be unital with \(1/2\), \(B=M_n(R)\),
> \(n\ge3\), and let \(\alpha:B\to Q\) be additive and zero-Jordan-product
> preserving. If the image \(B^\alpha\) is a 4-free subset of \(Q\), then there
> are \(\lambda\) in the center \(C\) of \(Q\) and a Jordan homomorphism
> \(\sigma:B\to Q\) such that
> \[
>   \alpha(x)=\lambda\,\sigma(x)\qquad(x\in B). \tag{1.2}
> \]

Corollary 7.21 then takes \(Q=B=M_n(R)\), \(n\ge4\), and assumes that
\(\alpha\) is **surjective**.  Surjectivity is used only to turn the image
into all of \(B\), which is 4-free.  Thus the conclusion is (1.2), with
\(\lambda\in Z(M_n(R))\).

## 2. A basic identity and elementary consequences

We keep the hypotheses of Lemma 7.19: \(R,Q\) unital with \(1/2\),
\(B=M_n(R)\), \(n\ge3\), \(\alpha:B\to Q\) additive and (ZJ).

Because \(1/2\in B\), every element of \(B\) is a Jordan product:
\[
  z=z\circ {\textstyle\frac12}1 .
\]
Applying (1.1) to the identity
\[
  x\circ y=(x\circ y)\circ \bigl({\textstyle\frac12}1\bigr)
\]
gives the following central identity:
\[
  \boxed{\ \alpha(x)\circ\alpha(y)
     =\alpha(x\circ y)\circ\left(\frac{\alpha(1)}2\right)
     =\frac12\,\bigl(\alpha(x\circ y)\circ\alpha(1)\bigr)\ } \tag{2.1}
\]
for all \(x,y\in B\).  Here \(\alpha(1)/2\) is legitimate because \(Q\)
contains \(1/2\).  Indeed \(\alpha(1/2)=\alpha(1)/2\) by additivity.

### Proposition 2.2 (criteria for being Jordan)

Under the above hypotheses:

1. \(\alpha\) is a Jordan homomorphism if and only if
   \[
     \alpha(1)\circ\alpha(z)=2\alpha(z)\qquad\text{for all }z\in B. \tag{2.2}
   \]
2. If \(\alpha(1)=0\), then
   \[
     \alpha(x)\circ\alpha(y)=0\qquad\text{for all }x,y\in B. \tag{2.3}
   \]
3. If \(\alpha(1)=\lambda\,1_Q\) for a central unit \(\lambda\in Z(Q)\), then
   \(\sigma:=\lambda^{-1}\alpha\) is a Jordan homomorphism, and hence
   \(\alpha=\lambda\sigma\) is of the standard form (1.2).  Consequently,
   if \(\alpha\) is surjective and \(\alpha(1)\) is a scalar unit, the
   conclusion of Corollary 7.21 holds without assuming 4-freeness or
   surjectivity in the intermediate step.
4. Conversely, for any \(\lambda\in Z(Q)\) and any Jordan homomorphism
   \(\sigma:B\to Q\), the map \(x\mapsto\lambda\sigma(x)\) satisfies (ZJ).

**Proof.** (1) If (2.2) holds, the right side of (2.1) is
\(\frac12\cdot 2\alpha(x\circ y)=\alpha(x\circ y)\), so
\(\alpha(x)\circ\alpha(y)=\alpha(x\circ y)\). Conversely, if \(\alpha\) is
Jordan, then \(\alpha(x\circ y)=\alpha(x)\circ\alpha(y)\); substituting in
(2.1) and using that every \(z\in B\) equals \(z\circ\frac12 1\) gives
\(\alpha(z)\circ\alpha(1)=2\alpha(z)\).

(2) Put \(\alpha(1)=0\) in (2.1).

(3) For \(\alpha(1)=\lambda1_Q\), the central unit assumption gives
\[
  \frac12\,\bigl(\alpha(x\circ y)\circ\lambda1_Q\bigr)
   =\lambda\,\alpha(x\circ y),
\]
so (2.1) becomes \(\alpha(x)\circ\alpha(y)=\lambda\alpha(x\circ y)\).
Writing \(\alpha=\lambda\sigma\) gives
\[
  \lambda^2\bigl(\sigma(x)\circ\sigma(y)\bigr)
   =\lambda^2\sigma(x\circ y),
\]
and \(\lambda^2\) is a unit, so \(\sigma(x\circ y)=\sigma(x)\circ\sigma(y)\).

(4) Immediate by bilinearity of \(\circ\) and centrality of \(\lambda\). ∎

Part 2.2(2) has converse in a useful weak sense: any additive map whose
image lies in a totally Jordan-isotropic subspace also preserves (ZJ), see
Section 4.

### 2.1 What Corollary 7.21 implies on a matrix algebra over a field

Let \(F\) be a field with \(\operatorname{char}F\ne2\), let \(n\ge4\), and let
\(\alpha:M_n(F)\to M_n(F)\) be additive and surjective and satisfy (ZJ).
Corollary 7.21 gives \(\alpha=\lambda\sigma\) with \(\lambda\in F\) (the
center of \(M_n(F)\) consists of scalar matrices).  Since \(\alpha\) is
surjective, \(\lambda\ne0\) and \(\sigma\) is surjective.  For every
\(y\in M_n(F)\), choosing \(x\) with \(\sigma(x)=y\) and using
\(\sigma(1)\circ y=\sigma(1\circ x)=2y\) for all \(y\), setting \(y=I\)
gives \(\sigma(1)=I\).  Since \(n\ge4\), \(M_n(F)\) is 4-free, so Theorem 6.23
of the same book applies to \(\sigma\): it is a direct sum of a
homomorphism and an antihomomorphism relative to a central idempotent of
\(M_n(F)\).  As \(M_n(F)\) is prime, the central idempotent is \(0\) or
\(I\), so \(\sigma\) is an automorphism or an anti-automorphism.
Here \(\sigma\) is only assumed additive, so one must include field
automorphisms of \(F\).  Write \(x^\tau=(\tau(x_{ij}))\) for a field
automorphism \(\tau\in\operatorname{Aut}(F)\) applied entrywise.  Every
unital ring automorphism of \(M_n(F)\) has the form
\[
  x\longmapsto P\,x^\tau\,P^{-1},
  \qquad P\in\mathrm{GL}_n(F),\quad \tau\in\operatorname{Aut}(F).
\]
Indeed, an automorphism maps the center \(FI\) to itself and restricts to
some \(\tau\in\operatorname{Aut}(F)\); applying \(\tau^{-1}\)
entrywise leaves an \(F\)-linear ring automorphism, which is inner by
Skolem–Noether.  An anti-automorphism becomes an automorphism after
composition with the transpose, so it has the form
\[
  x\longmapsto P\,(x^{\mathsf T})^\tau\,P^{-1}.
\]
Hence:

> **Corollary 2.3 (corrected explicit field form).**  Let \(F\) be a field of
> characteristic not 2 and \(n\ge4\).  The additive surjective maps
> \(M_n(F)\to M_n(F)\) satisfying (ZJ) are exactly the maps
> \[
>   x\longmapsto \lambda\,P x^\tau P^{-1}
>   \qquad\text{or}\qquad
>   x\longmapsto \lambda\,P (x^{\mathsf T})^\tau P^{-1}, \tag{2.4}
> \]
> where \(\lambda\in F^\times\), \(P\in\mathrm{GL}_n(F)\), and
> \(\tau\in\operatorname{Aut}(F)\) is applied entrywise.

The factor \(\tau\) is essential: for example, complex conjugation entrywise
on \(M_n(\mathbf C)\) is an additive bijective zero-Jordan-product preserver
that is not covered by the F-linear-only formula.

Conversely every map in (2.4) preserves zero Jordan products: field
automorphisms, transpose, and inner conjugation either preserve or reverse
the order of a product, and multiplication by a central scalar contributes a
factor \(\lambda^2\).  This gives a complete description of the additive
Jordan endomorphisms appearing in the standard form in this field case (the
multiplier is a scalar, and the Jordan endomorphism is a semilinear
automorphism or anti-automorphism).

## 3. Characteristic 2: exact classification of linear preservers for \(n\ge3\)

In characteristic 2, zero Jordan product equals zero Lie product.  We use a
published theorem of Brešar and Šemrl, *On bilinear maps on matrices with
applications to commutativity preservers*, J. Algebra 301 (2006), 803–837,
DOI 10.1016/j.jalgebra.2005.11.002.  As recorded in the Literature and
Comments at p. 218 of `books/functional-identities-2007.txt`, for any field
\(F\) and any finite-dimensional central simple \(F\)-algebra \(A\) with
\(\dim_F A\ne4\), every **linear** map \(\alpha:A\to A\) satisfying
\[
  [\alpha(x^2),\alpha(x)]=0\qquad(x\in A) \tag{3.1}
\]
either has commutative range or has the form
\[
  \alpha(x)=\lambda\,\sigma(x)+\gamma(x)1 \qquad(x\in A), \tag{3.2}
\]
where \(\lambda\in F\), \(\sigma:A\to A\) is a Jordan homomorphism, and
\(\gamma:A\to F\) is a linear functional.  The theorem does not assume
bijectivity.

Now let \(F\) be a field of characteristic 2 and \(n\ge3\), so
\(\dim_F M_n(F)=n^2\ne4\).  Let \(\alpha:M_n(F)\to M_n(F)\) be \(F\)-linear.
If \(\alpha\) preserves zero Jordan products, then it preserves commuting
pairs.  Since \(x\) and \(x^2\) commute, (3.1) holds.  Therefore the
Brešar–Šemrl theorem gives the following dichotomy.

> **Theorem 3.1 (characteristic 2).**  Let \(F\) have characteristic 2 and
> \(n\ge3\).  An \(F\)-linear map \(\alpha:M_n(F)\to M_n(F)\) preserves zero
> Jordan products if and only if either
>
> (i) the image of \(\alpha\) is commutative, i.e.
>     \(\alpha(x)\alpha(y)=\alpha(y)\alpha(x)\) for all \(x,y\); or
>
> (ii) there exist \(\lambda\in F\), a Jordan homomorphism
>      \(\sigma:M_n(F)\to M_n(F)\), and an \(F\)-linear functional
>      \(\gamma:M_n(F)\to F\) such that
>      \[
>        \alpha(x)=\lambda\,\sigma(x)+\gamma(x)I \qquad(x\in M_n(F)). \tag{3.3}
>      \]

Conversely, both alternatives give zero-Jordan-product preservers.  For
(i) this is immediate.  For (ii), in characteristic 2,
\[
  [\alpha(x),\alpha(y)]
   =\lambda^2[\sigma(x),\sigma(y)]
   =\lambda^2\sigma([x,y])
   =\lambda^2\sigma(x\circ y).
\]
Thus \(x\circ y=[x,y]=0\) implies
\(\alpha(x)\circ\alpha(y)=[\alpha(x),\alpha(y)]=0\).

Two points about this theorem:

* It covers \(n=3\) as well as \(n\ge4\), and it does not assume
  surjectivity.
* The central term \(\gamma(x)I\) is genuinely needed in characteristic 2.
  For prime fields (in particular \(F=\mathbf F_2\)), additive maps are
  automatically \(F\)-linear, so the theorem classifies all additive
  preservers over prime fields of characteristic 2.  For extension fields,
  the theorem as stated classifies \(F\)-linear maps; additive but not
  \(F\)-linear maps are not covered by this argument.

If \(\alpha\) is surjective, its image is all of \(M_n(F)\), which is
noncommutative for \(n\ge2\).  Hence only (ii) occurs, with \(\lambda\ne0\).
This is the characteristic-2 replacement for Corollary 7.21.  The term
\(\gamma(x)I\) cannot be removed, as the next example shows.

## 4. Sharp counterexamples in dimension \(n\ge4\)

### 4.1 Additivity cannot be dropped, even for bijective maps and \(n\ge4\)

Let \(F\) be any field with \(\operatorname{char}F\ne2\) (for example
\(F=\mathbf Q\), \(\mathbf R\), or \(\mathbf F_3\)), and let \(n\ge2\).  Choose a
bijection \(\pi:F\to F\) with \(\pi(0)=0\) and \(\pi(1)\ne1\) (for instance,
swap \(1\) and \(2\) when \(2\ne1\), and fix everything else).  Define
\[
  \alpha(x)=
  \begin{cases}
    \pi(c)I,&x=cI\quad(c\in F),\\
    x,&x\notin FI.
  \end{cases} \tag{4.1}
\]
Then \(\alpha\) is a bijection of \(M_n(F)\) onto itself.

We check that \(\alpha\) preserves zero Jordan products.  Suppose
\(x\circ y=0\).  If \(x=cI\) with \(c\ne0\), then
\[
  0=x\circ y=2c\,y,
\]
so \(y=0\), because \(\operatorname{char}F\ne2\).  If \(x=0\), then
\(\alpha(x)=0\).  Similarly when \(y\) is scalar.  If neither \(x\) nor \(y\)
belongs to \(FI\), then \(\alpha(x)=x\) and \(\alpha(y)=y\), so
\(\alpha(x)\circ\alpha(y)=x\circ y=0\).

Thus (4.1) is a bijective (hence surjective) zero-Jordan-product preserver
for every \(n\ge2\), in particular for \(n\ge4\).  It is not additive:
\(E_{11}+I\) is not scalar, so
\[
  \alpha(E_{11}+I)=E_{11}+I,\qquad
  \alpha(E_{11})+\alpha(I)=E_{11}+\pi(1)I\ne E_{11}+I.
\]
It is not of the standard form \(\alpha=\lambda\sigma\) with a Jordan
homomorphism \(\sigma\), either.  Indeed, \(\lambda=0\) is impossible because
\(\alpha\ne0\).  Since \(E_{ii}\) is not scalar for \(n\ge2\),
\(\alpha(E_{ii})=E_{ii}\), hence additivity would give
\[
  \sigma(E_{ii})=\lambda^{-1}E_{ii},\qquad
  \sigma(I)=\sum_i\sigma(E_{ii})=\lambda^{-1}I,
\]
and therefore
\[
  \alpha(I)=\lambda\sigma(I)=I,
\]
contradicting \(\alpha(I)=\pi(1)I\ne I\).

So the additivity hypothesis in Corollary 7.21 cannot be replaced by
bijectivity or surjectivity, even in dimension \(n\ge4\).

### 4.2 Surjectivity cannot be dropped while retaining additivity

Let \(F\) be a field of characteristic not 2, \(n\ge2\) (for use in
Corollary 7.21 take \(n\ge4\)).  Let
\[
  f(x)=x_{11},\qquad \alpha(x)=f(x)E_{12}. \tag{4.2}
\]
This is additive and nonzero, but its image is the one-dimensional subspace
\(F E_{12}\).  Since \(E_{12}^2=0\),
\[
  \alpha(x)\circ\alpha(y)
   =f(x)f(y)(E_{12}^2+E_{12}^2)=0
\]
for every \(x,y\), so (ZJ) holds regardless of the source pair.

It is not of the form \(\lambda\sigma\) with a Jordan homomorphism \(\sigma\).
Indeed \(\alpha(E_{11})=E_{12}\ne0\), so \(\lambda\ne0\), and then
\(\sigma(E_{11})=\lambda^{-1}E_{12}\).  Because \(E_{11}^2=E_{11}\) and
\(2\) is invertible in \(M_n(F)\), every Jordan homomorphism preserves
squares:
\[
  \sigma(E_{11})=\sigma(E_{11}^2)=\sigma(E_{11})^2
   =(\lambda^{-1}E_{12})^2=0,
\]
a contradiction.

More generally, let \(W\subseteq M_n(F)\) be a linear subspace satisfying
\[
  u\circ v=0\qquad\text{for all }u,v\in W. \tag{4.3}
\]
Then **every** map (additive or not) whose image is contained in \(W\) is a
zero-Jordan-product preserver, because all pairs of image values already
anticommute.  For example
\[
  W=\operatorname{span}\{E_{1j}:2\le j\le n\}
\]
satisfies \(E_{1j}E_{1k}=0\) for all \(j,k\ge2\), so \(W^2=0\) and (4.3)
holds.  Moreover, if \(u,v\in W\) and \(\alpha=\lambda\sigma\) with a Jordan
homomorphism \(\sigma\), then \(\sigma(x)\circ\sigma(y)=0\) for all \(x,y\);
since every \(z\in B\) equals \(z\circ\frac12 I\), this forces
\(\sigma(z)=\sigma(z\circ\frac12 I)=\sigma(z)\circ\sigma(\frac12 I)=0\)
for all \(z\), hence \(\alpha=0\).  Thus every nonzero additive map with
image in a totally Jordan-isotropic subspace is nonstandard.

For \(n\ge4\) and \(\operatorname{char}F\ne2\), such an image need not even be
commutative.  Take
\[
  u=E_{12}+E_{34},\qquad v=E_{13}-E_{24}.
\]
Then \(u^2=v^2=0\) and
\[
  uv=-E_{14},\qquad vu=E_{14},
\]
so \(u\circ v=0\), while \(uv\ne vu\).  Hence
\(W_0=\operatorname{span}\{u,v\}\) is totally Jordan-isotropic but
noncommutative as a set of matrices (productwise).  For instance,
\[
  \alpha(x)=x_{11}u+x_{12}v
\]
is a nonzero additive non-surjective preserver with noncommutative image,
and by the preceding paragraph it cannot be a scalar multiple of a Jordan
homomorphism.  This shows that excluding merely commutative images is not
enough: without surjectivity (or a nondegeneracy condition on the image) a
classification has to include a large totally Jordan-isotropic branch of
maps.

### 4.3 The \(1/2\) hypothesis cannot be dropped

#### (a) Characteristic 2, \(F=\mathbf F_2\), \(n\ge2\)

Let \(f(x)=x_{12}\) (the \((1,2)\)-entry in \(\mathbf F_2\)), and define
\[
  \alpha(x)=x+f(x)I. \tag{4.4}
\]
This is additive.  It is bijective: \(I_{12}=0\), and in characteristic 2
\[
  \alpha(\alpha(x))=x+f(x)I+f(x+f(x)I)I=x+2f(x)I=x.
\]
If \(x\circ y=0\) in characteristic 2, then \(xy=yx\), and
\[
  [\alpha(x),\alpha(y)]
   =[x+f(x)I,\;y+f(y)I]=[x,y]=0,
\]
so \(\alpha\) preserves zero Jordan products (i.e. zero commutators).

It is not \(\lambda\sigma\) with \(\lambda\in\mathbf F_2\) and \(\sigma\) a
Jordan homomorphism.  Since \(\alpha\ne0\), \(\lambda=1\), so \(\sigma=\alpha\).
But for \(e_{11},e_{12}\) in \(M_n(\mathbf F_2)\),
\[
  \alpha(e_{11}\circ e_{12})=\alpha(e_{12})=e_{12}+I,
\]
whereas
\[
  \alpha(e_{11})\circ\alpha(e_{12})
   =e_{11}\circ(e_{12}+I)=e_{12}.
\]
Thus \(\alpha\) is not a Jordan homomorphism.  This example works for every
\(n\ge2\), hence for \(n\ge4\), and is additive and surjective.  Observe that
it has exactly the form (3.3) with \(\sigma=\mathrm{id}\) and
\(\gamma=f\).

#### (b) The ring \(\mathbf Z/4\mathbf Z\), which has no \(1/2\), \(n\ge2\)

Let
\[
  \alpha:M_n(\mathbf Z/4\mathbf Z)\longrightarrow M_n(\mathbf Z/4\mathbf Z),
  \qquad
  \alpha(x)=x+2x_{12}I. \tag{4.5}
\]
Here \(2x_{12}\in 2\mathbf Z/4\mathbf Z\), so \(2(2x_{12})=0\pmod4\).
Thus \(\alpha\) is additive and
\[
  \alpha^2(x)=x+2(2x_{12})I=x,
\]
so \(\alpha\) is bijective.

To verify (ZJ), suppose \(xy+yx=0\pmod4\).  Put \(g=2x_{12}\), \(h=2y_{12}\).
Then \(2g=2h=0\) and \(gh=4x_{12}y_{12}=0\) in \(\mathbf Z/4\mathbf Z\).
Compute
\[
  \alpha(x)\alpha(y)+\alpha(y)\alpha(x)
  =(x+gI)(y+hI)+(y+hI)(x+gI)
\]
\[
  =xy+yx+2h\,x+2g\,y+2gh\,I
   =xy+yx=0.
\]
So \(\alpha\) preserves zero Jordan products.

It is not of the form \(\alpha=c\,\sigma\) with \(c\) in the center and
\(\sigma\) a Jordan homomorphism.  The center of \(M_n(\mathbf Z/4\mathbf Z)\)
consists of scalar matrices \(cI\), \(c\in\mathbf Z/4\mathbf Z\).  Surjectivity
forces \(c\) to be a unit, so \(c=1\) or \(3\).  Now
\[
  \alpha(E_{11})=E_{11},\qquad
  \alpha(E_{12})=E_{12}+2I.
\]
Writing \(c^{-1}=c\pmod4\), we would have
\[
  \sigma(E_{11})=cE_{11},\qquad
  \sigma(E_{12})=c(E_{12}+2I)=cE_{12}+2I.
\]
The source identity \(E_{11}\circ E_{12}=E_{12}\) for a Jordan homomorphism
gives
\[
  cE_{12}+2I
   =\sigma(E_{12})
   =\sigma(E_{11})\circ\sigma(E_{12})
   =(cE_{11})\circ(cE_{12}+2I).
\]
The right side equals
\[
  c^2 E_{12}+2cE_{11}+2cE_{11}
   =c^2 E_{12}+4cE_{11}
   =E_{12}\qquad(c^2=1\pmod4).
\]
Thus \(cE_{12}+2I=E_{12}\), which fails for \(c=1\) (giving \(2I=0\)) and
for \(c=3\) (giving \(2E_{12}+2I=0\)).  Contradiction.  Hence this additive
bijective preserver on \(M_n(\mathbf Z/4\mathbf Z)\) (for all \(n\ge2\),
including \(n\ge4\)) is nonstandard.

## 5. Exact finite sanity checks

The file `verify_m6.py` exhausts matrices over the small finite rings
\(\mathbf F_2,\mathbf F_3,\mathbf Z/4\mathbf Z\).  It checks, by exact
integer arithmetic only:

* \(\alpha(x)=x+x_{12}I\) on \(M_3(\mathbf F_2)\): all \(512\) matrices, all
  \(7456\) zero-Jordan-product pairs, preserves \(=\) YES, bijective \(=\) YES;
  and the explicit non-Jordan witness at \(e_{11},e_{12}\).
* \(\alpha(x)=x_{11}E_{12}\) on \(M_2(\mathbf F_3)\): all \(81\) matrices, all
  \(417\) zero-Jordan pairs, preserves \(=\) YES, bijective \(=\) NO.
* the scalar-swap nonlinear bijection on \(M_2(\mathbf F_3)\): all \(417\)
  zero-Jordan pairs, preserves \(=\) YES, bijective \(=\) YES.
* \(\alpha(x)=x+2x_{12}I\) on \(M_2(\mathbf Z/4\mathbf Z)\): all \(256\)
  matrices, all \(4480\) zero-Jordan pairs, preserves \(=\) YES, bijective
  \(=\) YES.
* the exact identities \(u^2=v^2=u\circ v=0\), \(uv=-vu\), \(uv\ne vu\)
  for \(u=E_{12}+E_{34}\), \(v=E_{13}-E_{24}\) in \(M_4\) over the integers.

The symbolic arguments above cover every \(n\ge4\); the finite runs are exact
sanity checks.  The output is recorded in `verification_m6.txt`.

## 6. Summary

1. **Positive result without surjectivity:** under Lemma 7.19's hypotheses,
   if \(\alpha(1)\) is a scalar unit, then \(\alpha\) is automatically a
   scalar multiple of a Jordan homomorphism (Proposition 2.2(3)); if
   \(\alpha(1)=0\), the whole image is Jordan-isotropic (2.2(2)).
2. **Characteristic 2, full linear classification for \(n\ge3\):** Theorem
   3.1 (via Brešar–Šemrl) gives either commutative image or
   \(\alpha(x)=\lambda\sigma(x)+\gamma(x)I\); surjectivity removes the first
   alternative.  This holds without a surjectivity hypothesis and includes
   \(n=3\).
3. **Field form in characteristic not 2:** for \(n\ge4\), additive surjective
   preservers over a field \(F\) of characteristic not 2 are exactly the maps
   in (2.4), with an essential entrywise field automorphism
   \(\tau\in\operatorname{Aut}(F)\) (Corollary 2.3).
4. **Three hypotheses are independently indispensable in dimension
   \(n\ge4\):** additivity (4.1), surjectivity (4.2; plus the whole
   totally-isotropic-image family), and \(1/2\) (4.4 over \(\mathbf F_2\),
   4.5 over \(\mathbf Z/4\mathbf Z\)).
