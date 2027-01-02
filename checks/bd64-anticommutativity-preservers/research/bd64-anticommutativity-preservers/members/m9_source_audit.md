# BD-64: source audit and direct consequences

**Scope.** This is a source-level audit of the three supplied texts, with several deductions checked explicitly. It does not claim a new general classification. The main new-to-this-workspace synthesis is the explicit field case in Section 6, obtained directly from the 2006 preserver theorem and the 2025 classification of Jordan multiplicative self-maps.

## 1. Definitions and conventions

Let $A$ and $Q$ be associative rings and write
$$x\circ y=xy+yx.$$
A map $\alpha:A\to Q$ **preserves zero Jordan products** (equivalently, preserves anticommutativity in the one-sided preserver sense) if
$$x\circ y=0\quad\Longrightarrow\quad \alpha(x)\circ\alpha(y)=0\qquad(x,y\in A).$$
There is no converse implication and, initially, no additivity, linearity, injectivity, or surjectivity.

* **Additive** means $\alpha(x+y)=\alpha(x)+\alpha(y)$. It does not in general mean scalar-linear. If $\alpha$ is additive and $2$ is invertible on the additive groups, then $\alpha(x/2)=\alpha(x)/2$: indeed $2\alpha(x/2)=\alpha(x)$.
* A **Jordan homomorphism** in the 2007 book is an additive map $\sigma$ such that
  $$\sigma(x\circ y)=\sigma(x)\circ\sigma(y).$$
  Thus $\sigma(x^2)=\sigma(x)^2$ when $2$ is invertible. In a 2-torsion-free associative codomain this is also equivalent to the frequently used quadratic-plus-triple definition
  $$\sigma(x^2)=\sigma(x)^2,\qquad \sigma(xyx)=\sigma(x)\sigma(y)\sigma(x),$$
  since $2x^2=x\circ x$ and $2xyx=x\circ(x\circ y)-x^2\circ y$.
* A ring or additive group **admits the operator $1/2$** if every element has a unique half. For a unital ring this is equivalent to $2\cdot1$ being invertible. It is stronger than being 2-torsion-free: $\mathbb Z$ is 2-torsion-free but does not admit $1/2$.
* If $\lambda\in Z(Q)$ and $\sigma$ is a Jordan homomorphism, then $\alpha=\lambda\sigma$ always is a zero-Jordan preserver:
  $$\alpha(x)\circ\alpha(y)=\lambda^2\sigma(x\circ y).$$
  No invertibility is needed for this easy direction.
* If $2A=0$ **and $2Q=0$**, then on both rings $x\circ y=xy-yx=[x,y]$, so zero-Jordan preservation is exactly commutativity preservation. In particular, the two notions coincide on one ring of characteristic 2. The assumption $2A=0$ alone only makes the source relation the commutator relation; it does not turn the target Jordan product into a commutator. This explains why the $1/2$ theory cannot simply be quoted in characteristic 2.
* Some recent papers use $(xy+yx)/2$ as the Jordan product. Over rings with $1/2$ this changes normalization, not the zero relation; constant solutions of the full Jordan-multiplicativity equation change accordingly.

## 2. Exact statements in *Functional Identities* (2007), Section 7.3

### Lemma 7.19

Let $R,Q$ be unital rings admitting $1/2$, let $B=M_n(R)$ with $n\ge3$, and let $\alpha:B\to Q$ be an additive zero-Jordan-product preserver. Then, for every finite family $x_i,y_i\in B$,
$$\sum_i x_i\circ y_i=0\quad\Longrightarrow\quad \sum_i\alpha(x_i)\circ\alpha(y_i)=0.$$
In particular, $x\circ y=u\circ v$ implies $\alpha(x)\circ\alpha(y)=\alpha(u)\circ\alpha(v)$.

There is **no surjectivity or 4-freeness hypothesis** in this lemma. The proof uses matrix-unit identities (7.37)--(7.40); the third index is used in the proof of (7.40).

A particularly useful equivalent normalization follows from $(1/2)\circ(x\circ y)=x\circ y$ and additivity:
$$\boxed{\ \alpha(x)\circ\alpha(y)=\frac12\alpha(x\circ y)\circ\alpha(1).\ } \tag{N}$$
Consequently, $\alpha$ is Jordan exactly when $\alpha(1)\circ\alpha(z)=2\alpha(z)$ for every $z\in B$. If $\alpha(1)=0$, all Jordan products in the image vanish. If $\alpha(1)=\lambda 1_Q$ for a central unit $\lambda$, then $\sigma=\lambda^{-1}\alpha$ is Jordan **without any 4-free or surjectivity hypothesis**: (N) becomes $\lambda^2(\sigma(x)\circ\sigma(y))=\lambda^2\sigma(x\circ y)$. This normalization was also independently posted by m6 as board finding f10.

### Theorem 7.20

Let $R,Q$ be unital rings admitting $1/2$, let $B=M_n(R)$ with $n\ge3$, and let $\alpha:B\to Q$ be an additive zero-Jordan-product preserver. Suppose that **the image $\alpha(B)$ is a 4-free subset of $Q$**. Then there are $\lambda\in Z(Q)$ and a Jordan homomorphism $\sigma:B\to Q$ such that $\alpha=\lambda\sigma$.

The final paragraph of the proof gives a useful strengthening not displayed in the theorem statement:
$$\lambda=\alpha(1)\in Z(Q)^{\times},\qquad \sigma=\lambda^{-1}\alpha,\qquad \sigma(1)=1.$$
More precisely, the proof obtains $\gamma(\alpha(1))^2=1$ and $\lambda^{-1}=\gamma\alpha(1)$. Thus invertibility is a proved consequence, not an extra hypothesis.

### Corollary 7.21 (also Theorem 4.18 in the 2023 survey)

Let $R$ be a unital ring admitting $1/2$, let $B=M_n(R)$ with $n\ge4$, and let $\alpha:B\to B$ be a **surjective additive** zero-Jordan-product preserver. Then $\alpha=\lambda\sigma$ as above.

The deduction from Theorem 7.20 is exactly:

1. Corollary 2.22 of the book gives $\operatorname{FI-deg}(M_n(R))\ge n$ for every unital $R$; together with the comparison of strong freeness and freeness, $M_n(R)$ is a 4-free subset of itself when $n\ge4$.
2. Surjectivity gives $\alpha(B)=B$, so the image is 4-free.
3. Theorem 7.20 applies.

No injectivity is asserted. The 2023 statement at p. 2330002-65 is the same result with $R$ renamed $S$ and $\sigma$ renamed $\varphi$.

### A direct unequal-codomain corollary

The same argument proves slightly more. If $B=M_n(R)$ with $n\ge3$, $Q$ is unital with $1/2$, and $\alpha:B\to Q$ is surjective additive and zero-Jordan preserving, then the conclusion holds whenever **$Q$ itself is 4-free**. For example, $Q=M_m(S)$ with $m\ge4$ and $S$ unital works. The source size $n$ need only be at least 3; only the codomain's 4-freeness is used after surjectivity.

**Image warning.** The hypothesis in Theorem 7.20 is on $\alpha(B)$, not merely on $Q$. A smaller image inside a 4-free ring need not be 4-free; the book's Corollary 3.5 gives inheritance in the upward, not downward, direction.

## 3. What the standard form does and does not imply

Under Corollary 7.21, Section 2 gives
$$\lambda=\alpha(1)\in Z(B)^{\times},\qquad \sigma=\lambda^{-1}\alpha.$$
Consequently $\sigma$ is surjective. It is also unital, either directly from $\sigma(1)=1$ or because surjectivity supplies $x$ with $\sigma(x)=1$, and the Jordan identity for $x\circ1$ gives $2=2\sigma(1)$.

If $\alpha=\lambda\sigma=\mu\tau$ with $\lambda,\mu$ central and $\sigma,\tau$ unital, evaluation at $1$ gives $\lambda=\mu=\alpha(1)$; if the multipliers are units, then $\sigma=\tau$.

**Surjective need not mean injective over a general base ring.** Let
$$R=\mathbb Q[X_1,X_2,\ldots]$$
and define a unital ring endomorphism $\rho:R\to R$ by
$$\rho(X_1)=0,\qquad \rho(X_{i+1})=X_i\quad(i\ge1).$$
It is surjective, since every $X_i=\rho(X_{i+1})$, but not injective, since $X_1\in\ker\rho$. For any $n\ge4$, entrywise extension $\sigma=M_n(\rho)$ is a surjective, noninjective, unital ring endomorphism of $M_n(R)$. Hence $\alpha=\sigma$ satisfies every hypothesis of Corollary 7.21 and is a Jordan homomorphism, but neither $\alpha$ nor the canonical $\sigma=\alpha(1)^{-1}\alpha$ is injective. Any formulation claiming a Jordan **isomorphism** from the corollary alone would therefore be false.

## 4. The zJpd route to the triple identity

The 2021 book calls an associative $F$-algebra $A$ **zero Jordan product determined (zJpd)** if $A^+$ is zero product determined. Proposition 1.3, which applies to a general nonassociative multiplication, gives equivalent formulations. In particular, $A$ is zJpd iff for every vector space $W$ and every bilinear $\Phi:A^2\to W$ with
$$x\circ y=0\Longrightarrow\Phi(x,y)=0,$$
there is a linear $T:A\to W$ such that $\Phi(x,y)=T(x\circ y)$.

The following proposition is immediate from the sources but is worth making explicit.

**Proposition 4.1.** Let $A$ be zJpd over a field $F$, and let $\alpha:A\to Q$ be an $F$-linear zero-Jordan-product preserver into an associative $F$-algebra $Q$. Then there is an $F$-linear $\tau:A\to Q$ such that
$$\alpha(x)\circ\alpha(y)=\tau(x\circ y).$$
Therefore
$$\sum_i x_i\circ y_i=0\Longrightarrow\sum_i\alpha(x_i)\circ\alpha(y_i)=0,$$
and
$$\alpha(xyx)\circ\alpha(y)=\alpha(yxy)\circ\alpha(x)\qquad(x,y\in A). \tag{4.17}$$

*Proof.* Apply Proposition 1.3(iv) to $\Phi(x,y)=\alpha(x)\circ\alpha(y)$. The sum conclusion follows by linearity of $\tau$. Finally, associativity gives
$$(xyx)\circ y=xyxy+yxyx=(yxy)\circ x,$$
so applying $\tau$ proves (4.17). $\square$

Theorem 3.15 of the 2021 book states that a unital algebra over a field of characteristic not 2 is zJpd if it is generated as an algebra by idempotents. Corollary 3.17(a) consequently gives:

**Settled first step for all $n\ge2$.** If $\operatorname{char}F\ne2$, $S$ is any unital $F$-algebra, and $\alpha:M_n(S)\to Q$ is $F$-linear and zero-Jordan preserving, then Proposition 4.1 applies. In particular, the key triple identity (4.17) holds even for $n=2$. This is only a first step, not the scalar--Jordan classification. Also, this zJpd argument requires $F$-linearity, whereas Lemma 7.19 proves its stronger ring/module statement for additive maps but starts at $n=3$.

For completeness, the tensor version behind Proposition 1.3 is
$$\ker\circ=\operatorname{span}_F\{x\otimes y:x\circ y=0\},$$
where $\circ:A\otimes A\to A$ is induced by the Jordan product. This is exactly what makes every finite relation among Jordan products pass through $\alpha$.

## 5. The Jordan homomorphism occurring in the standard form

Remark 7.7 of the 2007 book invokes Jacobson--Rickart, *Jordan homomorphisms of rings*, Theorem 7. A precise modern restatement is Proposition 3.7 in [Brešar, 2024](https://arxiv.org/abs/2410.07052): if $S$ is unital and $n\ge2$, every Jordan homomorphism from $M_n(S)$ to an arbitrary ring is a sum of a homomorphism and an antihomomorphism on the whole ring. The modern statement uses the quadratic-plus-triple definition when no $1/2$ hypothesis is present; the 2007 prose calls the decomposition a "direct sum."

This refines $\sigma$ in Theorem 7.20 and Corollary 7.21 (where $1/2$ makes the two Jordan-homomorphism conventions equivalent). It does **not** lower the preserver theorem's $n\ge4$ hypothesis: the obstruction to applying the proof at $n=2,3$ is the earlier 4-free functional-identity step, not Jacobson--Rickart's theorem.

For a field $F$, much more explicit information is now available. Gogić--Tomašević (2025) classify **arbitrary**, not assumed additive, maps $\phi:M_n(F)\to M_n(F)$ satisfying
$$\phi(XY+YX)=\phi(X)\phi(Y)+\phi(Y)\phi(X).$$
For $n\ge2$ and $\operatorname{char}F\ne2$, exactly two types occur:

1. $\phi$ is constant equal to $P/2$ for an idempotent $P$; or
2. there are an invertible $T$ and a ring monomorphism $\omega:F\to F$ such that, for all $X$,
   $$\phi(X)=T\omega(X)T^{-1}\quad\text{or}\quad \phi(X)=T\omega(X)^tT^{-1}.$$
Here $\omega$ acts entrywise. Every nonconstant solution is automatically additive and injective. Their abstract explicitly notes that the analogous characterization fails in characteristic 2. Sources: [peer-reviewed DOI](https://doi.org/10.1007/s00010-025-01208-y), [arXiv v3](https://arxiv.org/abs/2503.24094).

Full Jordan multiplicativity is stronger than merely preserving zero Jordan products, so this 2025 theorem is not itself a classification of arbitrary BD-64 preservers. It is, however, exactly what is needed to make the $\sigma$ in Corollary 7.21 explicit over a field.

## 6. Explicit classification in the field case covered by CKLZ

**Theorem 6.1 (direct combination of the cited results).** Let $F$ be a field with $\operatorname{char}F\ne2$ and let $n\ge4$. A map $\alpha:M_n(F)\to M_n(F)$ is a surjective additive zero-Jordan-product preserver if and only if there are $\lambda\in F^{\times}$, an invertible $T\in M_n(F)$, and a field automorphism $\omega\in\operatorname{Aut}(F)$ such that
$$\boxed{\ \alpha(X)=\lambda T\omega(X)T^{-1}\quad\text{for all }X\ }$$
or
$$\boxed{\ \alpha(X)=\lambda T\omega(X)^tT^{-1}\quad\text{for all }X.\ }$$
In particular, every such $\alpha$ is bijective, and $\alpha(I)=\lambda I$.

*Proof of necessity.* Corollary 7.21 gives $\alpha=\lambda\sigma$ with $\lambda=\alpha(I)$ central, $\sigma$ surjective unital Jordan, and $\lambda$ a unit. Here $Z(M_n(F))=FI$, so write $\lambda\in F$. Surjectivity of $\alpha$ forces $\lambda\ne0$. Since $\sigma$ is surjective and nonconstant, the Gogić--Tomašević classification rules out the constant case and gives the two displayed forms for $\sigma$ with a ring monomorphism $\omega$. Surjectivity of $\sigma$ now forces $\omega(F)=F$: for every $c\in F$, surjectivity onto $cI$ (after conjugating by $T^{-1}$) shows that $c$ lies in the image of $\omega$. Thus $\omega$ is a field automorphism. The original $\alpha$ is therefore bijective.

*Proof of sufficiency.* Entrywise $\omega$ is a ring automorphism, conjugation by $T$ is a ring automorphism, and transpose is a ring antiautomorphism. All preserve the symmetric product $XY+YX$ (the antiautomorphism reverses the two summands), and scalar multiplication by $\lambda$ is central. Hence each displayed map is a Jordan preserver multiplied by a central unit. It is additive, surjective, and bijective. $\square$

This is an exact classification only in the regime already covered by CKLZ; it supplies no evidence by itself for or against the same conclusion at $n=2,3$.

## 7. Related literature and boundaries

* The original CKLZ paper is [Chebotar--Ke--Lee--Zhang, 2006](https://doi.org/10.1007/s00605-005-0371-7). Its zbMATH review, [Zbl 1109.16030](https://zbmath.org/5081935), explicitly identifies $\lambda=\alpha(1)$ as central and confirms the hypotheses $1/2$, $n\ge4$, additive and surjective.
* Zhao--Hou, [Jordan zero-product preserving additive maps on operator algebras](https://doi.org/10.1016/j.jmaa.2005.04.015), is a parallel operator-algebra result. The reviewed theorem says that a bounded linear surjection from a unital C*-algebra to a C*-algebra preserving zero Jordan products is an invertible central multiplier times a surjective Jordan homomorphism. It should not be confused with the purely algebraic matrix-ring hypotheses.
* Fošner--Kuzma--Kuzma--Sze, [Maps preserving matrix pairs with zero Jordan product](https://doi.org/10.1080/03081081003600463), studies possibly nonlinear one-sided preservers on **Hermitian or complex symmetric matrix spaces**, with injectivity/continuity hypotheses and conclusions initially on rank-one matrices. It is not a full classification of arbitrary maps on all of $M_n(\mathbb C)$.
* The 2023 survey notes that the Weyl algebra has no pair of nonzero anticommuting elements. The 2021 book's Example 3.18 proves this for the **complex** first Weyl algebra by comparing top degrees in $y$. Thus broad standard-form assertions cannot be extended to arbitrary algebras without additional nondegeneracy.

### Precise unresolved walls left by these sources

1. At $n=3$, Lemma 7.19 works, but the uniform self-4-freeness used in Corollary 7.21 is unavailable. At $n=2$, the matrix-unit lemma is unavailable too, although the $F$-linear zJpd argument still gives (4.17).
2. The theorem does not apply merely with 2-torsion-freeness, nor in characteristic 2.
3. Surjectivity is used in the corollary to prove image 4-freeness. Theorem 7.20 shows the exact way to weaken it: assume 4-freeness of the image, or surject onto a 4-free codomain.
4. Additivity and one-sided preservation do not imply injectivity over a general unital base ring, as Section 3 shows.
5. zJpd gives factorization through the Jordan product, not by itself centrality of $\alpha(1)$ or the scalar--Jordan normal form.

## 8. Source ledger

Local supplied texts checked directly:

* `books/functional-identities-2007.txt`: definitions around lines 422--470 and 8452--8460; Corollary 2.22 around 2351; Definition 3.1 around 2656; Remark 7.7 around 10292; Section 7.3 around 10880--11143.
* `sources/BresarFiApp2023.txt`: Theorem 4.18 and the zJpd discussion around lines 4249--4404.
* `books/zero-product-determined-algebras-2021.txt`: Proposition 1.3 around lines 267--289; Definition 3.14 and Theorem 3.15 around 2303--2480; Example 3.18 immediately following; Section 7.3 around 5441 onward for Jordan-homomorphism terminology.

The files `section-7.3-excerpt.txt`, `zjpd-excerpt.txt`, `original-zbmath.txt`, `fosner-zbmath.txt`, and `zhao-hou-zbmath.txt` in this directory preserve the principal local/review excerpts used. The technical definition of 4-freeness is reproduced separately in `dfree-notes.md`.
