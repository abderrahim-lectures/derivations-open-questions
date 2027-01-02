# BD-64: degenerate and non-unital zero-Jordan-product preservers

## Main results

This note gives complete arbitrary-map classifications in two degenerate situations, explicit additive and nonadditive counterexamples to a general standard-form classification, and exact finite-field counts.  The main finite example is an **additive bijection** on $\mathbb F_9$ that preserves zero Jordan products but is not a central multiple of a Jordan homomorphism.  A second example on $\mathbb Z[x]$ shows that the same phenomenon occurs without $1/2$.

No novelty claim is made.  The survey already warns that rings without nonzero anticommuting pairs obstruct this preserver problem.  The contribution here is the exact arbitrary-map criterion, explicit certificates, and exhaustive finite counts.

## 1. Definitions and the known matrix theorem

All rings below are associative.  Unless a theorem explicitly says *unital*, rings may be nonunital.  For a ring $A$, write

$$
x\circ y=xy+yx,\qquad
\operatorname{ZJ}(A)=\{(x,y)\in A^2:x\circ y=0\}.
$$

An arbitrary function $\alpha:A\to B$ is **zero-Jordan-product preserving** if

$$
(x,y)\in\operatorname{ZJ}(A)\quad\Longrightarrow\quad
(\alpha(x),\alpha(y))\in\operatorname{ZJ}(B).
$$

No additivity, surjectivity, or preservation of $0$ is included in this definition.  Equivalently, $\alpha$ is a homomorphism of the loop graphs whose ordered edge sets are $\operatorname{ZJ}(A)$ and $\operatorname{ZJ}(B)$.

A **Jordan homomorphism** $\sigma:A\to B$ is an additive map satisfying
$\sigma(x\circ y)=\sigma(x)\circ\sigma(y)$ for all $x,y$.  The standard form in the matrix theorem is

$$
\alpha(x)=\lambda\sigma(x),\qquad \lambda\in Z(B),
$$

where $Z(B)$ is the center of $B$.  This form is always sufficient, without any characteristic hypothesis: centrality of $\lambda$ and additivity/Jordan multiplicativity of $\sigma$ give

$$
\alpha(x)\circ\alpha(y)
=\lambda^2\bigl(\sigma(x)\circ\sigma(y)\bigr)
=\lambda^2\sigma(x\circ y).
$$

In particular, every standard-form map is additive.

For precision, the local book states the following.

- **Lemma 7.19.** Let $R,Q$ be unital rings with $1/2$, let $B=M_n(R)$ with $n\ge3$, and let $\alpha:B\to Q$ be additive and zero-Jordan-product preserving.  If $\sum_i x_i\circ y_i=0$, then $\sum_i\alpha(x_i)\circ\alpha(y_i)=0$.  In particular, $\alpha$ preserves equal Jordan products.
- **Theorem 7.20.** Under the same hypotheses on $R,Q,B,\alpha$, if $B^\alpha=\alpha(B)$ is a **4-free subset of $Q$**, then there are $\lambda\in Z(Q)$ and a Jordan homomorphism $\sigma:B\to Q$ such that $\alpha(x)=\lambda\sigma(x)$ for all $x$.
- **Corollary 7.21.** Let $R$ be unital with $1/2$, let $B=M_n(R)$ with $n\ge4$, and let $\alpha:B\to B$ be surjective, additive, and zero-Jordan-product preserving.  Then $\alpha(x)=\lambda\sigma(x)$ for some $\lambda\in Z(B)$ and Jordan homomorphism $\sigma:B\to B$.

Here “4-free” is the technical functional-identity condition in Definition 3.1 of the book (basic functional identities of the specified arities have only standard solutions), not a cardinality assumption.  These statements are at `books/functional-identities-2007.txt`, Section 7.3, printed pages 210–214; Definition 3.1 is on printed pages 53–54.  The survey states the $n\ge4$ corollary as Theorem 4.18 on p. 2330002-65 of `sources/BresarFiApp2023.txt`.  The original paper is [Chebotar–Ke–Lee–Zhang, *On Maps Preserving Zero Jordan Products*](https://doi.org/10.1007/s00605-005-0371-7).

The same survey, immediately before Theorem 4.18, notes that a ring may have no pairs of nonzero anticommuting elements and cites the Weyl algebra.  The book's Example 3.18 proves this for the complex first Weyl algebra (`books/zero-product-determined-algebras-2021.txt`, printed pages 52–53).

## 2. Exact classifications for degenerate relation graphs

For this note, call a nonzero ring $A$ a **ZJ-domain** if

$$
x\circ y=0\quad\Longrightarrow\quad x=0\ \text{or}\ y=0.
$$

This terminology is local to the note.  The condition includes the case $x=y$.

### 2.1 Arbitrary target: criterion for a degenerate source

**Theorem 1.** Let $A$ be a ZJ-domain, let $B$ be an arbitrary ring, and let $\alpha:A\to B$ be an arbitrary function.  Then $\alpha$ preserves zero Jordan products if and only if

$$
\alpha(0)\circ\alpha(x)=0\qquad	ext{for every }x\in A.
$$

**Proof.** Since $A$ is a ZJ-domain, $\operatorname{ZJ}(A)$ consists exactly of the pairs with $x=0$ or $y=0$.  Preservation for the pairs $(0,x)$ gives the displayed condition.  Conversely, if the displayed condition holds, symmetry of $\circ$ also gives $\alpha(x)\circ\alpha(0)=0$, so every source pair with a zero coordinate is preserved.  $\square$

Consequently:

1. Every $\alpha$ with $\alpha(0)=0$ preserves.  In particular, **every additive map out of a ZJ-domain preserves**, with no condition on the target and no surjectivity hypothesis.
2. Fixing $0$ is not necessary for an arbitrary target.  A constant map with value $c$ preserves exactly when $c\circ c=2c^2=0$.
3. If $B$ is also a ZJ-domain, the criterion reduces exactly to $\alpha(0)=0$.  Indeed, the source pair $(0,0)$ forces $\alpha(0)\circ\alpha(0)=0$, and the target ZJ-domain property forces $\alpha(0)=0$; the converse is part 1.

Thus, for ZJ-domains $A,B$ of the same finite cardinality $q$, there are exactly $q^{q-1}$ arbitrary preservers $A\to B$, namely all zero-fixing functions.  Exactly $(q-1)!$ of them are surjective.

### 2.2 Arbitrary source: vertex-cover criterion for a ZJ-domain target

**Theorem 2.** Let $A$ be arbitrary, let $B$ be a ZJ-domain, and put $Z_\alpha=\alpha^{-1}(0)$.  An arbitrary function $\alpha:A\to B$ preserves zero Jordan products if and only if

$$
(x,y)\in\operatorname{ZJ}(A)\quad\Longrightarrow\quad x\in Z_\alpha\ \text{or}\ y\in Z_\alpha.
$$

In other words, $Z_\alpha$ is a vertex cover of the source loop graph, loops included.  Taking $(x,y)=(0,0)$ shows in particular that $0\in Z_\alpha$.

**Proof.** If $\alpha$ preserves and $(x,y)\in\operatorname{ZJ}(A)$, then $\alpha(x)\circ\alpha(y)=0$.  The ZJ-domain property of $B$ says that one of the two images is zero.  Conversely, if one of $x,y$ belongs to $Z_\alpha$, the corresponding target Jordan product has a zero factor and hence vanishes.  $\square$

This single criterion contains both parts of Theorem 1 when the source is also a ZJ-domain.  It also gives the following nonunital extreme case.

**Corollary 3.** If $A^2=0$ and $B$ is a ZJ-domain, the only preserver $\alpha:A\to B$ is the zero map.  If instead $B^2=0$ as well, every function $A\to B$ preserves.

**Proof.** If $A^2=0$, every pair, including $(x,x)$, lies in $\operatorname{ZJ}(A)$.  Preservation gives $\alpha(x)\circ\alpha(x)=0$, so the ZJ-domain property of $B$ gives $\alpha(x)=0$.  If $A^2=B^2=0$, both relation graphs are total.  $\square$

### 2.3 Commutative domains and characteristic hypotheses

If $A$ is a commutative ring without nonzero zero divisors and multiplication by $2$ is injective on $(A,+)$, then $A$ is a ZJ-domain: $x\circ y=2xy=0$ first implies $xy=0$, then $x=0$ or $y=0$.  Here “without nonzero zero divisors” does not imply the existence of a unit.  This applies to fields of characteristic different from $2$, to $\mathbb Z$, $\mathbb Z[x]$, and to the nonunital ring $2\mathbb Z$.  It does **not** require $2$ to be invertible.

By contrast, if $2A=0$ and $A\ne0$, then $x\circ x=2x^2=0$ for every $x$, so no nonzero $A$ of additive exponent $2$ is a ZJ-domain.  Section 5 treats the resulting characteristic-$2$ situation separately.

## 3. Complete finite classification on $\mathbb F_9$

Let

$$
\mathbb F_9=\mathbb F_3(i),\qquad i^2=2=-1.
$$

Its characteristic is $3$, and $1/2=2$ exists.  It is a commutative domain, hence a ZJ-domain.  Theorem 1 therefore classifies **all** arbitrary endomaps: they preserve exactly when they fix $0$.

### 3.1 An explicit additive bijective nonstandard preserver

Define

$$
\alpha(a+bi)=(a+b)+bi,\qquad a,b\in\mathbb F_3.
$$

Its matrix in the basis $(1,i)$ is $\begin{pmatrix}1&1\\0&1\end{pmatrix}$, and its inverse is $(a,b)\mapsto(a-b,b)$.  Thus $\alpha$ is additive and bijective.  Since $\alpha(0)=0$, it preserves zero Jordan products by Theorem 1.

To see that it is not standard, first classify Jordan endomorphisms of $\mathbb F_9$.  Because the ring is commutative and $2$ is invertible, a Jordan homomorphism $\sigma$ is multiplicative:

$$
2\sigma(xy)=\sigma(2xy)=\sigma(x\circ y)
=\sigma(x)\circ\sigma(y)=2\sigma(x)\sigma(y).
$$

A nonzero multiplicative endomorphism of a field is unital.  It fixes $\mathbb F_3$, and $t=\sigma(i)$ satisfies $t^2=2$.  The only roots are $t=i$ and $t=-i$, giving respectively the identity and Frobenius $x\mapsto x^3$.  Including the zero map, there are exactly three Jordan endomorphisms:

$$
0,\qquad \mathrm{id},\qquad F(x)=x^3.
$$

Now suppose $\alpha=\lambda\sigma$.  The zero $\sigma$ is impossible.  For nonzero $\sigma$, $\sigma(1)=1$, so $\alpha(1)=1$ forces $\lambda=1$.  But

$$
\alpha(i)=1+i,\qquad \mathrm{id}(i)=i,\qquad F(i)=i^3=-i=2i,
$$

and $1+i$ equals neither $i$ nor $2i$.  Hence $\alpha$ is not a central multiple of a Jordan homomorphism.

### 3.2 Exact counts

The three Jordan endomorphisms give $27$ representations $(\lambda,\sigma)$ but only $17$ distinct standard maps:

- $\lambda\cdot0$ gives only the zero map;
- $x\mapsto\lambda x$ gives nine maps;
- $x\mapsto\lambda x^3$ gives nine maps;
- the latter two families meet only at the zero map.  Indeed, if $\lambda x=\mu x^3$ for all $x$ with $\lambda,\mu\ne0$, evaluation at $x=1$ gives $\lambda=\mu$, and evaluation at $x=i$ then gives $\lambda i=\lambda(-i)$, hence $2\lambda i=0$, impossible in $\mathbb F_9$.

Thus there are $1+8+8=17$ standard maps.  Exactly $16$ are surjective: the eight nonzero scalar multiples of $\mathrm{id}$ and the eight nonzero scalar multiples of $F$.

| Class of maps $\mathbb F_9\to\mathbb F_9$ | Preservers | Standard-form preservers | Nonstandard preservers |
|---|---:|---:|---:|
| All arbitrary maps | $9^8=43\,046\,721$ | $17$ | $43\,046\,704$ |
| Surjective arbitrary maps | $8!=40\,320$ | $16$ | $40\,304$ |
| Additive maps | $81$ | $17$ | $64$ |
| Additive surjections | $48$ | $16$ | $32$ |

The arbitrary-map row follows from Theorem 1.  The additive-surjection count is $|GL_2(\mathbb F_3)|=(9-1)(9-3)=48$.

### 3.3 Exhaustive verification performed

`verify_degenerate.py` uses only exact integer modular arithmetic.  It checks:

- the field operations and absence of nonzero source anticommuting pairs;
- all $81$ ordered pairs for the explicit $\alpha$, plus additivity and bijectivity;
- all $81$ additive maps, of which exactly $48$ are surjective and all $81$ preserve;
- all additive Jordan endomorphisms, obtaining exactly $\{0,\mathrm{id},F\}$;
- all $27$ standard-form representations, obtaining $17$ distinct maps and $16$ surjections;
- **all $9!=362\,880$ bijections**, verifying that a bijection preserves exactly when it fixes $0$, with $40\,320$ preservers and $16$ standard preservers.

The machine-readable output is `verification_results.json`.  The $9^8$ arbitrary-map count is proved by Theorem 1, not obtained by brute-force enumeration; all surjective arbitrary maps were exhaustively enumerated.

## 4. Additive bijection without $1/2$, and nonunital examples

### 4.1 The ring $\mathbb Z[x]$

Let $A=B=\mathbb Z[x]$.  This is a unital commutative domain of characteristic $0$; $2$ is regular but $1/2$ does not exist.  Define $\beta$ by permuting the free additive basis:

$$
\beta(1)=x,\qquad \beta(x)=1,\qquad
\beta(x^n)=x^n\quad(n\ge2),
$$

and extend $\mathbb Z$-linearly.  Then $\beta$ is an additive bijection (its own inverse), and $\beta(0)=0$.  Since $\mathbb Z[x]$ is a ZJ-domain, $\beta$ preserves zero Jordan products.

Suppose $\beta=\lambda\sigma$ in standard form.  Commutativity and regularity of $2$ imply that the Jordan homomorphism $\sigma$ is multiplicative, as in Section 3.1.  If $\sigma=0$, then $\beta=0$, impossible.  Otherwise $\sigma$ is a nonzero multiplicative endomorphism of a domain and hence $\sigma(1)=1$.  Therefore

$$
\lambda=\beta(1)=x.
$$

Evaluation at $x$ would then give

$$
1=\beta(x)=x\sigma(x).
$$

This is impossible in $\mathbb Z[x]$: the right-hand side has constant term $0$, while the left-hand side has constant term $1$.  Hence $\beta$ is an additive bijective preserver outside the standard form, even though the ring is unital and has characteristic $0$.

### 4.2 A nonunital arbitrary surjection

Let $A=B=2\mathbb Z$, a nonunital commutative ring without nonzero zero divisors.  Define $\gamma$ to swap $2$ and $4$ and fix every other element.  Then $\gamma$ is a bijection fixing $0$, hence a preserver by Theorem 1.  It is not additive, since

$$
\gamma(2+2)=\gamma(4)=2,\qquad
\gamma(2)+\gamma(2)=4+4=8.
$$

Every standard-form map is additive, so $\gamma$ is nonstandard.  This example is surjective and uses no unit or $1/2$.

### 4.3 Why a nonzero value at $0$ can sometimes work

Let $D=\mathbb F_3[\varepsilon]/(\varepsilon^2)$ and let $\delta:\mathbb F_9\to D$ be the constant map $\delta(x)=\varepsilon$.  The source is a ZJ-domain, and

$$
\delta(0)\circ\delta(x)=\varepsilon\circ\varepsilon
=2\varepsilon^2=0.
$$

Thus $\delta$ preserves by Theorem 1, despite $\delta(0)\ne0$.  It is nonadditive and therefore nonstandard.  The script checks all $81$ source ordered pairs exactly.  This example marks the precise boundary of the statement “zero-fixing is necessary”: it is necessary for a ZJ-domain **target**, not for an arbitrary target.

## 5. Characteristic $2$: the relation becomes total in the commutative case

If $A$ is commutative and $2A=0$, then

$$
x\circ y=xy+yx=2xy=0
$$

for all $x,y$.  Hence $\operatorname{ZJ}(A)=A^2$.  If $A$ and $B$ are both commutative of additive exponent $2$, **every function** $A\to B$ preserves zero Jordan products.

For the smallest example, take $A=B=\mathbb F_2$ and define

$$
\eta(0)=1,\qquad \eta(1)=0.
$$

Then $\eta$ is a surjective preserver.  It is nonadditive because $\eta(0)=1\ne0$, and therefore nonstandard.  Exhaustive checking of all four functions $\mathbb F_2\to\mathbb F_2$ found:

- all four preserve;
- exactly two are additive, namely $0$ and $\mathrm{id}$;
- exactly two are surjective, namely $\mathrm{id}$ and $\eta$;
- only $\mathrm{id}$ is a surjective standard-form map.

This characteristic-$2$ phenomenon is distinct from the sparse-relation ZJ-domain case: in characteristic $2$, every nonzero element has a nonzero anticommuting loop $(x,x)$.

## 6. Scope and obstruction to a broader classification

These examples do not contradict Lemma 7.19, Theorem 7.20, or Corollary 7.21: the matrix-size and image-freeness hypotheses are absent.  Several examples **are** surjective, so they also show that surjectivity cannot compensate for the loss of those hypotheses.  They prove that **additivity, bijectivity, unitality, characteristic different from $2$, and even existence of $1/2$ do not by themselves force the standard form**.  A broad classification must exclude or separately describe relation-degenerate sources and targets; for arbitrary maps, the exact graph/vertex-cover criteria above are the appropriate classification.

No general classification of all associative rings is claimed here.  The original paper's Springer page redirected to authentication when fetched, so the literature check for these explicit examples relied on the supplied survey, book, and the paper's public abstract/metadata; no priority or novelty assertion is based on that fetch.
