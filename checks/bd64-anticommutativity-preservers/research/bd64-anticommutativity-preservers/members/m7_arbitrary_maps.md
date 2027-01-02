# BD-64: arbitrary preservers, scalar twists, and degenerate relations

## 1. Definitions and the standard theorem

All rings below are associative. They need not be unital unless this is stated.
For a ring $A$, put

$$x\circ y=xy+yx,\qquad
\Gamma_A=\{(x,y)\in A^2:x\circ y=0\}.$$

A map $\alpha:A\to B$ **preserves zero Jordan products** (equivalently,
preserves anticommutativity) if

$$(x,y)\in\Gamma_A\implies(\alpha(x),\alpha(y))\in\Gamma_B.$$

Thus it is exactly a homomorphism of the binary relation, with no additivity,
linearity, surjectivity, zero-preservation, or reflection built into the
definition. The relation is symmetric, but it is useful to keep all ordered
pairs, including $x=y$. A **Jordan homomorphism** here means an additive map
$\sigma$ satisfying $\sigma(x\circ y)=\sigma(x)\circ\sigma(y)$, as in Section
1.3 of *Functional Identities*.

In particular, every map of the standard form

$$\alpha(x)=\lambda\sigma(x),$$

with $\lambda$ central and $\sigma$ a Jordan homomorphism, is additive. This
observation is used in all the nonstandard-form conclusions below.

For comparison, the local source `books/functional-identities-2007.txt`,
Section 7.3, states:

* **Lemma 7.19.** Let $R,Q$ be unital rings with $1/2$, $B=M_n(R)$ with
  $n\ge3$, and let $\alpha:B\to Q$ be additive and preserve zero Jordan
  products. Then $\sum_i x_i\circ y_i=0$ implies
  $\sum_i\alpha(x_i)\circ\alpha(y_i)=0$.
* **Theorem 7.20.** Under the same ring and additivity hypotheses, if the
  image $\alpha(B)$ is a 4-free subset of $Q$ in the precise functional-
  identity sense of Definition 3.1 of that book, then
  $\alpha(x)=\lambda\sigma(x)$ for a central $\lambda\in Q$ and a Jordan
  homomorphism $\sigma$.
* **Corollary 7.21** (Chebotar--Ke--Lee--Zhang). Let $R$ be unital with $1/2$,
  $B=M_n(R)$, $n\ge4$, and let $\alpha:B\to B$ be surjective, additive, and
  zero-Jordan-product preserving. Then $\alpha(x)=\lambda\sigma(x)$ for a
  central $\lambda$ and a Jordan homomorphism $\sigma$.

The original paper is [Chebotar--Ke--Lee--Zhang, *On Maps Preserving Zero
Jordan Products*](https://doi.org/10.1007/s00605-005-0371-7), Monatsh. Math.
149 (2006), 91--101. The results below do not contradict it: they show what
happens when additivity or surjectivity is removed, and when the relation is
degenerate.

## 2. A large family of bijective nonadditive preservers

Let $R$ be a **nonzero unital ring**, not necessarily commutative, let
$C=Z(R)$, and let $n\ge2$. Write $S=\{cI_n:c\in C\}$ for the central scalar
matrices. For any bijection $f:C\to C$, define the **central scalar twist**

$$T_f(X)=
\begin{cases}
 f(c)I_n,&X=cI_n\in S,\\
 X,&X\notin S.
\end{cases}$$

It is immediate that $T_f$ is bijective: it maps $S$ bijectively to itself and
fixes its complement pointwise. When $R$ is commutative, $C=R$ and $S$ is the
usual set of scalar matrices.

### Theorem 1 (two exact hypotheses under which every scalar twist works)

Assume one of the following:

1. **Characteristic $2$:** $2R=0$, and $f:C\to C$ is any bijection; or
2. **$2$ is a non-zero-divisor in $R$:** $2r=0\Rightarrow r=0$, and $f$
   fixes $0$ and every nonunit of $C$ (so $f$ is arbitrary on the units of
   $C$).

Then $T_f$ and $T_{f^{-1}}$ preserve zero Jordan products. Hence $T_f$ is a
bijective automorphism of $\Gamma_{M_n(R)}$, not merely a one-way preserver.
Moreover, $T_f(0)=0$ exactly when $f(0)=0$, and $T_f(I)=I$ exactly when
$f(1)=1$. If $f\ne\operatorname{id}_C$, then $T_f$ is not additive and cannot
have the standard form $\lambda\sigma$ with $\sigma$ additive Jordan.

**Proof.** Bijectivity was noted above. Suppose $X\circ Y=0$.

In case (1), if neither $X$ nor $Y$ belongs to $S$, both are fixed and the
conclusion is immediate. If $X=cI\in S$, then $T_f(X)=f(c)I$ is central, so
for any $Z$,

$$T_f(X)\circ Z=2f(c)Z=0.$$

The same argument applies if $Y\in S$. Thus every zero pair is preserved.
The inverse satisfies the same hypothesis, proving reflection as well.

In case (2), the only members of $S$ changed by $T_f$ are $uI$ with $u$ a
unit of $C$. If neither input is a changed member of $S$, both inputs are
fixed and there is nothing to prove. If $X=uI$ with $u$ a unit of $C$, then

$$0=X\circ Y=2uY.$$

Multiplying by $u^{-1}$ and using that $2$ is a non-zero-divisor gives $Y=0$.
Since $f(0)=0$, $T_f(Y)=0$, and hence $T_f(X)\circ T_f(Y)=0$. The case
$Y=uI$ is identical. Again $f^{-1}$ satisfies the same hypotheses.

Finally, choose $a\in C$ with $f(a)\ne a$ and let $E_{12}$ be the indicated
matrix unit. Both $E_{12}$ and $aI+E_{12}$ lie outside $S$. Therefore

$$T_f(aI+E_{12})=aI+E_{12}\ne f(a)I+E_{12}
 =T_f(aI)+T_f(E_{12}).$$

So $T_f$ is nonadditive. Every central multiple of an additive Jordan
homomorphism is additive, which rules out the standard form. $\square$

### Corollary 1 (additivity cannot be removed, even with surjectivity)

If $2$ is a non-zero-divisor in $R$, let $f$ transpose $1$ and $-1$ and fix
every other element. These are distinct because $2$ is a non-zero-divisor.
Then $T_f$ is bijective, zero-preserving, nonadditive, and preserves the
zero-Jordan relation in both directions.

For example, this gives such a map on $M_n(\mathbb Q)$ for every $n\ge2$.
Taking $n\ge4$ meets every hypothesis of Corollary 7.21 except additivity.
The map interchanges $I$ and $-I$ and fixes every other matrix.

If $2R=0$, one may instead transpose $0$ and $1$ and fix every other element
of $C$. This gives a bijective nonadditive preserver with $T_f(0)=I$ on every
$M_n(R)$, $n\ge2$. Zero-preservation is not a remedy: the finite-field example
below has $T_f(0)=0$ and $T_f(I)=I$.

### Exact finite examples

* **$M_2(\mathbb F_5)$, zero and identity preserved.** Let $f$ transpose $2$
  and $3$ and fix $0,1,4$. Then $T_f(0)=0$, $T_f(I)=I$, and

  $$T_f(2I+E_{12})=2I+E_{12},\qquad
  T_f(2I)+T_f(E_{12})=3I+E_{12}.$$

* **$M_2(\mathbb F_4)$, characteristic $2$, zero and identity preserved.**
  Write $\mathbb F_4=\{0,1,\omega,\omega^2\}$, where
  $\omega^2=\omega+1$. Let $f(a)=a^2$, i.e. $f$ fixes $0,1$ and interchanges
  $\omega,\omega^2$. Then $T_f(0)=0$, $T_f(I)=I$, and

  $$T_f(\omega I+E_{12})=\omega I+E_{12},\qquad
  T_f(\omega I)+T_f(E_{12})=\omega^2I+E_{12}.$$

* **$M_n(\mathbb F_2)$.** Let $f$ interchange $0,1$. Then $T_f$ interchanges
  $0,I$ and fixes all nonscalar matrices. It is a nonadditive bijective
  relation automorphism.

* **$M_2(\mathbb F_3)$.** Interchange $I$ and $-I$ and fix every other matrix.
  This is zero-preserving, bijective, and nonadditive.

These are explicit coefficient-level formulas, not existence arguments using
choice.

## 3. Surjectivity cannot simply be dropped from the additive theorem

### Theorem 2

Let $F$ be a field of characteristic different from $2$, let $n\ge2$, and put
$N=E_{12}\in M_n(F)$. The map

$$\alpha(X)=\operatorname{tr}(X)N$$

is $F$-linear and preserves zero Jordan products, but is not surjective and is
not of the form $\lambda\sigma$ for central $\lambda$ and additive Jordan
$\sigma$.

**Proof.** The image is $FN$, so $\alpha$ is not surjective. For any $X,Y$,
not just a zero-Jordan pair,

$$\alpha(X)\circ\alpha(Y)
 =2\operatorname{tr}(X)\operatorname{tr}(Y)N^2=0,$$

because $N^2=0$. Thus $\alpha$ preserves zero Jordan products.

Suppose $\alpha=\lambda\sigma$. Since the center of $M_n(F)$ is $FI$, write
$\lambda=cI$. As $\alpha(E_{11})=N\ne0$, $c\ne0$ and
$c\sigma(E_{11})=N$. The Jordan property gives

$$2\sigma(E_{11})=\sigma(E_{11}\circ E_{11})
 =\sigma(E_{11})\circ\sigma(E_{11})=2\sigma(E_{11})^2,$$

so $\sigma(E_{11})^2=\sigma(E_{11})$ because $\operatorname{char}F\ne2$.
Squaring $c\sigma(E_{11})=N$ yields
$c^2\sigma(E_{11})^2=N^2=0$, hence $\sigma(E_{11})^2=0$. Idempotence then
gives $\sigma(E_{11})=0$, contradicting $c\sigma(E_{11})=N\ne0$. $\square$

Taking $F=\mathbb Q$ and any $n\ge4$ shows that the conclusion of Corollary
7.21 fails if only surjectivity is omitted. There is no conflict with Theorem
7.20: its 4-free-image hypothesis is not asserted for this one-dimensional
image.

More generally, any map whose image is pairwise Jordan-null is a preserver.
For instance, a constant map $x\mapsto c$ is a preserver whenever
$c\circ c=2c^2=0$.

## 4. Complete treatment of two degenerate regimes

### Theorem 3 (no pairs of nonzero anticommuting elements)

Suppose $\Gamma_A$ is contained in $(\{0\}\times A)\cup(A\times\{0\})$.
A map $\alpha:A\to B$ preserves zero Jordan products **if and only if**

$$\alpha(0)\circ\alpha(y)=0\qquad\text{for every }y\in A.$$

In particular, **every** function $\alpha:A\to B$ with $\alpha(0)=0$ is a
preserver, including arbitrary nonadditive surjections when $A=B$.

**Proof.** Necessity follows by applying the definition to $(0,y)$.
Conversely, if $x\circ y=0$, then $x=0$ or $y=0$; symmetry of the Jordan
product and the displayed condition give the conclusion. $\square$

For commutative rings, the source hypothesis has the following exact
characterization.

### Theorem 4

A commutative ring $R$ has no pair of nonzero elements $x,y$ with
$x\circ y=0$ if and only if $R$ has no zero divisors and $2$ is a
non-zero-divisor.

**Proof.** If such nonzero $x,y$ with $xy=0$ exist, then
$x\circ y=2xy=0$. If $2t=0$ with $t\ne0$, then
$t\circ t=2t^2=(2t)t=0$. Thus the no-nonzero-pair condition implies both
asserted properties. Conversely, in a commutative ring with no zero divisors
and $2$ a non-zero-divisor, $x\circ y=2xy=0$ forces $x=0$ or $y=0$. $\square$

Consequently, every zero-preserving function on a commutative domain of
characteristic different from $2$ preserves zero Jordan products. This
includes polynomial rings over such domains and nonunital domains; no matrix
or unitality hypothesis is needed.

A second extreme occurs when $R$ is commutative and $2R=0$. Then
$x\circ y=2xy=0$ for all $x,y$. A map $\alpha:R\to B$ is a preserver exactly
when its image is pairwise Jordan-null. If $B$ is also commutative with
$2B=0$, then every function $R\to B$ whatsoever is a preserver.

## 5. Exact exhaustive verification

`verify_scalar_twists.py` implements prime-field arithmetic and the explicit
$\mathbb F_4$ multiplication table. It enumerates **every ordered pair**,
checks preservation and reflection, checks bijectivity, and enumerates every
ordered pair for additivity. It uses no floating point, randomness, or
sampling. The saved output is `verification.txt`.

| Map | Ordered pairs | Zero pairs checked | Preservation/reflection failures | Additive failures |
|---|---:|---:|---:|---:|
| $M_2(\mathbb F_3)$ scalar twist | 6,561 | 417 | 0 / 0 | 468 |
| $M_2(\mathbb F_5)$ scalar twist | 390,625 | 4,705 | 0 / 0 | 3,732 |
| $M_2(\mathbb F_2)$ scalar twist | 256 | 88 | 0 / 0 | 88 |
| $M_3(\mathbb F_2)$ scalar twist | 262,144 | 7,456 | 0 / 0 | 3,064 |
| $M_2(\mathbb F_4)$ scalar twist | 65,536 | 5,056 | 0 / 0 | 1,512 |

For $\operatorname{tr}(X)E_{12}$ on $M_2(\mathbb F_5)$, the script checked
all 390,625 ordered pairs: 4,705 zero-Jordan premises, no preservation
failure, no additivity failure, and image size $5<625$.

Run from this directory with:

```sh
python3 verify_scalar_twists.py
```

## 6. Scope

These results settle the arbitrary-map problem in the two degenerate regimes
of Section 4 and provide broad, explicit obstructions to weakening the
standard matrix theorem. They do **not** classify all relational
endomorphisms of $M_n(R)$, all additive nonsurjective preservers, or the
additive theory at $n=2,3$. No claim of literature novelty is made for these
elementary constructions.
