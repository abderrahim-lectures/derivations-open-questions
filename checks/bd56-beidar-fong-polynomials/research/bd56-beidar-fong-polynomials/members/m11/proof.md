# BD-56: an exact characteristic-2 sharpness certificate

## Main result

Let $Q=M_2(\mathbf F_2)$ and let
$$
f(X_1,X_2)=X_1X_2+X_2X_1 .
$$
This is a proper multilinear polynomial of degree $m=2$. Define
$$
\alpha\begin{pmatrix}a&b\\c&d\end{pmatrix}
=\begin{pmatrix}d&b+c\\b&a\end{pmatrix},
\qquad a,b,c,d\in\mathbf F_2 .
$$
Then:

1. $\alpha:Q\to Q$ is a unital additive bijection and an $f$-homomorphism.
2. There do **not** exist $\lambda\in Z(Q)$, a ring homomorphism or
   antihomomorphism $\sigma:Q\to Q$, and an additive central map
   $\mu:Q\to Z(Q)$ such that $\alpha=\lambda\sigma+\mu$.
3. Nevertheless $\alpha(Q)=Q$, and $Q$ is not $4$-free. Thus this is an
   exact counterexample to deleting the $(2m)$-freeness hypothesis from the
   stated standard-form theorem, even if one also requires the map to be
   bijective and unital and the ambient ring to be simple and prime.

All arithmetic in this file is over $\mathbf F_2$; in particular $2=0$ and
subtraction is addition.

## 1. Verification that $\alpha$ is an $f$-homomorphism

Write
$$
E=E_{11},\quad N=E_{12},\quad M=E_{21},\quad F=E_{22},\quad
I=E+F,\quad S=N+M .
$$
On the basis $(E,N,M,F)$, the map is
$$
\alpha(E)=F,\qquad \alpha(N)=S,\qquad
\alpha(M)=N,\qquad \alpha(F)=E .
$$
Its inverse is explicitly
$$
\alpha^{-1}\begin{pmatrix}A&B\\C&D\end{pmatrix}
=\begin{pmatrix}D&C\\B+C&A\end{pmatrix},
$$
so $\alpha$ is bijective. Also $\alpha(I)=I$.

Both sides of
$$
\alpha(f(x,y))=f(\alpha(x),\alpha(y))
$$
are bilinear. Since $f(x,x)=2x^2=0$, it suffices to check the six unordered
pairs of distinct basis elements. Direct multiplication gives:

| $(x,y)$ | $f(x,y)$ | $\alpha(f(x,y))$ | $f(\alpha(x),\alpha(y))$ |
|---|---:|---:|---:|
| $(E,N)$ | $N$ | $S$ | $S$ |
| $(E,M)$ | $M$ | $N$ | $N$ |
| $(E,F)$ | $0$ | $0$ | $0$ |
| $(N,M)$ | $I$ | $I$ | $I$ |
| $(N,F)$ | $N$ | $S$ | $S$ |
| $(M,F)$ | $M$ | $N$ | $N$ |

For example, $f(N,M)=NM+MN=E+F=I$, while
$f(S,N)=f(N,N)+f(M,N)=0+I=I$. The other rows are the same elementary
matrix-unit calculation. Hence $\alpha$ is an $f$-homomorphism.

## 2. Why $\alpha$ has no standard form

A direct commutation calculation with $N$ and $M$ shows
$Z(Q)=\mathbf F_2I$. Thus $\lambda$ is either $0$ or $1$.

If $\lambda=0$, then $\alpha=\mu$ would be central-valued, contradicting
$\alpha(E)=F\notin Z(Q)$.

Suppose therefore that $\alpha=\sigma+\mu$, where $\sigma$ is a
homomorphism or antihomomorphism and $\mu$ is central-valued. Write
$\mu(N)=uI$ and $\mu(M)=vI$ with $u,v\in\mathbf F_2$. Then
$$
\sigma(N)=S+uI,\qquad \sigma(M)=N+vI .
$$
Because $N^2=M^2=0$, either kind of multiplicativity gives
$\sigma(N)^2=\sigma(M)^2=0$. In characteristic $2$,
$S^2=I$ and $u^2=u$, so
$$
0=(S+uI)^2=(1+u)I,\qquad
0=(N+vI)^2=vI .
$$
Consequently $u=1$, $v=0$, and hence
$\sigma(N)=S+I$ and $\sigma(M)=N$.

Now $E=NM$. If $\sigma$ is a homomorphism, then
$$
\sigma(E)=\sigma(N)\sigma(M)=(S+I)N=SN+N=F+N .
$$
On the other hand $\sigma(E)=\alpha(E)+\mu(E)=F+\mu(E)$, so
$\mu(E)=N$, which is not central.

If $\sigma$ is an antihomomorphism, then
$$
\sigma(E)=\sigma(M)\sigma(N)=N(S+I)=NS+N=E+N .
$$
Comparison with $\sigma(E)=F+\mu(E)$ gives
$\mu(E)=E+F+N=I+N$, again not central. Both cases are impossible, proving
that $\alpha$ has no standard form.

## 3. The exact freeness hypothesis that fails

Since $\alpha$ is bijective, $\alpha(Q)=Q=M_2(\mathbf F_2)$. Let $s_3$ be
the degree-three standard polynomial. In characteristic $2$ all its signs
are $1$. Grouping the degree-four standard identity $s_4=0$ on $2\times2$
matrices according to the last factor gives
$$
\sum_{i=1}^4 F_i(x_1,\ldots,\widehat{x_i},\ldots,x_4)x_i=0,
\qquad
F_i(x_1,\ldots,\widehat{x_i},\ldots,x_4)
=s_3(x_1,\ldots,\widehat{x_i},\ldots,x_4).
$$
This is not the zero solution required by the one-sided $d$-freeness
condition at $d=4$: for example,
$$
s_3(E,N,M)=E+E+F=F\ne0 .
$$
Thus $Q$ fails the stated one-sided condition at degree $4$, and therefore
is not $4$-free. The attached checker verifies the grouped identity, its
equality with the directly expanded $s_4$, and its vanishing for all
$16^4=65{,}536$ tuples. This finite exhaustive computation is an exact
certificate, not a randomized test.

So the example does not contradict the quoted theorem: its image fails the
very hypothesis whose necessity is being tested.

## 4. Exhaustive census on $M_2(\mathbf F_2)$

Every additive map on $Q$ is $\mathbf F_2$-linear and is determined by its
four basis images. There are therefore exactly $2^{16}=65{,}536$ additive
maps. The checker enumerates all of them, all homomorphisms and
antihomomorphisms (including nonunital ones), and all $16$ additive central
maps. It then constructs every map $\lambda\sigma+\mu$. The resulting exact
counts are:

| Object | Count |
|---|---:|
| Additive maps | 65,536 |
| Ring homomorphisms / antihomomorphisms | 7 / 7 |
| Unital homomorphisms / unital antihomomorphisms | 6 / 6 |
| Additive central maps | 16 |
| Maps of standard form $\lambda\sigma+\mu$ | 112 |
| $f$-homomorphisms | 136 |
| Standard $f$-homomorphisms | 14 |
| Nonstandard $f$-homomorphisms | 122 |
| Bijective $f$-homomorphisms | 48 |
| Bijective standard $f$-homomorphisms | 12 |
| Bijective nonstandard $f$-homomorphisms | 36 |

The displayed $\alpha$ is one of the last 36. Restricting $\sigma$ to be
unital does not change the set of standard forms: the additional zero
endomorphism only contributes central maps already present.

For comparison, under the primary paper's left-$f$-centralizer equation
(2), the same exhaustive computation finds exactly $16$ such maps on the
**unital** algebra $M_2(\mathbf F_2)$, and all $16$ are ordinary left
centralizers. Thus no centralizer counterexample is claimed on that unital
ring.

## 5. A nonunital left-$f$-centralizer counterexample

There is a definition issue in the prompt: for general $f$, the permutation
sum in Benkovic--Eremita's equation (2) is not identical to
$f(\phi(x_1),x_2,\ldots)$. The primary source uses
$$
\phi(f(x,y))=\phi(x)y+\phi(y)x
$$
for our symmetric $f$. The following example satisfies this equation and
also the alternative reading $\phi(f(x,y))=f(\phi(x),y)$, so its conclusion
does not depend on that discrepancy.

Inside $M_3(\mathbf F_2)$ put $e=E_{11}$ and $n=E_{23}$, and let
$L=\mathbf F_2e+\mathbf F_2n$. Then
$$
e^2=e,\qquad en=ne=n^2=0 .
$$
$L$ is a commutative, nonunital associative algebra and hence a Lie
subalgebra. It is closed under $f$, since $f(L,L)=0$. Define the internal
additive map
$$
\phi(ae+bn)=an .
$$
The algebra $L$ is nonunital: if $u=ae+bn$ were an identity, then
$un=0$, whereas an identity would satisfy $un=n$. Because $n$
left-annihilates $L$, both sides of the primary equation (2)
vanish; the alternative $f(\phi(x),y)$ reading vanishes as well. But $\phi$
is not a left centralizer:
$$
\phi(e^2)=\phi(e)=n,\qquad \phi(e)e=ne=0 .
$$
Here $L$ is not $2$-torsion-free. It also is not $4$-free: indeed the
nonzero constant map $F=n$ satisfies $Fx=0$ for every $x\in L$, so even the
one-sided condition at $d=1$ fails. This example therefore does **not**
isolate which of those two hypotheses is responsible.

## 6. Precise remaining walls

This certificate does not prove that the numerical threshold $4$ is
minimal. Two exact questions remain:

* For $f=X_1X_2+X_2X_1$, would $3$-freeness of the image, together with
  unitality and bijectivity of $\alpha$, imply the standard form? A
  counterexample would be a prime ring that is $3$-free but not $4$-free
  and carries such a unital bijective nonstandard $f$-homomorphism.
  Establishing whether such a ring and map exist requires a separate
  freeness calibration; the present degree-$4$ certificate does not supply
  it or assert $3$-freeness of $M_2(\mathbf F_2)$.
* In Benkovic--Eremita's Theorem 3.2, can the final left-centralizer
  conclusion fail for a $4$-free algebra of characteristic $2$? The
  nonunital example above is not even $1$-free and hence does not answer
  this question.

Accordingly, the rigorous conclusion is that freeness cannot simply be
omitted and that characteristic $2$ permits large families of nonstandard
maps in low degree. A general arbitrary-$f$ master theorem, and the minimal
freeness/characteristic hypotheses, remain unresolved by this computation.

## 7. Reproduction and source

From this directory run:

```bash
python3 checker.py
lean certificate.lean
```

The Python script uses only Python integers and asserts every count and
identity above. Its successful output includes `alpha code: 0x1268`,
`f-homomorphisms: 136`, and
`bijective nonstandard f-homomorphisms: 36`.

The Lean 4 file compiles with the installed Mathlib toolchain and contains
no `sorry`, custom `axiom`, or `native_decide`. Its `α_f`, `α_bijective`,
`α_one`, and `α_not_standard` theorems kernel-check the main map's
$f$-homomorphism identity, bijectivity, unitality, and lack of standard
form. The nonstandardness theorem is slightly stronger than required: it
assumes only zero preservation and multiplicativity for $\sigma$, and does
not assume additivity of $\mu$. Lean does **not** formalize the exhaustive
census, the grouped $s_4$ computation, or the secondary centralizer example;
those are covered by the exact Python checker.

The primary definition and theorem used for the centralizer comparison are
in Dominik Benkovic and Daniel Eremita, *Characterizing left centralizers by
their action on a polynomial*, Publ. Math. Debrecen 64 (2004), 343--351,
equation (2), condition (1), and Theorem 3.2:
[DOI 10.5486/PMD.2004.2890](https://doi.org/10.5486/PMD.2004.2890).
