# BD-56 contribution m1: f-Jordan maps and f-biderivations

This file gives self-contained results for the two map classes outside the
f-homomorphism / f-derivation / left-f-centralizer triad: f-Jordan additive
maps and biadditive f-biderivations (including Jordan biderivations). All
rings are unital and associative unless stated; all maps are additive
(hence Z-linear). No non-multilinear polarization and no floating point are
used.

Notation: for a multilinear polynomial
\[
 f(X_1,\dots ,X_m)=\sum_{\pi\in S_m} a_\pi X_{\pi(1)}\cdots X_{\pi(m)},
 \qquad m\ge 2,\quad a_\pi\in {\mathbb Z},
\]
put
\[
 c_f=\sum_{\pi\in S_m} a_\pi .
\]
An element $q$ of an abelian group/module is called *regular* here when
$n z=0\Rightarrow z=0$ for the central integer $n$ in question; explicitly,
we write "$c_f$ is M-regular" if $c_f m_0=0$ in a bimodule $M$ implies
$m_0=0$.

## 1. Reduction of f-biderivations to Jordan biderivations

Let $A$ be a unital ring and $M$ a unital $A$-bimodule. In a product with
exactly one argument in $M$ and the remaining arguments in $A$, use the
usual bimodule multiplication. A biadditive map $F:A\times A\to M$ is an
**f-biderivation** if
\[
\begin{aligned}
 F(f(x_1,\dots ,x_m),z)
   &=\sum_{i=1}^m f(x_1,\dots ,x_{i-1},F(x_i,z),x_{i+1},\dots ,x_m),\\
 F(z,f(x_1,\dots ,x_m))
   &=\sum_{i=1}^m f(x_1,\dots ,x_{i-1},F(z,x_i),x_{i+1},\dots ,x_m)
\end{aligned}
\tag{1}
\]
for all $x_i,z\in A$. (This is the definition in Bahmani--Bennis--
Ebrahimi Vishki--Fahid, arXiv:2001.09361, specialized to additive maps.)

### Theorem 1 (module-valued reduction)
Assume $M$ is $(m-1)$-torsion-free as an abelian group and $c_f$ is
$M$-regular. If $F:A\times A\to M$ satisfies (1), then
\[
 F(1,y)=F(y,1)=0\qquad(y\in A), \tag{2}
\]
and, putting
\[
 \beta=\sum_{\pi^{-1}(1)<\pi^{-1}(2)}a_\pi,\qquad
 \gamma=\sum_{\pi^{-1}(1)>\pi^{-1}(2)}a_\pi,
 \qquad \beta+\gamma=c_f,
\]
one has both polarized identities
\[
\begin{aligned}
 F(x_1x_2+x_2x_1,y)
 &=F(x_1,y)x_2+x_2F(x_1,y)+x_1F(x_2,y)+F(x_2,y)x_1,\\
 F(y,x_1x_2+x_2x_1)
 &=F(y,x_1)x_2+x_2F(y,x_1)+x_1F(y,x_2)+F(y,x_2)x_1 .
\end{aligned}
\tag{3}
\]
If moreover $2$ is regular on $M$, then
\[
 F(x^2,y)=F(x,y)x+xF(x,y),\qquad
 F(y,x^2)=F(y,x)x+xF(y,x). \tag{4}
\]
In the case $M=A$, (4) says exactly that each section $x\mapsto F(x,y)$
and $y\mapsto F(x,y)$ is a Jordan derivation of $A$; equivalently $F$ is a
Jordan biderivation.

**Proof.** Substituting $x_1=\cdots=x_m=1$ in the first of (1) gives
\[
 c_f F(1,y)=m c_f F(1,y),
\]
because every mixed polynomial value with one argument
$F(1,y)$ and $m-1$ arguments $1$ equals $c_f F(1,y)$. Hence
$(m-1)c_fF(1,y)=0$. Since $M$ is $(m-1)$-torsion-free, $c_fF(1,y)=0$;
$M$-regularity of $c_f$ gives $F(1,y)=0$. The second identity in (1), with
$z=y$ and all $x_i=1$, gives $F(y,1)=0$ similarly.

Now substitute $(x_1,x_2,1,\dots ,1)$ in the first identity of (1). All
terms with $i\ge 3$ contain $F(1,y)=0$ and vanish. Since
\[
 f(x_1,x_2,1,\dots ,1)=\beta x_1x_2+\gamma x_2x_1,
\]
one obtains
\[
 F(\beta x_1x_2+\gamma x_2x_1,y)
 =\beta F(x_1,y)x_2+\gamma x_2F(x_1,y)
  +\beta x_1F(x_2,y)+\gamma F(x_2,y)x_1. \tag{5}
\]
Interchanging $x_1,x_2$ gives
\[
 F(\beta x_2x_1+\gamma x_1x_2,y)
 =\beta F(x_2,y)x_1+\gamma x_1F(x_2,y)
  +\beta x_2F(x_1,y)+\gamma F(x_1,y)x_2. \tag{6}
\]
Adding (5) and (6), using $\beta+\gamma=c_f$ and additivity of $F$,
yields $c_f$ times the difference of the two sides of the first equation
in (3). Since $c_f$ is $M$-regular, the first equation in (3) follows.
The second equation in (3) is obtained in the same way from the second
identity of (1) (all $i\ge 3$ terms again contain $F(y,1)=0$).

Finally set $x_1=x_2=x$ in (3). Additivity gives
$F(2x^2,y)=2F(x^2,y)$ and the right side is
$2(F(x,y)x+xF(x,y))$. Cancelling the regular integer $2$ gives the first
equation in (4); the second is analogous. $\square$

This is a module-valued version of Theorem 2.1 of
[Bahmani--Bennis--Ebrahimi Vishki--Fahid, arXiv:2001.09361](https://arxiv.org/abs/2001.09361);
the proof above records both slots and the exact cancellation hypotheses.

## 2. Prime-ring standard form for multilinear f-biderivations

We use the standard facts (valid for noncommutative prime rings):

* **Herstein (1957):** if $A$ is prime and $\operatorname{char}A\ne2$, every
  Jordan derivation $A\to A$ is a derivation
  (I. N. Herstein, *Jordan derivations of prime rings*, Proc. Amer. Math.
  Soc. **8** (1957), 1104--1110).
* **Biderivation theorem:** every biderivation $B:A\times A\to A$ of a
  noncommutative prime ring $A$ has the form
  $B(x,y)=\lambda [x,y]$ with $\lambda$ in the extended centroid of $A$
  (M. Brešar, *On generalized biderivations and related maps*, J. Algebra
  **172** (1995), 764--786, DOI 10.1006/jabr.1995.1069; for simple
  $A=M_n(F)$, $\lambda\in F$).

### Theorem 2 (prime-ring classification)
Let $A$ be a noncommutative prime ring with $\operatorname{char}A\ne2$, and
let $f$ have degree $m\ge2$. Assume $c_f\ne0$ in $A$ and
$(m-1)\mathbf 1_A\ne0$ (equivalently, in characteristic $p>0$,
$p\nmid c_f(m-1)$; in characteristic $0$ only $c_f\ne0$ is needed). Then
every additive f-biderivation $F:A\times A\to A$ is of the form
\[
 F(x,y)=\lambda [x,y]\qquad(x,y\in A) \tag{7}
\]
for some $\lambda$ in the extended centroid of $A$ (in particular
$\lambda\in F$ when $A=M_n(F)$, $n\ge2$). Conversely, every map (7)
with central $\lambda$ is an f-biderivation for every multilinear $f$.

**Proof.** The assumptions make $c_f$ regular and $A$ both
$(m-1)$-torsion-free and $2$-torsion-free. By Theorem 1, $F$ is a Jordan
biderivation. Thus for each fixed $y$, $D_y(x)=F(x,y)$ is a Jordan
derivation of the prime ring $A$; Herstein's theorem makes $D_y$ a
derivation. Similarly $x\mapsto F(x,y)$ is a derivation in the second
variable. Hence $F$ is an ordinary biderivation, and the biderivation
theorem gives (7).

Conversely, for central $\lambda$ the telescoping identity
\[
 [f(x_1,\dots ,x_m),z]
  =\sum_{i=1}^m f(x_1,\dots ,x_{i-1},[x_i,z],x_{i+1},\dots ,x_m)
\tag{8}
\]
(and its reversed version for $[z,f(x_1,\dots ,x_m)]$) shows, by
multilinearity of $f$ over central scalars, that
$\lambda[f(x_1,\dots ,x_m),z]$ equals the right side of (1) with
$F(x_i,z)=\lambda[x_i,z]$, and similarly in the second slot. $\square$

## 3. Commutativity is essential: differential-form classification

When $A$ is commutative, the argument changes completely. For multilinear
$f$ one has $f(x_1,\dots ,x_m)=c_f x_1\cdots x_m$.

### Proposition 3
Let $A$ be a commutative unital ring and assume $c_f$ is $A$-regular. Then
a biadditive $F:A\times A\to A$ is an f-biderivation if and only if it is
a biderivation in both variables:
\[
\begin{aligned}
 F(xy,z)&=F(x,z)y+xF(y,z),\\
 F(x,yz)&=F(x,y)z+yF(x,z).
\end{aligned}
\tag{9}
\]
Equivalently, if $\Omega^1_{A/\mathbb Z}$ is the module of Kähler
differentials, such maps are exactly
\[
 F(x,y)=\omega(dx,dy)
\]
for an arbitrary $A$-bilinear form
$\omega:\Omega^1_{A/\mathbb Z}\times\Omega^1_{A/\mathbb Z}\to A$.

Indeed, after expanding $f$ commutatively, (1) becomes $c_f$ times (9);
cancel $c_f$. Conversely, a derivation $x\mapsto F(x,z)$ factors through
$dx$, and derivation in the second argument gives an $A$-bilinear form on
$\Omega^1\otimes_A\Omega^1$.

This already produces non-commutator f-biderivations on a prime (commutative)
ring: take $A=\mathbb Q[t]$, $f(X_1,X_2)=X_1X_2$ (so $c_f=1$), and
\[
 F(p,q)=p'(t)q'(t).
\]
Then (9) holds, but $F\ne\lambda[p,q]=0$. Thus the noncommutativity
assumption in Theorem 2 cannot be dropped.

## 4. f-Jordan additive maps: diagonal polarization

An additive map $\sigma:Q\to Q$ is called **f-Jordan** if
\[
 f(x,\dots ,x)^\sigma=f(x^\sigma,\dots ,x^\sigma)
 \qquad(x\in Q). \tag{10}
\]
For every multilinear $f$ of degree $m$,
\[
 f(x,\dots ,x)=c_f\,x^m,
\]
so (10) is
\[
 c_f\bigl(\sigma(x^m)-\sigma(x)^m\bigr)=0. \tag{11}
\]
Thus the f-Jordan condition depends on $f$ only through the single integer
$c_f$.

### Theorem 4 (power-to-Jordan reduction)
Let $Q$ be a unital ring, $m\ge2$, and let $\sigma:Q\to Q$ be additive with
$\sigma(1)=1$. Assume that $c_f$ is regular in $Q$. If $\sigma$ is
f-Jordan, then the individual non-symmetric words need not be determined,
but the total symmetrization is:
\[
 \sigma\!\left(\sum_{\pi\in S_m}x_{\pi(1)}\cdots x_{\pi(m)}\right)
 =\sum_{\pi\in S_m}x_{\pi(1)}^\sigma\cdots x_{\pi(m)}^\sigma. \tag{12}
\]
If moreover $m!/2$ is regular in $Q$, then $\sigma$ is a Jordan
homomorphism:
\[
 \sigma(xy+yx)=\sigma(x)\sigma(y)+\sigma(y)\sigma(x)
 \qquad(x,y\in Q). \tag{13}
\]
Consequently, if $\sigma$ is onto a prime ring $Q$ of characteristic
different from $2$ and $3$, then $\sigma$ is either a ring homomorphism or
a ring antihomomorphism by Herstein's theorem
(*Jordan homomorphisms*, Trans. Amer. Math. Soc. **81** (1956), 331--341).

**Proof.** By (11) and regularity of $c_f$,
$\sigma(x^m)=\sigma(x)^m$ for all $x$. Define the integer linear
combination
\[
 P_m(x_1,\dots ,x_m)=\sum_{S\subseteq\{1,\dots ,m\}}
 (-1)^{m-|S|}\left(\sum_{i\in S}x_i\right)^m. \tag{14}
\]
Expanding the powers, a word $x_{i_1}\cdots x_{i_m}$ survives exactly when
the set of its indices is all of $\{1,\dots ,m\}$; since the length is
$m$, each index occurs exactly once. Hence
\[
 P_m(x_1,\dots ,x_m)=\sum_{\pi\in S_m}x_{\pi(1)}\cdots x_{\pi(m)}. \tag{15}
\]
Additivity of $\sigma$ and $\sigma(z^m)=\sigma(z)^m$ give (12) (no
division is used here). Put $x_1=x$, $x_2=y$, and
$x_3=\cdots=x_m=1$. Since $\sigma(1)=1$, (12) reads
\[
 \frac{m!}{2}\,\sigma(xy+yx)
 =\frac{m!}{2}\bigl(\sigma(x)\sigma(y)+\sigma(y)\sigma(x)\bigr),
\]
because exactly $m!/2$ permutations put $x$ before $y$. If $m!/2$ is
regular, (13) follows. $\square$

Thus an f-Jordan classification can only be as strong as the
classification of additive power-preservers; the skew part of $f$ is
invisible on the diagonal.

## 5. Exact counterexamples and certificates

### 5.1 Coefficient sum zero defeats f-Jordan classification
Let $Q=M_4(\mathbb Q)$ (a prime ring, and in the standard $(2m)$-free
range for $m=2$), let
\[
 f(X_1,X_2)=X_1X_2-X_2X_1,\qquad c_f=0,
\]
and let $A=E_{12}$ and
\[
 \sigma(x)=x+[A,x].
\]
Then $\sigma$ is unital and additive. Since $f(x,x)=0$ for every $x$,
(10) holds for every $x$: $\sigma$ is f-Jordan. But with
$X=E_{21}$,
\[
 \sigma(X^2)=\sigma(0)=0,\qquad
 \sigma(X)^2=(E_{21}+E_{11}-E_{22})^2=E_{11}+E_{22}\ne0.
\]
Both a homomorphism and an antihomomorphism preserve squares, so
$\sigma$ is neither. The exact check is in `check_jordan_maps.py`
(Part 1).

### 5.2 Characteristic dividing $m!/2$ defeats the polarization conclusion
Let
\[
 A=\mathbb F_3[\varepsilon,\delta]/(\varepsilon,\delta)^3,
 \qquad J=(\varepsilon,\delta),\quad J^3=0,
\]
and let $m=3$, $f(X_1,X_2,X_3)=X_1X_2X_3+X_2X_1X_3$. Then $c_f=2$ is a
unit. Define an additive unital map $\sigma$ by fixing $\mathbb F_3$ and
applying the $\mathbb F_3$-linear map $T:J\to J$ determined by
\[
 T(\varepsilon)=\varepsilon,\quad T(\delta)=\varepsilon,\quad
 T(\varepsilon^2)=T(\varepsilon\delta)=T(\delta^2)=0.
\]
For $x=a+v$ with $a\in\mathbb F_3$, $v\in J$,
\[
 x^3=a^3+3a^2v+3av^2+v^3=a^3\in\mathbb F_3
\]
because $\operatorname{char}A=3$ and $J^3=0$; the same holds for
$\sigma(x)^3$. Hence $\sigma$ preserves cubes and therefore is
f-Jordan. However
\[
 \sigma(\varepsilon\circ\delta)
 =\sigma(2\varepsilon\delta)=0,
\]
while
\[
 \sigma(\varepsilon)\sigma(\delta)+
 \sigma(\delta)\sigma(\varepsilon)
 =\varepsilon^2+\varepsilon^2=2\varepsilon^2\ne0.
\]
So $\sigma$ is not a Jordan homomorphism. Here $m!/2=3=0$ in
$\mathbb F_3$, precisely the failed regularity hypothesis of Theorem 4.
The exhaustive check over all $3^6=729$ elements is Part 2 of
`check_jordan_maps.py`.

### 5.3 Sharp counterexample for f-biderivations in characteristic 2
Take $A=M_2(\mathbb F_2)$ and
\[
 f(X_1,X_2)=X_1X_2+X_2X_1,\qquad c_f=2=0\text{ in }\mathbb F_2.
\]
Let $F_0:A\times A\to A$ be the $\mathbb F_2$-bilinear map with
\[
 F_0(x,y)=x_{12}y_{12}E_{21},
 \qquad\text{where }x=(x_{ij}),\ y=(y_{ij})\in M_2(\mathbb F_2).
\]
Equivalently, $F_0(E_{12},E_{12})=E_{21}$ and $F_0(E_i,E_j)=0$ for all
other pairs of elementary matrix units.
`check_f_biderivations.py` verifies the two identities (1) directly on
all $16^3=4096$ triples $(x_1,x_2,z)\in A^3$. Thus $F_0$ is an
f-biderivation. It is not of the standard form (7), because
\[
 F_0(E_{12},E_{12})=E_{21}\ne0=[E_{12},E_{12}],
\]
and it is not even a Jordan biderivation in the square sense:
\[
 F_0(E_{12}^2,E_{12})=0,\qquad
 F_0(E_{12},E_{12})E_{12}+E_{12}F_0(E_{12},E_{12})
 =E_{11}+E_{22}\ne0.
\]
Here both $c_f=0$ (not regular) and $2=0$ (needed for (4)) fail.

### 5.4 Exact finite confirmation in characteristic 3
For the same $f(X_1,X_2)=X_1X_2+X_2X_1$ on $M_2(\mathbb F_3)$, we
decoded (1) as a homogeneous system of 512 linear equations in the 64
$\mathbb F_3$-coordinates of a biadditive map $F$. Exact row reduction
gives rank $63$ and nullity $1$; the unique solution space is exactly
\[
 \{F(x,y)=\lambda[x,y]:\lambda\in\mathbb F_3\}.
\]
The same computation over $\mathbb F_5$ also gives rank $63$, nullity
$1$. The script prints these ranks, checks the $\mathbb F_3$ kernel
against the commutator, and verifies the characteristic-2 map. This is
an exact finite-model confirmation of Theorem 2.

## 6. What remains open / exact wall

* **Coefficient sum regularity.** Theorem 2 fails when $c_f$ is not
  regular; Section 5.3 gives an exact simple-ring counterexample.
  For f-Jordan maps, $c_f=0$ makes the condition vacuous, so no
  f-dependent classification can exist (Section 5.1).
* **Characteristic divisors.** The $(m-1)$-torsion-free hypothesis in
  Theorem 1 and the regularity of $m!/2$ in Theorem 4 are genuine:
  Section 5.2 shows failure of the latter even with $c_f$ a unit and
  $\sigma(1)=1$. A prime-ring example in characteristic $3$ for Jordan
  homomorphisms would need Herstein's characteristic-3 exceptions.
* **Non-prime rings with idempotents.** Theorem 2 uses primeness (through
  Herstein and the biderivation theorem). On triangular/general unital
  algebras with a nontrivial idempotent, Jordan biderivations are sums of
  a biderivation, an antibiderivation and an extremal biderivation under
  additional conditions (arXiv:2001.09361); classifying f-biderivations
  there lies outside the present prime-ring theorem.
* **Genuinely non-multilinear polynomials.** Nothing here claims a
  polarization theorem without regular factorials; that is the subject of
  the separate polarization directions on the board. The results above
  settle the two non-unary additive/biadditive classes for multilinear
  $f$ and isolate exactly which integer factors must be invertible.

## 7. Reproduction commands and exact output

From `.ultramath/smycxka29/m1/` run:

```text
python3 check_f_biderivations.py
python3 check_jordan_maps.py
```

The first script uses only integer arithmetic modulo the stated prime and
prints:

```text
p=2: equations=512, rank=53, nullity=11
p=3: equations=512, rank=63, nullity=1
p=5: equations=512, rank=63, nullity=1
p=2 explicit F0 verified on all 4096 triples of M_2(F_2)^3
p=2 F0(E12,E12)=E21 != 0, so F0 is not lambda*[x,y].
p=2 Jordan square identity fails: lhs=(0, 0, 0, 0), rhs=(1, 0, 0, 1)
p=3: kernel dimension 1 and spanned by F(x,y)=[x,y].
p=5: kernel dimension 1 (same commutator family).
```

The second script uses integers modulo $3$ and exact integer matrices and
prints:

```text
Part 1: sigma(1)=1; sigma(E21^2)=0 but sigma(E21)^2=E11+E22.
Part 1: sigma is neither a homomorphism nor an antihomomorphism.
Part 2: sigma(x^3)=sigma(x)^3 verified on all 729 elements of A.
Part 2: hence f(x,x,x)=2x^3 is preserved for f=X1X2X3+X2X1X3.
Part 2: sigma(eps o delta)=(0, 0, 0, 0, 0, 0), sigma(eps)sigma(delta)+sigma(delta)sigma(eps)=(0, 0, 0, 2, 0, 0).
Part 2: sigma is not a Jordan homomorphism; m!/2=3=0 in F_3.
```
