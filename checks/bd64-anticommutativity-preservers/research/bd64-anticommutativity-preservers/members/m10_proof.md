# BD-64: sharpness without $1/2$, and the complete surjective $M_2(\mathbf F_2)$ case

**Status.** The arguments below are complete and self-contained. Exact deterministic checks passed in two independent implementations, and nauty independently confirmed the commuting-graph automorphism-group order. No Lean formalization was proposed or used. I do not claim priority or novelty; the literature note at the end records the related work checked. The general classification for $n\ge3$ remains open here.

## 1. Definitions and the theorem being tested

For elements $x,y$ of an associative ring, write
$$x\circ y=xy+yx.$$
A map $\alpha:A\to B$ **preserves zero Jordan products** if
$$x\circ y=0\quad\Longrightarrow\quad \alpha(x)\circ\alpha(y)=0.$$
This is a one-way condition. An additive map $\sigma:A\to B$ is a **Jordan homomorphism** if
$$\sigma(x\circ y)=\sigma(x)\circ\sigma(y)\qquad(x,y\in A).$$
This is the definition in Bresar–Chebotar–Martindale, *Functional Identities* (2007), Sections 1.1 and 7.3. In particular, in characteristic $2$, where $x\circ x=0$ automatically, preserving squares is **not** the definition and is not equivalent to being a Jordan homomorphism. The **standard form** meant below is $\alpha(x)=\lambda\sigma(x)$ with $\lambda$ central in the codomain and $\sigma$ a Jordan homomorphism.

Corollary 7.21 of that book (also Theorem 4.18 in Bresar's 2023 survey) states: if $R$ is unital and admits $1/2$, $n\ge4$, and $\alpha:M_n(R)\to M_n(R)$ is additive, surjective, and zero-Jordan-product preserving, then $\alpha=\lambda\sigma$ for a central $\lambda$ and a Jordan homomorphism $\sigma$. Theorem 7.20 allows a more general codomain $Q$, with $n\ge3$ and the additional hypothesis that the image is a $4$-free subset of $Q$. Lemma 7.19 first upgrades preservation to equal Jordan products under the $1/2$ and $n\ge3$ hypotheses. None of the counterexamples below has $1/2$, so none contradicts those results.

In characteristic $2$,
$$x\circ y=xy+yx=xy-yx=[x,y],$$
so zero-Jordan-product preservation is exactly preservation of commuting pairs, and a Jordan homomorphism is an additive Lie homomorphism.

## 2. Two general elementary lemmas

### Lemma 1: central $2$-torsion perturbations

Let $A$ be a ring and let $c:A\to Z(A)$ be additive. Suppose
$$2c(x)=0\quad\text{and}\quad c(c(x))=0\qquad(x\in A).$$
Then $\alpha(x)=x+c(x)$ is an additive bijection, indeed $\alpha^2=\mathrm{id}$, and
$$\alpha(x)\circ\alpha(y)=x\circ y\qquad(x,y\in A).$$

**Proof.** Additivity is immediate, and
$$\alpha^2(x)=x+2c(x)+c(c(x))=x.$$
Since $c(x),c(y)$ are central, expansion gives
$$\alpha(x)\circ\alpha(y)
=x\circ y+2\bigl(c(y)x+c(x)y+c(x)c(y)\bigr)=x\circ y,$$
because $2c(x)=2c(y)=0$. $\square$

### Lemma 2: a nonadditive bijective preserver from central $2$-torsion

Let $A$ be unital and let $0\ne c\in Z(A)$ satisfy $2c=0$. Define $\tau:A\to A$ by
$$\tau(0)=c,\qquad \tau(c)=0,\qquad \tau(x)=x\quad(x\notin\{0,c\}).$$
Then $\tau$ is a bijective zero-Jordan-product preserver, but is not additive and hence is not of the standard form $\lambda\sigma$.

**Proof.** Clearly $\tau^2=\mathrm{id}$. If $x,y\notin\{0,c\}$, their images are unchanged. If one of them is in $\{0,c\}$ and the other is not, the image pair is either $(c,y)$ or $(0,y)$ (in either order), and
$$c\circ y=2cy=0,\qquad 0\circ y=0.$$
If both are in $\{0,c\}$, all image Jordan products are zero, since $c\circ c=2c^2=(2c)c=0$. Thus the required implication holds. Finally $\tau(0)=c\ne0$, so $\tau$ is not additive. Every $\lambda\sigma$ with additive $\sigma$ is additive. $\square$

Consequently, additivity cannot be dropped even if surjectivity is retained: in characteristic $2$ take $c=1$; in characteristic $4$ take $c=2\cdot1$. This applies in particular to every $M_n(\mathbf F_2)$ and $M_n(\mathbf Z/4\mathbf Z)$.

## 3. Additive surjective counterexamples for every $n\ge2$

Throughout this section $R$ is a **nonzero commutative unital ring**, so $Z(M_n(R))=RI_n$. A useful observation is that if a surjective $\alpha$ has the form $\lambda\sigma$, then $\lambda$ must be a unit: otherwise every entry of every element in its image lies in the proper ideal $\lambda R$, whereas surjectivity requires $1\in\lambda R$. Put $\mu=\lambda^{-1}$, so $\sigma=\mu\alpha$.

### Theorem 1: characteristic $2$

Let $2R=0$ and $n\ge2$. Define
$$\boxed{\alpha(x)=x+x_{12}I_n.}$$
Then $\alpha$ is $R$-linear, surjective (in fact involutive), and satisfies $\alpha(x)\circ\alpha(y)=x\circ y$ for all $x,y$. Nevertheless, $\alpha$ is **not** of the form $\lambda\sigma$ with central $\lambda$ and Jordan homomorphism $\sigma$.

**Proof.** Apply Lemma 1 to $c(x)=x_{12}I_n$. We have $2c(x)=0$ and $c(c(x))=0$, because the $(1,2)$ entry of $I_n$ is zero. The remaining assertions follow from the lemma.

Suppose $\alpha=\lambda\sigma$ as above, and put $\mu=\lambda^{-1}$. Take $x=E_{11}$, $y=E_{12}$, so $z=x\circ y=E_{12}$. Since $\sigma=\mu\alpha$ and $\alpha(u)\circ\alpha(v)=u\circ v$,
$$\sigma(x)\circ\sigma(y)=\mu^2z.$$
On the other hand, $z_{12}=1$, so
$$\sigma(z)=\mu\alpha(z)=\mu(z+I_n).$$
Jordanness would therefore imply
$$\mu(z+I_n)=\mu^2z
\quad\Longrightarrow\quad I_n=(\mu+1)z=(\mu+1)E_{12},$$
using $2=0$. Comparing $(1,1)$ entries gives $1=0$ in $R$, a contradiction. $\square$

This applies to every characteristic-$2$ field, not only $\mathbf F_2$, and includes $n\ge4$.

### Theorem 2: characteristic $4$

Let $4R=0$ but $2R\ne0$, and let $n\ge2$. Define
$$\boxed{\alpha(x)=x+2x_{11}I_n.}$$
Then $\alpha$ is $R$-linear, surjective (in fact involutive), and satisfies $\alpha(x)\circ\alpha(y)=x\circ y$ for all $x,y$. Nevertheless, $\alpha$ is **not** of the form $\lambda\sigma$ with central $\lambda$ and Jordan homomorphism $\sigma$.

**Proof.** Apply Lemma 1 to $c(x)=2x_{11}I_n$. Now $2c(x)=4x_{11}I_n=0$ and $c(c(x))=4x_{11}I_n=0$. Thus the preservation and bijectivity claims follow.

Suppose $\alpha=\lambda\sigma$, with $\mu=\lambda^{-1}$ and $\sigma=\mu\alpha$. For any $x,y$, put $z=x\circ y$. The same scaling calculation gives
$$\sigma(x)\circ\sigma(y)=\mu^2z,\qquad
\sigma(z)=\mu(z+2z_{11}I_n).$$
First take $x=E_{11}$, $y=E_{12}$. Then $z=E_{12}$ and $z_{11}=0$, so Jordanness gives $\mu E_{12}=\mu^2E_{12}$, hence $\mu=1$ by comparing $(1,2)$ entries.

Now take $x=E_{12}$, $y=E_{21}$. Then $z=E_{11}+E_{22}$ and $z_{11}=1$. Since $\mu=1$, Jordanness would give
$$z+2I_n=\alpha(z)=\sigma(z)=\sigma(x)\circ\sigma(y)=z,$$
hence $2I_n=0$, contradicting $2R\ne0$. $\square$

In particular, for every $n\ge2$, including every $n\ge4$, this gives an additive surjective nonstandard preserver on $M_n(\mathbf Z/4\mathbf Z)$. Thus the $1/2$ hypothesis cannot simply be removed from Corollary 7.21 in either characteristic $2$ or characteristic $4$.

## 4. Complete classification of surjective preservers on $M_2(\mathbf F_2)$

Write $A=M_2(\mathbf F_2)$ and $I=I_2$. The following classifies **all** surjective maps, with no additivity assumption, and then identifies the additive and standard ones.

### 4.1 Arbitrary surjective maps: the commuting graph

Because the characteristic is $2$, the zero-Jordan relation is symmetric and reflexive. Let $G$ be the simple graph on the 16 elements of $A$ with an edge between distinct $x,y$ precisely when $xy=yx$.

A surjective preserver $\alpha:A\to A$ is bijective. It maps edges to edges; injectivity on vertices makes this an injection from the finite edge set to itself, hence a surjection. Therefore $\alpha$ also reflects edges, so it is a graph automorphism. Conversely, every graph automorphism is a surjective preserver.

The graph has the following explicit form:

* Its universal vertices are exactly $0$ and $I$.
* For every noncentral $x$, its centralizer is
  $$C_A(x)=\{0,I,x,x+I\}.$$
  Indeed, a noncentral $2\times2$ matrix over a field has minimal polynomial of degree $2$, so its centralizer is its two-dimensional polynomial algebra. Over $\mathbf F_2$, that algebra has the four displayed elements.
* Hence the other 14 vertices form seven disjoint edges $\{x,x+I\}$.

It follows that
$$\operatorname{Aut}(G)\cong \mathbf S_2\times(\mathbf S_2\wr\mathbf S_7),$$
where the first factor swaps $0,I$, the wreath product permutes the seven edges and independently flips their endpoints. Therefore
$$\boxed{\#\{\text{surjective preservers on }M_2(\mathbf F_2)\}
=2\cdot2^7\cdot7!=1,290,240.}$$

### 4.2 Additive surjective maps

Additivity over $\mathbf F_2$ is the same as $\mathbf F_2$-linearity, and surjectivity on this finite set is bijectivity.

**An additive surjective map is a preserver if and only if it is an additive bijection fixing $I$.**

For necessity, surjectivity and preservation show that $\alpha(I)$ commutes with every element; thus $\alpha(I)\in\{0,I\}$. Injectivity excludes $\alpha(I)=0$. For sufficiency, central pairs are preserved because $0,I$ are fixed. If noncentral $x,y$ commute, the centralizer formula gives $y=x$ or $y=x+I$ (apart from central $y$), and in either case $\alpha(x),\alpha(y)$ commute. The inverse has the same form, so this is actually a graph automorphism.

Every linear automorphism of the four-dimensional space $A$ fixing $I$ induces an arbitrary element of $GL(A/\langle I\rangle)\cong GL_3(\mathbf F_2)$. Each of the three quotient-basis images has two lifts, differing by $I$. Hence the number is
$$\boxed{2^3\,|GL_3(\mathbf F_2)|=8\cdot168=1,344.}$$

### 4.3 The 48 standard (Jordan) maps among them

In characteristic $2$, a surjective standard-form map must have $\lambda=1$, so it is precisely a bijective additive Jordan (=Lie) homomorphism. All 48 are given explicitly as follows.

Use the basis
$$a=E_{11},\qquad b=E_{12},\qquad c=E_{21},\qquad e=I,$$
with bracket table
$$[a,b]=b,\qquad [a,c]=c,\qquad [b,c]=e,$$
and $e$ central. Choose $u,m,n,r,s,t,v\in\mathbf F_2$ subject only to
$$rv+ts=1,$$
and define
$$p=mt+nr,\qquad q=mv+ns.$$
Extend the following assignments additively:
$$\begin{aligned}
\alpha(a)&=a+ue+mb+nc,\\
\alpha(b)&=pe+rb+tc,\\
\alpha(c)&=qe+sb+vc,\\
\alpha(e)&=e.
\end{aligned}$$
These are exactly the 48 bijective Jordan homomorphisms.

**Proof.** The center is $\langle e\rangle$ and the derived Lie algebra is $D=\langle e,b,c\rangle$, so a Lie automorphism preserves both. The quotient $A/D$ is one-dimensional over $\mathbf F_2$, giving the displayed form of $\alpha(a)$; invertibility on $D/\langle e\rangle$ gives $rv+ts=1$ and the displayed forms of $\alpha(b),\alpha(c)$. Preservation of $[a,b]=b$ and $[a,c]=c$ gives respectively $p=mt+nr$ and $q=mv+ns$. Preservation of $[b,c]=e$ is then automatic because $rv+ts=1$. Conversely, these equations immediately imply all bracket relations, and the flag $0<\langle e\rangle<D<A$ shows bijectivity. There are $|GL_2(\mathbf F_2)|=6$ choices of $(r,s,t,v)$ and $2^3$ choices of $(u,m,n)$. $\square$

For example, the nonstandard map $\alpha(x)=x+x_{12}I$ has $\alpha(a)=a$ and $\alpha(b)=b+e$; it would require $u=m=n=0$ but $p=1$, contradicting $p=mt+nr=0$.

### Resulting exact counts

| Maps on $M_2(\mathbf F_2)$ | Total surjective preservers | Standard/Jordan | Nonstandard |
|---|---:|---:|---:|
| Arbitrary | 1,290,240 | 48 | 1,290,192 |
| Additive | 1,344 | 48 | 1,296 |

The separate exhaustive census of **all** additive maps, including nonsurjective ones, found $65,536$ maps and $9,088$ zero-Jordan-product preservers. No closed classification of the nonsurjective maps is claimed.

## 5. Exact checks performed

All computations use integer arithmetic only, with no randomness or floating point.

1. `python3 verify.py` (output in `verification.txt`):
   * Exhaustively checked additivity, bijectivity, involutivity, and the strong identity $\alpha(x)\circ\alpha(y)=x\circ y$ for the displayed maps on $M_2(\mathbf F_2)$, $M_3(\mathbf F_2)$, and $M_2(\mathbf Z/4\mathbf Z)$. This covered respectively $256$, $262,144$, and $65,536$ ordered pairs. The numbers of ordered zero-Jordan pairs were $88$, $7,456$, and $4,480$.
   * Checked the explicit non-Jordan witnesses for every unit central multiplier in those finite rings; nonunit multipliers were excluded by the surjectivity argument.
   * Exhaustively checked the central-$2$-torsion transpositions on those three rings.
   * Enumerated all $65,536$ additive maps on $M_2(\mathbf F_2)$, obtaining the counts above, and checked that the explicit 48-parameter family equals the exhaustive Jordan set.
2. `python3 independent_check.py` (output in `independent_verification.txt`): a separate coordinate-level implementation reproduced $9,088$, $1,344$, and $48$, and the actual sets of $1,344$ surjective additive codes and $48$ Jordan codes were identical to those from `verify.py`. A second, flat-coordinate section of the same independent script also recomputed every displayed-map and transposition check on all three finite rings, including every unit multiplier.
3. `dreadnaut < m2f2_commuting_graph_clean.nau` returned `grpsize=1290240; 8 gens`, independently confirming the graph-group order. Input and output are saved beside this report.

The code files `m2f2_surjective_additive_codes.txt` and `m2f2_jordan_codes.txt` record the exhaustive finite certificates. Each file stores one integer per line. The integer has four base-16 digits (nibbles), namely the images of $E_{11},E_{12},E_{21},E_{22}$, with matrix entries encoded row-major as bits $0,1,2,3$.

## 6. Scope and literature note

These results give nonstandard additive surjective preservers in every dimension $n\ge2$, show that the $n\ge4$ theorem fails without $1/2$ in characteristics $2$ and $4$, give a general arbitrary-map obstruction, and completely classify surjective preservers on $M_2(\mathbf F_2)$. They do not classify all preservers on $M_n(\mathbf F_2)$ for $n\ge3$, all additive maps on $M_n(\mathbf Z/4\mathbf Z)$, or the general BD-64 problem.

I do not claim that the elementary constructions are new. Characteristic-$2$ Jordan homomorphisms are known to be exceptional; for example, Example 3.9 of Li–Tsai–Wang–Wong, [*Nonsurjective zero product preservers between matrix spaces over an arbitrary field*](https://cklixx.people.wm.edu/zpp.pdf) (dated 2023), gives the nonsurjective Jordan homomorphism $A\mapsto\operatorname{trace}(A)I$. The local sources checked were `books/functional-identities-2007.txt` Section 7.3, `sources/BresarFiApp2023.txt` Section 4.9, and `sources/BresarCommutingSurvey2004.txt`. No exhaustive priority search of the commutativity-preserver literature was made.
