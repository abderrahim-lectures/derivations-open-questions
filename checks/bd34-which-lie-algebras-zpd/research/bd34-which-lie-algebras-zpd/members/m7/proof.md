# Central extensions of Witt-type Lie algebras are not zero product determined

**Status:** PROVED. The local ledger gate reports: “PROVED #2. The argument was read only by the model that wrote it,” with passing self-reading and exact-computation checks. Independent swarm review remains external to this file. All fields and characteristics are stated explicitly. No positive-characteristic claim is made for the Witt applications, and no Lean formalization was attempted.

## 1. The wedge criterion and notation

Let $F$ be a field and let $L$ be a Lie algebra over $F$, of arbitrary dimension. Recall that $L$ is zero product determined (zpd) if every bilinear map $f:L\times L\to F$ such that $[x,y]=0\Rightarrow f(x,y)=0$ has the form $f(x,y)=\Phi([x,y])$ for a linear functional $\Phi$ on $[L,L]$. Write

$$
B_L:\Lambda^2L\longrightarrow L,\qquad x\wedge y\longmapsto[x,y],
$$

and $D_L=\ker B_L=M'_L$. Let $K'_L$ be the set of decomposable wedges $x\wedge y$ with $[x,y]=0$. Lemma 2.3(a) of Brešar–Guo–Liu–Lü–Zhao, [*Zero product determined Lie algebras*](https://arxiv.org/abs/1610.07178), says

$$
L\text{ is zpd}\quad\Longleftrightarrow\quad \operatorname{span}K'_L=D_L. \tag{1}
$$

No finite-dimensionality is needed for (1).

## 2. An exact criterion for a central extension

**Theorem 1 (central-extension criterion).** Let $L$ be a Lie algebra over an arbitrary field $F$, and assume

> (D) Any two commuting elements of $L$ are linearly dependent.

Let

$$
0\longrightarrow Z\longrightarrow \widehat L\longrightarrow L\longrightarrow0
$$

be a central extension, with $Z$ of arbitrary dimension. Choose a linear section, identify $\widehat L=L\oplus Z$ as vector spaces, and write its bracket as

$$
[(x,u),(y,v)]=([x,y],\omega(x,y)),
$$

where $\omega:\Lambda^2L\to Z$ is a linear map (equivalently, an alternating bilinear cocycle). Then

$$
\operatorname{span}K'_{\widehat L}=Z\wedge\widehat L \tag{2}
$$

and

$$
M'_{\widehat L}=(Z\wedge\widehat L)\oplus
\{\eta\in D_L:\omega(\eta)=0\}. \tag{3}
$$

Consequently,

$$
\widehat L\text{ is zpd}\quad\Longleftrightarrow\quad
\omega|_{D_L}:D_L\to Z\text{ is injective}. \tag{4}
$$

More precisely, $M'_{\widehat L}/\operatorname{span}K'_{\widehat L}\cong\ker(\omega|_{D_L})$. In particular, $\widehat L$ is not zpd whenever $\dim D_L>\dim Z$; this includes the case in which $D_L$ is infinite-dimensional and $Z$ is finite-dimensional.

Here $Z\wedge\widehat L$ denotes the subspace spanned by wedges having at least one factor in $Z$.

**Proof.** Under the chosen section,

$$
\Lambda^2\widehat L=\Lambda^2L\oplus(L\wedge Z)\oplus\Lambda^2Z,
$$

and the last two summands make up $C:=Z\wedge\widehat L$.

Suppose that $\widehat x=(x,u)$ and $\widehat y=(y,v)$ commute. Then $[x,y]=0$, so hypothesis (D) says that $x,y$ are linearly dependent. If $x=0$ or $y=0$, then $\widehat x\wedge\widehat y\in C$. Otherwise $y=\lambda x$ for some $\lambda\in F$, and

$$
\begin{aligned}
(x,u)\wedge(\lambda x,v)
&=(x,u)\wedge(0,v-\lambda u)\\
&=x\wedge(v-\lambda u)+u\wedge(v-\lambda u)\in C.
\end{aligned}
$$

Thus $\operatorname{span}K'_{\widehat L}\subseteq C$. Conversely, every $z\in Z$ commutes with every $t\in\widehat L$, so $z\wedge t\in K'_{\widehat L}$. This proves (2).

The bracket map on $\Lambda^2\widehat L$ vanishes on $C$, while on $\eta\in\Lambda^2L$ it equals $(B_L(\eta),\omega(\eta))$. Therefore

$$
M'_{\widehat L}=C\oplus\ker((B_L,\omega))
=C\oplus\ker(\omega|_{D_L}),
$$

which is (3). Equation (4) now follows from (1) and (2). The dimension obstruction is just the impossibility of an injective linear map from $D_L$ to $Z$ when $\dim D_L>\dim Z$. $\square$

**Corollary 2 (positive edge case).** If $L$ satisfies (D) and $B_L$ is injective, then every central extension of $L$, with arbitrary central kernel, is zpd. This applies, for example, to the two-dimensional nonabelian Lie algebra. It also applies to a three-dimensional simple Lie algebra satisfying (D): in that case $\dim\Lambda^2L=\dim L=3$ and $B_L$ is surjective, hence injective.

## 3. The Witt kernel is infinite-dimensional

Assume now that $\operatorname{char}F=0$. Let

$$
W=\operatorname{Der}_F(F[t,t^{-1}])
=\bigoplus_{n\in\mathbb Z}Fe_n,
\qquad e_n=-t^{n+1}\frac{d}{dt}.
$$

Its bracket is

$$
[e_m,e_n]=(m-n)e_{m+n}. \tag{5}
$$

Also consider the subalgebra

$$
W^+=\operatorname{Der}_F(F[t])=\bigoplus_{n\geq-1}Fe_n.
$$

**Lemma 3.** Both $W$ and $W^+$ satisfy (D).

**Proof.** Write two elements as $x=f(t)\,d/dt$ and $y=g(t)\,d/dt$, where $f,g$ are Laurent polynomials (polynomials for $W^+$). Then

$$
[x,y]=(fg'-f'g)\frac{d}{dt}.
$$

If $x,y$ commute and $f,g$ are nonzero, the rational function $h=g/f$ satisfies $h'=0$. In characteristic zero, the kernel of the formal derivative on $F(t)$ is $F$. For completeness, if $h=p/q$ in lowest terms, then $p'q=pq'$; since $\gcd(p,q)=1$, $q\mid q'$. A nonconstant polynomial cannot divide its derivative in characteristic zero, so $q$ is constant, after which $p'=0$, so $p$ is constant. Hence $g=\lambda f$ and $y=\lambda x$. If $f=0$ or $g=0$, the pair is dependent immediately. Conversely, dependent elements always commute. $\square$

**Lemma 4.** For every integer $r\geq3$, define

$$
\eta_r=(2-r)e_0\wedge e_r+r e_1\wedge e_{r-1}. \tag{6}
$$

Then $\eta_r\in D_W$, and $\eta_r\in D_{W^+}$. The family $\{\eta_r:r\geq3\}$ is linearly independent. In particular, $D_W$ and $D_{W^+}$ are infinite-dimensional.

**Proof.** Equation (5) gives

$$
B_W(\eta_r)=(2-r)(-r)e_r+r(2-r)e_r=0.
$$

All indices occurring in (6) are nonnegative when $r\geq3$, so the same computation applies in $W^+$. The basis wedge $e_0\wedge e_r$ occurs in $\eta_r$ with the nonzero coefficient $2-r$, and occurs in no other member of the family. Thus the family is linearly independent. $\square$

## 4. Classification of finite-central-kernel extensions

**Theorem 5.** Let $F$ have characteristic zero, and let $L$ be either $W$ or $W^+$. Every central extension of $L$ whose central kernel $Z$ is finite-dimensional is not zpd. This includes the zero-dimensional kernel, namely $L$ itself. Moreover, the quotient $M'_{\widehat L}/\operatorname{span}K'_{\widehat L}$ is infinite-dimensional.

**Proof.** Lemma 3 verifies hypothesis (D), and Lemma 4 shows that $D_L$ is infinite-dimensional. Theorem 1 gives non-zpd. If $\ker(\omega|_{D_L})$ were finite-dimensional, then $D_L/\ker(\omega|_{D_L})$ would still be infinite-dimensional and would embed in the finite-dimensional space $Z$, a contradiction. Thus the quotient identified in Theorem 1 is infinite-dimensional. $\square$

Theorem 5 extends the known non-zpd assertion for the first Witt algebra to all its central extensions with finite-dimensional central kernel. The proof is independent of any computation of $H^2(L,F)$.

## 5. The Virasoro algebra and an explicit certificate

Let $\operatorname{Vir}=W\oplus Fc$ over a characteristic-zero field $F$, with $c$ central and

$$
[e_m,e_n]=(m-n)e_{m+n}
+\frac{m^3-m}{12}\delta_{m+n,0}c. \tag{7}
$$

Theorem 5 immediately gives:

**Corollary 6.** The Virasoro algebra over any field of characteristic zero is not zpd, and its zpd defect $M'_{\operatorname{Vir}}/\operatorname{span}K'_{\operatorname{Vir}}$ is infinite-dimensional.

For an entirely explicit certificate, put

$$
\eta=2e_1\wedge e_3-e_0\wedge e_4. \tag{8}
$$

By (7),

$$
2[e_1,e_3]-[e_0,e_4]=2(-2e_4)-(-4e_4)=0,
$$

and both central terms vanish because the index sums are $4$, not $0$. Hence $\eta\in M'_{\operatorname{Vir}}$. By (2),

$$
\operatorname{span}K'_{\operatorname{Vir}}=c\wedge W,
$$

so $\eta\notin\operatorname{span}K'_{\operatorname{Vir}}$.

To give the equivalent functional certificate, define an alternating bilinear form $\varphi$ on the displayed basis by

$$
\varphi(e_1,e_3)=1,\qquad \varphi(e_3,e_1)=-1,
$$

and $\varphi(u,v)=0$ for every other ordered pair of basis elements $u,v$ from $\{e_m:m\in\mathbb Z\}\cup\{c\}$. Then $\varphi$ vanishes on $c\wedge W$, hence on every commuting pair by (2), but

$$
\varphi(\eta)=2\neq0.
$$

Thus $\varphi$ vanishes on all commuting pairs while failing the necessary relation (2.1) of the cited paper for the zero-bracket relation (8). Equivalently, $\varphi$ is not $\Phi\circ[\,\cdot\,,\,\cdot\,]$ for any linear functional $\Phi$. This is the requested exact non-zpd certificate. More generally, every $\eta_r$ from (6) lies in $M'_{\operatorname{Vir}}$, because both index sums in (6) equal $r\geq3$, so its Virasoro central term is zero.

## 6. Verification, sources, and exact remaining wall

The deterministic exact-arithmetic script `verify.py` in this directory checks the bracket and central terms of the Virasoro certificate, the value $\varphi(\eta)=2$, the symbolic identity proving $B_W(\eta_r)=0$, and the unique-coordinate independence argument on an initial segment. It uses only integer/rational arithmetic and SymPy symbolic simplification, with no floating-point or randomized computation. The hand proofs above cover the infinite assertions; the finite script runs are checks, not substitutes for those proofs.

The source paper proves the wedge criterion (1), Theorem 4.2 for algebras satisfying (D), and Corollary 4.5 for the first Witt algebra and its infinite-dimensional subalgebras. It does not state Theorem 1 or the Virasoro conclusion above. A zbMATH Open search on 2027-01-01 for `"zero product determined" Virasoro` returned no documents, while the broader search `"zero product determined" Lie` returned 27 records, including the source paper (Zbl 1473.17017, [zbMATH record](https://zbmath.org/7073691)). This search is evidence about detected prior art, not a proof that none exists.

The remaining cases are exactly visible in Theorem 1. In positive characteristic, Lemma 3 and the displayed independent family cannot be used without modification: the derivative kernel on $F(t)$ is larger and integer coefficients in (5)–(6) can vanish. For an infinite-dimensional central kernel $Z$, finite dimension cannot rule out injectivity of $\omega|_{D_L}$; one must analyze that linear map itself. No assertion is made here for those cases.
