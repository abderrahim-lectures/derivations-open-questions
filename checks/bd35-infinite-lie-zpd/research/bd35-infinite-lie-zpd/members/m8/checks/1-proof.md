# Derived rank at most two forces zero product determined Lie algebras

**Status: PROVED.** Ledger gate: `PROVED #2`; self-reading and exact-computation checks pass. An independent-model check was not run inside this member task; the swarm reviewer remains independent. The main zpd theorem is new relative to the settled BD-34 report. The proof is self-contained: Appendix A proves the required bivector theorem over every field. The argument is a degree-two specialization and simplification of the general exterior-degree induction in Julien Menet, *Plücker Obstructions and a Codimension-2 Grassmannian Theorem for Quasiderivations of k-Lie Algebras* (2026), [DOI:10.5281/zenodo.25411256](https://doi.org/10.5281/zenodo.25411256). No numerical or probabilistic assertion is used in the proof.

Throughout, $F$ is an arbitrary field, of arbitrary characteristic and cardinality, and vector spaces and Lie algebras may have arbitrary dimension.

## 1. Results

For a subspace $H\subseteq\Lambda^2V$, write
$$D(H)=\{u\wedge v\in H:u,v\in V\},\qquad H_{\mathrm{dec}}=\operatorname{span}_F D(H).$$
Zero is included in $D(H)$.

**Theorem A (codimension-two bivector theorem).** For every $F$-vector space $V$ and every subspace $H\subseteq\Lambda^2V$ satisfying
$$\dim_F(\Lambda^2V/H)\leq2,$$
we have $H=H_{\mathrm{dec}}$.

**Theorem B (zpd at derived rank at most two).** Every Lie algebra $L$ over every field $F$ with
$$\dim_F[L,L]\leq2$$
is zero product determined. There is no restriction on $\dim_F L$, on $\dim_F(L/Z(L))$, on nilpotency, or on the characteristic of $F$.

In particular, every two-step nilpotent Lie algebra with derived dimension at most two is zpd, including infinite-dimensional examples with infinite-dimensional center and with $\dim(L/Z(L))$ infinite.

The bound two is sharp. Section 4 recalls a seven-dimensional two-step nilpotent algebra with derived dimension three and gives its non-zpd certificate. Extending it by an arbitrary abelian direct summand gives non-zpd two-step nilpotent algebras of derived dimension three in every dimension at least seven, including infinite dimensions.

## 2. The zpd deduction

Let
$$M'_L=\ker\!\left(\Lambda^2L\longrightarrow[L,L],\quad x\wedge y\longmapsto[x,y]\right)$$
and let $K'_L=\{x\wedge y:[x,y]=0\}$. The wedge criterion of Brešar–Guo–Liu–Lü–Zhao, Lemmas 2.2–2.3, [arXiv:1610.07178](https://arxiv.org/abs/1610.07178), says that $L$ is zpd if and only if $\operatorname{span}K'_L=M'_L$.

The bracket map $\Lambda^2L\to[L,L]$ is surjective by definition of $[L,L]$. Hence
$$\dim(\Lambda^2L/M'_L)=\dim[L,L]\leq2.$$
Theorem A with $V=L$ and $H=M'_L$ gives $M'_L=(M'_L)_{\mathrm{dec}}$. A decomposable element of $M'_L$ is precisely $x\wedge y$ with $[x,y]=0$, so $(M'_L)_{\mathrm{dec}}=\operatorname{span}K'_L$. This proves Theorem B. $\square$

The central reduction used in BD-34 is therefore no longer needed for this sufficient condition, although it is compatible with it: on a complement $V$ to $Z(L)$, the reduced bracket kernel also has codimension at most two.

## 3. Sharpness in finite and infinite dimensions

Let $N$ have basis $e_1,e_2,e_3,e_4,z_1,z_2,z_3$, with all $z_i$ central and otherwise nonzero brackets only
$$[e_2,e_4]=z_1,\qquad[e_3,e_4]=z_2,\qquad[e_1,e_4]=[e_2,e_3]=z_3.$$
All brackets are central, so the Jacobi identity is automatic and $N$ is two-step nilpotent. Its derived algebra is $\langle z_1,z_2,z_3\rangle$, of dimension three.

For $u=\sum_{i=1}^4u_ie_i$ and $v=\sum_{i=1}^4v_ie_i$, put $a_{ij}=u_iv_j-u_jv_i$. Then
$$[u,v]=a_{24}z_1+a_{34}z_2+(a_{14}+a_{23})z_3.$$
Define an alternating bilinear form on $N$, ignoring the central coordinates, by
$$\varphi(u,v)=a_{14}.$$
If $[u,v]=0$, then $a_{24}=a_{34}=0$ and $a_{23}=-a_{14}$. The universal Plücker identity for a decomposable bivector,
$$0=a_{12}a_{34}-a_{13}a_{24}+a_{14}a_{23},$$
therefore becomes $0=-a_{14}^2$. Since $F$ is a field, $a_{14}=0$. Thus $\varphi$ vanishes on every commuting pair. Nevertheless
$$\omega=e_1\wedge e_4-e_2\wedge e_3\in M'_N,\qquad\varphi(\omega)=1,$$
because the two brackets are $z_3$ and $z_3$. Hence $\omega\in M'_N\setminus\operatorname{span}K'_N$, and $N$ is non-zpd over every field.

For any abelian Lie algebra $A$, the same formula extends $\varphi$ by zero to $N\oplus A$. A commuting pair in $N\oplus A$ has commuting $N$-components, so the extension still vanishes on every commuting pair, while $\varphi(\omega)=1$. Also $[N\oplus A,N\oplus A]=[N,N]$ has dimension three. This proves the sharpness assertion in Section 1.

## Appendix A. Proof of Theorem A

### A.1 Finite support and the base cases

First suppose the theorem holds whenever $\dim V<\infty$. For arbitrary $V$ and $\omega\in H$, choose a finite-dimensional $V_0\subseteq V$ with $\omega\in\Lambda^2V_0$. Put $H_0=H\cap\Lambda^2V_0$. The map
$$\Lambda^2V_0/H_0\longrightarrow\Lambda^2V/H$$
is injective, so its dimension is at most two. Thus $\omega\in(H_0)_{\mathrm{dec}}\subseteq H_{\mathrm{dec}}$. It suffices to prove the finite-dimensional statement.

If $\dim V\leq3$, every bivector is decomposable. This is immediate in dimension at most two; in dimension three it follows, for example, from
$$a e_1\wedge e_2+b e_1\wedge e_3+c e_2\wedge e_3
=\left(e_1-\frac cae_3\right)\wedge(ae_2+be_3)$$
when $a\ne0$, while the case $a=0$ is immediate. We therefore need the four-dimensional base case and an induction from $n-1$ to $n$ for $n\ge5$.

### A.2 The four-dimensional base case

Let $\dim V=4$, with basis $e_1,\ldots,e_4$, and write $\omega=\sum_{i<j}p_{ij}e_i\wedge e_j$. Define
$$q(\omega)=p_{12}p_{34}-p_{13}p_{24}+p_{14}p_{23}.$$
Direct expansion gives $q(u\wedge v)=0$. Conversely, $q(\omega)=0$ implies that $\omega$ is decomposable. Indeed, after permuting the basis we may suppose $p_{12}\ne0$, and the universal identity
$$p_{12}\omega=(p_{12}e_1-p_{23}e_3-p_{24}e_4)\wedge
(p_{12}e_2+p_{13}e_3+p_{14}e_4)+q(\omega)e_3\wedge e_4$$
then exhibits $\omega$ as a decomposable bivector.

Let $b(x,y)=q(x+y)-q(x)-q(y)$. In the ordered basis
$$e_{12},e_{34},e_{13},-e_{24},e_{14},e_{23},$$
$q$ is $x_1y_1+x_2y_2+x_3y_3$. Thus $(E,q):=(\Lambda^2V,q)$ is split hyperbolic of dimension six, and $b$ is nondegenerate in every characteristic. We use two elementary quadratic-space observations.

**Q1.** If a subspace $H$ contains a hyperbolic plane $\Pi=\langle u,v\rangle$, where $q(u)=q(v)=0$ and $b(u,v)=1$, then $H$ is spanned by its $q$-isotropic vectors. Indeed, nondegeneracy on $\Pi$ gives $H=\Pi\oplus(H\cap\Pi^\perp)$. For $w\in H\cap\Pi^\perp$, the vector $w'=-q(w)u+v+w$ is isotropic, and $w=w'+q(w)u-v$.

**Q2.** Every $H\subseteq E$ of codimension at most two contains a hyperbolic plane. To see this, we first note that every subspace $J$ of codimension at most one in a split hyperbolic four-space contains a hyperbolic plane. This is clear for $J$ equal to the whole space. For a hyperplane $J$, intersect it with a totally singular two-space to obtain a nonzero isotropic $u\in J$. If $b(u,J)\ne0$, choose $y\in J$ with $b(u,y)=1$ and put $v=y-q(y)u$. If $b(u,J)=0$, then $J=u^\perp$; the quotient $u^\perp/Fu$ is a hyperbolic plane, and its two isotropic lines lift, after subtracting multiples of $u$, to a hyperbolic plane in $J$.

Now let $H\subseteq E$ have codimension one or two (codimension zero is trivial). A totally singular three-space $T$ satisfies $H\cap T\ne0$ by dimension counting. Choose nonzero $u\in H\cap T$. If $b(u,H)\ne0$, the same construction $v=y-q(y)u$ gives a hyperbolic plane in $H$. If $b(u,H)=0$, then $H\subseteq u^\perp$. If $H$ is a hyperplane, $H=u^\perp$; if it has codimension two, $H/Fu$ is a hyperplane in the split hyperbolic four-space $u^\perp/Fu$. The preceding paragraph supplies a hyperbolic plane in $H/Fu$ (or directly in $u^\perp/Fu$), and subtracting suitable multiples of $u$ from its lifts makes both lifts isotropic without changing their polar pairing. This proves Q2.

By Q2 and Q1, $H$ is spanned by its $q$-isotropic vectors, which are exactly its decomposable bivectors. This completes the four-dimensional case.

### A.3 The dual obstruction space for the induction

Assume the theorem in dimension $n-1$, let $\dim V=n\ge5$, and suppose for contradiction that $H_{\mathrm{dec}}\ne H$. Identify $(\Lambda^2V)^*$ with $\Lambda^2(V^*)$ by the determinant pairing. Let $H^\circ\subseteq\Lambda^2(V^*)$ be the annihilator of $H$, of dimension $r\le2$. Choose $\varphi\in\Lambda^2(V^*)$ vanishing on $H_{\mathrm{dec}}$ but not on $H$. Then $\varphi\notin H^\circ$, so we may choose a three-dimensional subspace
$$L\subseteq\Lambda^2(V^*),\qquad H^\circ\oplus F\varphi\subseteq L.$$
For $e\in V\setminus0$, put $e^\circ=\{\theta\in V^*:\theta(e)=0\}$. For $\lambda\in V^*\setminus0$, define
$$L_\lambda=L\cap(\lambda\wedge V^*).$$

We prove two incidence statements.

**(I)** $L\cap\Lambda^2(e^\circ)\ne0$ for every $e\ne0$. Every element of the star $e\wedge V$ is decomposable, so $H\cap(e\wedge V)\subseteq H_{\mathrm{dec}}$. Thus $\varphi$ vanishes on $H\cap(e\wedge V)$. Since $H$ is the intersection of the kernels of the elements of $H^\circ$, it follows that $\varphi|_{e\wedge V}$ lies in the span of $H^\circ|_{e\wedge V}$. Consequently, the image of $L$ under restriction to $e\wedge V$ has dimension at most
$$r+(2-r)=2.$$
Its kernel is nonzero, and that kernel is exactly $L\cap\Lambda^2(e^\circ)$.

**(II)** $L_\lambda\ne0$ for every $\lambda\ne0$. Let $W=\ker\lambda$. Since $H\cap\Lambda^2W$ has codimension at most two in $\Lambda^2W$, the induction hypothesis gives
$$H\cap\Lambda^2W\subseteq H_{\mathrm{dec}}.$$
As in (I), the image of $L$ under restriction to $\Lambda^2W$ has dimension at most two. Its nonzero kernel is $L_\lambda$, because a two-form restricts to zero on $W$ precisely when it is divisible by $\lambda$.

### A.4 Every covector fibre $L_\lambda$ is a line

Fix $\lambda\ne0$. We already know $\dim L_\lambda\ge1$. If $\dim L_\lambda=3$, choose $e$ with $\lambda(e)=1$; contraction by $e$ is injective on $\lambda\wedge V^*$, contradicting (I).

Suppose $\dim L_\lambda=2$. Choose $e_0$ with $\lambda(e_0)=1$ and put $C_0=e_0^\circ$. We can write a basis of $L$ as
$$\alpha_1=\lambda\wedge\beta_1,\qquad
\alpha_2=\lambda\wedge\beta_2,\qquad
\alpha_3=\lambda\wedge\beta_3+\gamma,$$
where $\beta_1,\beta_2,\beta_3\in C_0$, the vectors $\beta_1,\beta_2$ are independent, and $0\ne\gamma\in\Lambda^2C_0$.

For every $u\in\ker\lambda$, (I) applied to $e_0+u$ says that the three contractions $\iota_{e_0+u}(\alpha_i)$ are dependent. Explicitly,
$$\iota_{e_0+u}(\alpha_i)=\beta_i-\lambda\,\beta_i(u)\quad(i=1,2),$$
$$\iota_{e_0+u}(\alpha_3)=\beta_3+\iota_u\gamma-\lambda\,\beta_3(u).$$
The first two vectors are independent. Hence
$$\beta_3+\iota_u\gamma\in S:=\operatorname{span}(\beta_1,\beta_2)$$
for every $u$. Taking $u=0$ gives $\beta_3\in S$, and therefore $\iota_u\gamma\in S$ for all $u\in\ker\lambda$.

For a nonzero alternating two-form $\gamma$, the full contraction map has rank at least two. Here $e_0$ is in the radical of $\gamma$, and projecting $V$ onto $\ker\lambda$ along $Fe_0$ does not change contractions; hence the contraction image on $\ker\lambda$ still has rank at least two. Thus $\{\iota_u\gamma:u\in\ker\lambda\}=S$ is two-dimensional. The contraction image is the support of a two-form: extending a basis of $S$ shows that all basis wedges occurring in $\gamma$ lie in $S$, so $\gamma\in\Lambda^2S$. Consequently
$$L=\Lambda^2(F\lambda\oplus S),$$
where $F\lambda\oplus S$ has dimension three. Choose $\theta\in V^*\setminus(F\lambda\oplus S)$, which exists because $n\ge5$. Every nonzero $\alpha\in L$ then has $\theta\wedge\alpha\ne0$, so $L_\theta=0$, contrary to (II). This proves
$$\boxed{\dim L_\lambda=1\quad\text{for every }\lambda\ne0.}$$

### A.5 Every point fibre $L\cap\Lambda^2(e^\circ)$ is a line

Fix $e\ne0$, choose $\lambda$ with $\lambda(e)=1$, and put $C=e^\circ$. Suppose $J:=L\cap\Lambda^2C$ has dimension greater than one. If $\dim J=3$, then $L\subseteq\Lambda^2C$ and $\lambda\wedge\alpha\ne0$ for every nonzero $\alpha\in L$, contrary to (II).

So suppose $\dim J=2$, with basis $\gamma_1,\gamma_2$, and complete to a basis of $L$ by
$$\alpha=\lambda\wedge\beta+\gamma_3,\qquad\beta\in C,\quad\gamma_3\in\Lambda^2C.$$
For each $\theta\in C$, apply (II) to the covector $\lambda+\theta$. A relation
$$(\lambda+\theta)\wedge(c_1\gamma_1+c_2\gamma_2+c_3\alpha)=0$$
must have $c_3\ne0$: otherwise the $\lambda$-component forces $c_1\gamma_1+c_2\gamma_2=0$. Normalize $c_3=1$. Comparing components in $\Lambda^3C$ and $\lambda\wedge\Lambda^2C$ gives
$$c_1\gamma_1+c_2\gamma_2+\gamma_3=\theta\wedge\beta.$$
Thus $\theta\wedge\beta\in\gamma_3+\operatorname{span}(\gamma_1,\gamma_2)$ for every $\theta\in C$. At $\theta=0$ we obtain $\gamma_3\in\operatorname{span}(\gamma_1,\gamma_2)$; after changing the third basis vector we may take $\gamma_3=0$. Hence
$$\theta\wedge\beta\in S_\gamma:=\operatorname{span}(\gamma_1,\gamma_2)\qquad(\theta\in C).$$
We cannot have $\beta=0$, since then the third basis vector would be zero. But $\theta\wedge\beta=0$ exactly for $\theta\in F\beta$, so the image of $\theta\mapsto\theta\wedge\beta$ has dimension $\dim C-1=n-2$. It lies in the two-dimensional space $S_\gamma$, forcing $n\le4$, a contradiction. Together with (I), this proves
$$\boxed{\dim(L\cap\Lambda^2(e^\circ))=1\quad\text{for every }e\ne0.}$$

### A.6 The final covering contradiction

Fix $\lambda_1\ne0$ and $e_1$ with $\lambda_1(e_1)=1$, and put $C_1=e_1^\circ$. By Sections A.4 and A.5, choose a basis of $L$ of the form
$$\alpha_1=\lambda_1\wedge\beta_1,\qquad
\alpha_2=\lambda_1\wedge\beta_2+\gamma_2,\qquad
\alpha_3=\gamma,$$
where $\beta_1,\beta_2\in C_1$, $\gamma_2,\gamma\in\Lambda^2C_1$, and $\gamma$ spans $L\cap\Lambda^2C_1$. The one-dimensionality of that intersection implies that $\beta_1,\beta_2$ are independent: otherwise a nontrivial combination of $\alpha_1,\alpha_2$ would lie in $L\cap\Lambda^2C_1=F\gamma$, contradicting basis independence. Let $B=\operatorname{span}(\beta_1,\beta_2)$, a two-dimensional subspace of $C_1$.

For $\theta\in C_1\setminus0$, (II) supplies a nonzero coefficient triple with
$$0=\theta\wedge(c_1\alpha_1+c_2\alpha_2+c_3\gamma)
=-\lambda_1\wedge\theta\wedge(c_1\beta_1+c_2\beta_2)
+\theta\wedge(c_2\gamma_2+c_3\gamma).$$
If $(c_1,c_2)\ne(0,0)$, independence gives $c_1\beta_1+c_2\beta_2\ne0$, and the $\lambda_1$-component shows $\theta\wedge(c_1\beta_1+c_2\beta_2)=0$; hence $\theta\in B$. If $(c_1,c_2)=(0,0)$, then $\theta\wedge\gamma=0$. Therefore
$$C_1=\operatorname{Ann}_{C_1}(\gamma)\cup B.$$
A nonzero two-form $\gamma$ has at most two linearly independent covectors in its wedge-annihilator, so $\dim\operatorname{Ann}_{C_1}(\gamma)\le2$. Also $\dim B=2$, whereas $\dim C_1=n-1\ge4$. Both subspaces are proper. No vector space over any field is the union of two proper subspaces: if $x$ lies only in the first and $y$ only in the second, then $x+y$ lies in neither. This contradiction completes the induction and hence Theorem A. $\square$

## 5. Source, novelty, and exact remaining wall

The general-$k$ version of Theorem A is Theorem 2 of Menet's preprint cited at the beginning. Appendix A is a self-contained degree-two proof; in particular, the two fibre calculations replace the higher-degree finite-field counting and Gauss–Bézout arguments. The zpd formulation and the arbitrary-dimension consequence in Theorem B are the BD-35 contribution here. This is not a claim that the underlying Grassmannian result was first discovered in this work.

Theorem B closes the derived-rank-two wall left by BD-34. It does not classify derived rank three: the certificate in Section 3 shows that zpd cannot be automatic there. Deciding which individual derived-rank-three Lie algebras are zpd remains open.

## 6. Reproduction and checks

Run from this directory:
```sh
python3 verify.py
```
The script uses exact integer and finite-field arithmetic only. It verifies the Plücker identities used in Appendix A and Section 3, the split-hyperbolic Gram determinant, the bracket and nonzero value of the sharpness certificate, and exhaustively checks the certificate on every ordered pair of noncentral vectors over $\mathbb F_2,\mathbb F_3,\mathbb F_5$. The proof itself does not depend on these computations.
