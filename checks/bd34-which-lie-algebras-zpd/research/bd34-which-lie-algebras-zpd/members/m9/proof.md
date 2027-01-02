# Non-zpd generalized Witt algebras and higher-rank Witt subalgebras

## Status

PROVED, with the scope stated below. The main theorem and its certificate are self-contained. A corollary about arbitrary infinite-dimensional subalgebras uses Theorem 4.2 of Brešar–Guo–Liu–Lü–Zhao (2019). The zpd status of the full higher-rank Laurent Witt algebra is not decided here.

## 1. Ordered-group Witt algebras

Let $F$ be a field of characteristic zero. Let $\Gamma$ be a nonzero additive subgroup of $(F,+)$ equipped with a total order $\leq$ compatible with addition:
$$r\leq s\Longrightarrow r+t\leq s+t\qquad(r,s,t\in\Gamma).$$
For example, $\Gamma$ can be any nonzero subgroup of $(\mathbb R,+)$, with $F=\mathbb R$ or $F=\mathbb C$, and its usual order.

Define the $F$-vector space
$$W_\Gamma=\bigoplus_{r\in\Gamma}Fe_r,\qquad [e_r,e_s]=(s-r)e_{r+s}.$$
This is a Lie algebra. Indeed, on the group algebra $F[\Gamma]$, let $D$ be the derivation $D(t^r)=rt^r$ and identify $e_r$ with $t^rD$. The commutator of derivations gives the displayed bracket and hence the Jacobi identity.

The ordinary Witt algebra is $W_{\mathbb Z}$ (up to its usual basis normalization). Taking $\Gamma=\mathbb Z+\sqrt2\,\mathbb Z\subset\mathbb R$ gives a nonstandard, dense-index example.

### Lemma 1 (commuting elements are dependent)

Every two commuting elements of $W_\Gamma$ are linearly dependent over $F$.

**Proof.** Suppose, on the contrary, that $x$ and $y$ are linearly independent and $[x,y]=0$. In particular, both are nonzero. Write them with finite supports as
$$x=\sum_{p\in\Gamma}a_pe_p,\qquad y=\sum_{q\in\Gamma}b_qe_q.$$
Let $r=\min\operatorname{supp}(x)$ and $s=\min\operatorname{supp}(y)$. The smallest weight occurring in $[x,y]$ is $r+s$, and only the pair $(r,s)$ contributes to that weight. Its coefficient is $a_rb_s(s-r)$. Since $a_rb_s\ne0$ and $\operatorname{char}F=0$, vanishing of the bracket forces $r=s$.

Put $\lambda=a_r/b_r$ and $z=x-\lambda y$. Then $z\ne0$, for otherwise $x=\lambda y$. Also $[z,y]=0$. The coefficient of $e_r$ in $z$ is zero, so $\min\operatorname{supp}(z)>r$, whereas $\min\operatorname{supp}(y)=r$. Applying the preceding lowest-weight argument to $z$ and $y$ now gives a nonzero lowest coefficient in $[z,y]$, a contradiction. $\square$

## 2. Main theorem and an exact non-zpd certificate

### Theorem 2

For every $F$ and $\Gamma$ as above, $W_\Gamma$ is not zero product determined.

**Proof.** Define an alternating bilinear form $\phi:W_\Gamma\times W_\Gamma\to F$ on the basis by
$$\phi(e_r,e_s)=\begin{cases}
r^3,&r+s=0,\\
0,&r+s\ne0.
\end{cases}$$
The definition is alternating: if $r+s=0$, then $\phi(e_s,e_r)=s^3=-r^3$, and $\phi(e_r,e_r)=0$ also holds when $2r=0$. By Lemma 1, any commuting pair is dependent, so alternatingness gives $\phi(x,y)=0$ whenever $[x,y]=0$.

We also use $\phi$ for the induced linear functional on $\Lambda^2W_\Gamma$. Choose $r\in\Gamma\setminus\{0\}$ and consider
$$\omega_r=2(e_r\wedge e_{-r})-e_{2r}\wedge e_{-2r}.$$
Under the bracket map $\beta:\Lambda^2W_\Gamma\to W_\Gamma$,
$$\beta(\omega_r)=2(-2r)e_0-(-4r)e_0=0,$$
so $\omega_r\in M'_{W_\Gamma}$. On the other hand,
$$\phi(\omega_r)=2r^3-(2r)^3=-6r^3\ne0.$$
Thus $\phi$ vanishes on every decomposable commuting wedge but not on $\omega_r$. Consequently $\omega_r\notin\operatorname{span}K'_{W_\Gamma}$, while $\omega_r\in M'_{W_\Gamma}$. Lemma 2.2 of the cited paper therefore proves that $W_\Gamma$ is not zpd. $\square$

Equivalently, if $\phi$ were $\Phi\circ[\,\cdot\,,\cdot\,]$, then evaluating at $(e_r,e_{-r})$ would give $r^3=-2r\Phi(e_0)$ for every $r$. Comparing $r$ and $2r$ gives a contradiction. The wedge certificate above avoids relying on that equivalent formulation.

### Corollary 3

Every infinite-dimensional Lie subalgebra $S\leq W_\Gamma$ is non-zpd.

**Proof.** The property that every two commuting elements are linearly dependent passes to $S$. If $S$ were zpd, Theorem 4.2 of Brešar–Guo–Liu–Lü–Zhao would imply $\dim S\leq3$, contrary to the hypothesis. $\square$

Theorem 2 itself does not need Theorem 4.2.

## 3. Non-zpd subalgebras of higher-rank Laurent Witt algebras

Let $F=\mathbb R$ or $\mathbb C$, and let
$$\mathcal W_n=\operatorname{Der}F[t_1^{\pm1},\ldots,t_n^{\pm1}].$$
Choose $\alpha_1,\ldots,\alpha_n\in\mathbb R$ that are linearly independent over $\mathbb Z$ (equivalently, over $\mathbb Q$). Define the Euler-type derivation
$$D_\alpha=\sum_{i=1}^n\alpha_i t_i\partial_i,$$
and for $a=(a_1,\ldots,a_n)\in\mathbb Z^n$ put
$$r_a=\sum_{i=1}^n\alpha_i a_i\in\mathbb R,\qquad t^a=\prod_i t_i^{a_i},\qquad u_a=t^aD_\alpha.$$
The $\mathbb Z$-independence assumption makes $a\mapsto r_a$ injective, and the $u_a$ are linearly independent. A direct derivation calculation gives
$$[u_a,u_b]=(r_b-r_a)u_{a+b}.$$
Hence
$$S_\alpha=\operatorname{span}_F\{u_a:a\in\mathbb Z^n\}$$
is a Lie subalgebra of $\mathcal W_n$, isomorphic to $W_\Gamma$ for the ordered group $\Gamma=\bigoplus_i\mathbb Z\alpha_i\subset\mathbb R$.

### Corollary 4

$S_\alpha$ is non-zpd. More generally, so is every infinite-dimensional subalgebra of $S_\alpha$. In particular, inside $\mathcal W_2$ over $\mathbb R$ or $\mathbb C$,
$$S_{(1,\sqrt2)}=\operatorname{span}_F\{t_1^{a_1}t_2^{a_2}(t_1\partial_1+\sqrt2\,t_2\partial_2):a_1,a_2\in\mathbb Z\}$$
is a dense-index generalized Witt algebra and is non-zpd.

An explicit certificate in $S_\alpha$ is obtained by choosing $a\ne0$ and setting
$$\omega_a=2(u_a\wedge u_{-a})-u_{2a}\wedge u_{-2a},\qquad \phi(\omega_a)=-6r_a^3\ne0,$$
where $\phi(u_a,u_b)$ is $(r_a)^3$ if $a+b=0$ and is zero otherwise.

This provides non-zpd subalgebras of $\mathcal W_n$ for every $n\geq2$, even though the ambient algebra has independent commuting derivations, such as $t_1\partial_1$ and $t_2\partial_2$.

## 4. Scope and the remaining wall

The result decides ordered-group generalized Witt algebras and the embedded subalgebras above; it does **not** decide the full higher-rank Laurent Witt algebra $\mathcal W_n$ for $n\geq2$, the polynomial Witt algebra, or the other Cartan types $S,H,K$. Non-zpd of a subalgebra does not in general imply non-zpd of an ambient algebra.

For the full $\mathcal W_n$, the natural basis $e_{a,i}=t^a t_i\partial_i$ satisfies
$$[e_{a,i},e_{b,j}]=b_i e_{a+b,j}-a_j e_{a+b,i}.$$
The torus $D_i=e_{0,i}$ forces candidate coboundary values on nonzero weight spaces. The unresolved step is to prove (or refute) that all fixed-total-weight bracket-kernel relations are generated by graded components of globally commuting pairs. Single-weight calculations alone are insufficient: a sum of brackets can vanish through cancellation between different weight decompositions without any summand coming from a commuting pair. No claim about that step is made here.

## Source and prior-art check

The zpd criterion and Theorem 4.2 are from [Brešar–Guo–Liu–Lü–Zhao, *Zero product determined Lie algebras*](https://arxiv.org/abs/1610.07178), Lemmas 2.1–2.3 and Theorem 4.2; the supplied project text `sources/BresarGuoLiuLuZhao2019ZPDLie.txt` was used. The book's Section 3.1 states that the general classification is open. Web searches for the exact phrases `"generalized Witt algebra" "zero product determined"` and `"higher rank Witt algebra" "zero product determined"` did not locate a prior statement of Theorem 2 or Corollary 4. This search absence is not a proof of novelty.

## Reproduction

Run `python3 verify_generalized_witt.py`. The script uses exact integer and symbolic $\sqrt2$ arithmetic. It checks the certificate, exhaustively checks Jacobi on a stated finite set of integer modes, checks the finite-support commuting lemma on a stated finite set, and verifies the general two-variable derivation identity symbolically. The general infinite-dimensional assertions are proved above, not inferred from those finite checks.
