# Audit of Tang’s $W(2,2)$ claims for BD-75

**Direction.** This is a supplementary audit of Section 3 of Xiaomin Tang’s [2-local derivations on the $W$-algebra $W(2,2)$](https://arxiv.org/abs/2003.05627), not an audit of the thin-algebra material in Section 4.

## Results and evidence status

The following are **proved below**, over every field $F$ of characteristic zero; algebraic closure is not needed.

1. For the Witt algebra $W$ with $[L_m,L_n]=(m-n)L_{m+n}$, every derivation is inner.
2. Every $W$-module endomorphism of its adjoint module is scalar.
3. For Tang’s algebra $\mathcal G=W(2,2)$,
   $$\operatorname{Der}(\mathcal G)=\operatorname{Inn}(\mathcal G)\oplus F D_0,\qquad D_0(L_m)=0,\quad D_0(I_m)=I_m.$$
4. Every 2-local derivation of $\mathcal G$ is a derivation. Thus Tang’s Lemma 2.1 and Theorem 3.1 **stand in characteristic zero**. Several printed formulas and the support arguments need correction or completion, as detailed below.
5. The derivation decomposition is **not valid in every characteristic**. In characteristic $2$, $T(L_m)=0$, $T(I_m)=L_m$ is an additional outer derivation. No full positive-characteristic classification is claimed here.

The **computed** evidence is in `check_w22.py` and `check_w22_output.json`: deterministic exact checks over $\mathbb Q$ and $\mathbb F_p$ for $p=2,3,5,7$. These are finite identity checks, not proofs of the infinite-dimensional statements.

The **cited** external cross-check is [Buzaglo–Vishwa, *Central extensions, derivations, and automorphisms of semi-direct sums of the Witt algebra with its intermediate series modules*](https://arxiv.org/abs/2407.14809), especially Theorem 2.10. Their adjoint tensor-density module is $I(0,-1)$; with their reversed bracket convention, $L_m\mapsto-\mathcal L_m$ and $I_m\mapsto\mathcal I_m$ gives the isomorphism to their $\mathcal W(0,-1)$. Their stated outer-derivation dimension for that case is one, consistent with item 3. The proofs here do not rely on that citation.

## 1. Notation and the semidirect-product structure

Let $W=\bigoplus_{m\in\mathbb Z}FL_m$ and $V=\bigoplus_{m\in\mathbb Z}FI_m$, with finite-support elements, and let $\mathcal G=W\oplus V$ have brackets
$$[L_m,L_n]=(m-n)L_{m+n},\qquad [L_m,I_n]=(m-n)I_{m+n},\qquad [I_m,I_n]=0.$$
Then $V$ is an abelian ideal and $\mathcal G=W\ltimes V$. The linear isomorphism $\iota:W\to V$, $\iota(L_m)=I_m$, identifies $V$ with the adjoint $W$-module:
$$[w,\iota(x)]=\iota([w,x]).$$
The map $D_0(L_m)=0$, $D_0(I_m)=I_m$ is a derivation in every characteristic: the $LL$ identity is trivial, the $LI$ identity is
$$(l-m)I_{l+m}=[L_l,I_m],$$
and the $II$ identity is trivial.

We repeatedly use that $W$ is centerless in characteristic zero. Indeed, if $z=\sum_k z_kL_k$ is central, then $[L_0,z]=-\sum_k kz_kL_k=0$ kills all $z_k$ with $k\ne0$, and $[L_1,z_0L_0]=z_0L_1$ then gives $z_0=0$. Faithfulness of the adjoint action on $V$ follows through $\iota$.

## 2. Two Witt-algebra lemmas

### Lemma 2.1: $\operatorname{Der}(W)=\operatorname{Inn}(W)$ in characteristic zero

Let $\delta$ be a derivation. Write
$$\delta(L_0)=\sum_k b_kL_k,\qquad \delta(L_n)=\sum_s d_{n,s}L_s,$$
where both families have finite support for each fixed $n$. Applying $\delta$ to $[L_0,L_n]=-nL_n$ and taking the coefficient of $L_s$ gives
$$(s-n)d_{n,s}=b_{s-n}(s-2n). \tag{2.1}$$
At $n=s=1$, this says $0=-b_0$, so $b_0=0$. Define the finite-support element
$$a=\sum_{k\ne0}\frac{b_k}{k}L_k.$$
Since $\operatorname{ad}(a)(L_0)=\sum_k ka_kL_k=\delta(L_0)$, the derivation $\delta'=\delta-\operatorname{ad}(a)$ satisfies $\delta'(L_0)=0$. Equation (2.1), now with $b_k=0$, becomes $(s-n)d'_{n,s}=0$. In characteristic zero, $d'_{n,s}=0$ whenever $s\ne n$. Hence
$$\delta'(L_n)=c_nL_n.$$
Applying $\delta'$ to $[L_m,L_n]$ gives, for $m\ne n$,
$$c_{m+n}=c_m+c_n. \tag{2.2}$$
Put $c=c_1$. Since $c_0=0$, the pairs $(1,-1)$ and $(2,-1)$ in (2.2) give $c_{-1}=-c$ and $c_2=2c$. The pair $(1,n)$, for every $n\ne1$, gives $c_{n+1}=c+c_n$. Induction in both directions therefore yields $c_n=cn$ for all $n\in\mathbb Z$. Consequently
$$\delta'(L_n)=cnL_n=\operatorname{ad}(-cL_0)(L_n),$$
so $\delta'$ is inner and hence $\delta=\operatorname{ad}(a-cL_0)$ is inner. $\square$

### Lemma 2.2: $\operatorname{End}_W(W)=F\,\mathrm{id}$ in characteristic zero

Let $T$ be a $W$-module endomorphism and write $T(L_n)=\sum_r t_{n,r}L_r$. Commutation with $\operatorname{ad}(L_0)$ gives
$$-nT(L_n)=[L_0,T(L_n)]=-\sum_r r t_{n,r}L_r.$$
Thus $(r-n)t_{n,r}=0$, and characteristic zero implies $T(L_n)=t_nL_n$. Now commutation with $\operatorname{ad}(L_l)$ gives
$$(l-n)t_{l+n}=(l-n)t_n.$$
For $l\ne n$, $t_{l+n}=t_n$. Equivalently, for each fixed $n$, $t_k=t_n$ for every $k\ne2n$ (take $l=k-n$). Given $m,n$, choose an integer $k$ different from $2m$ and $2n$; then $t_m=t_k=t_n$. All $t_n$ are therefore equal, and $T$ is scalar. $\square$

Through $\iota$, the same conclusion holds for $\operatorname{End}_W(V)$.

## 3. Exact classification of $\operatorname{Der}(\mathcal G)$

Let $D\in\operatorname{Der}(\mathcal G)$. Decompose
$$D(w)=A(w)+B(w),\qquad D(v)=C(v)+E(v)\qquad(w\in W,\ v\in V),$$
where $A(w),C(v)\in W$ and $B(w),E(v)\in V$.

### Step 1: $D(V)\subseteq V$

Taking $W$-components in the derivation identity for $[w,v]$ gives
$$C([w,v])=[w,C(v)].$$
Thus, after identification by $\iota$, $C$ is a $W$-module endomorphism of the adjoint module. By Lemma 2.2 there is $c\in F$ such that $C(I_n)=cL_n$. Now apply $D$ to $[I_m,I_n]=0$:
$$0=[D(I_m),I_n]+[I_m,D(I_n)]=2c(m-n)I_{m+n}.$$
Taking $m=0,n=1$ gives $-2cI_1=0$, so $c=0$ in characteristic zero. Hence $C=0$ and $D(V)\subseteq V$.

### Step 2: remove the $W\to W$ and $W\to V$ components by inner derivations

Taking $W$-components in the derivation identity for $[w,x]$, with $w,x\in W$, shows that $A\in\operatorname{Der}(W)$. By Lemma 2.1, $A=\operatorname{ad}(a)$ for some $a\in W$. Replace $D$ by $D-\operatorname{ad}(a)$; then $A=0$ and still $C=0$.

The remaining map $B:W\to V$ satisfies
$$B([w,x])=[B(w),x]+[w,B(x)].$$
If $b=\iota^{-1}\circ B:W\to W$, the identity $[\iota(u),x]=\iota([u,x])$ shows that $b$ is a derivation of $W$. By Lemma 2.1, $b(w)=[u,w]$ for some $u\in W$. Therefore
$$B(w)=\iota([u,w])=[\iota(u),w]=\operatorname{ad}(\iota(u))(w).$$
Replace $D$ by $D-\operatorname{ad}(\iota(u))$. Since $\operatorname{ad}(\iota(u))$ is zero on $V$, this preserves $D(V)\subseteq V$ and now makes $B=0$.

### Step 3: the remaining map is scalar on $V$

At this point $D(W)=0$ and $D(V)\subseteq V$. The derivation identity for $[w,v]$ reduces to
$$D([w,v])=[w,D(v)],$$
so $E=D|_V\in\operatorname{End}_W(V)$. By Lemma 2.2, $E=e\,\mathrm{id}_V$ for some $e\in F$, and hence $D=eD_0$.

Finally, the sum with $FD_0$ is direct. If $\operatorname{ad}(a+v)=eD_0$ with $a\in W,v\in V$, comparison of $W$-components on $W$ gives $\operatorname{ad}(a)|_W=0$, so $a=0$ because $W$ is centerless. Then $\operatorname{ad}(v)|_W=0$, so $v=0$ by faithfulness, and finally $e=0$. This proves
$$\boxed{\operatorname{Der}(\mathcal G)=\operatorname{Inn}(\mathcal G)\oplus FD_0.} \tag{3.1}$$

## 4. Every 2-local derivation is a derivation

Let $\Delta$ be a 2-local derivation. Subtracting a derivation preserves the 2-local property: for each pair, subtract that derivation from a derivation matching $\Delta$ on the pair.

Choose a derivation matching $\Delta$ on $(L_0,L_1)$ and subtract it. We first assume $\Delta(L_0)=\Delta(L_1)=0$.

### Step 1: $\Delta(L_i)=0$ for every $i$

If a derivation $E=\operatorname{ad}(\sum_k(a_kL_k+b_kI_k))+\lambda D_0$ satisfies $E(L_r)=0$, then
$$0=\sum_k a_k(k-r)L_{k+r}+\sum_k b_k(k-r)I_{k+r}.$$
Since $k\mapsto k+r$ is injective, $a_k=b_k=0$ for $k\ne r$. Thus
$$E=\operatorname{ad}(A L_r+B I_r)+\lambda D_0. \tag{4.1}$$
For fixed $i$, apply this to derivations $E_0,E_1$ matching $\Delta$ on $(L_0,L_i)$ and $(L_1,L_i)$, respectively. Since $D_0(L_i)=0$,
$$\Delta(L_i)=-iA_0L_i-iB_0I_i,$$
$$\Delta(L_i)=(1-i)A_1L_{i+1}+(1-i)B_1I_{i+1}.$$
For $i\ne0,1$, characteristic zero makes $i$ and $1-i$ nonzero. Comparing the independent basis vectors gives $A_0=B_0=A_1=B_1=0$, and therefore $\Delta(L_i)=0$. The cases $i=0,1$ were normalized initially.

### Step 2: $\Delta(x)$ is always a scalar multiple of the $V$-component of $x$

Write an arbitrary finite-support element as
$$x=w+v,\qquad w=\sum_t\alpha_tL_t,\qquad v=\sum_t\beta_tI_t.$$
Assume $\Delta(L_i)=0$ for all $i$. For each $i$, choose $E_i$ matching $\Delta$ on $(L_i,x)$. By (4.1), $E_i=\operatorname{ad}(A_iL_i+B_iI_i)+\lambda_iD_0$. Direct expansion gives
$$\begin{aligned}
\Delta(x)=E_i(x)={}&\sum_t(i-t)A_i\alpha_tL_{i+t}\\
&+\sum_t(i-t)(A_i\beta_t+B_i\alpha_t)I_{i+t}+\lambda_i v.
\end{aligned} \tag{4.2}$$
For sufficiently large $i$, the shifted index set $i+(\operatorname{supp}w\cup\operatorname{supp}v)$ is disjoint from $\operatorname{supp}\Delta(x)\cup\operatorname{supp}v$. Comparing coefficients on that shifted set forces both shifted sums to vanish. Hence
$$\Delta(x)=\lambda_i v=:\mu_xv. \tag{4.3}$$
This is the rigorous finite-support replacement for Tang’s phrase “taking enough diffident $i$.”

In particular, after the initial normalization, $\Delta(I_0)=\mu I_0$. Subtract $\mu D_0$. The resulting map, still called $\Delta$, is 2-local, kills $L_0,L_1,I_0$, and by Steps 1–2 kills every $L_i$ and satisfies (4.3). It suffices to prove that this $\Delta$ is zero.

### Step 3: the special elements $x_r=L_r+I_{2r}$ are killed

Fix $r\ne0$ and put $x_r=L_r+I_{2r}$. By (4.3), $\Delta(x_r)=\mu_rI_{2r}$. Choose $E$ matching $\Delta$ on $(I_0,x_r)$. Write $E=\operatorname{ad}(a+b)+\lambda D_0$ with $a=\sum a_kL_k$ and $b=\sum b_kI_k$. Since
$$0=E(I_0)=\sum_k ka_kI_k+\lambda I_0,$$
we have $\lambda=0$ and $a_k=0$ for $k\ne0$. Therefore
$$\Delta(x_r)=E(x_r)=-ra_0L_r-2ra_0I_{2r}+\sum_k(k-r)b_kI_{k+r}. \tag{4.4}$$
Comparison with $\mu_rI_{2r}$ first gives $a_0=0$ (because $r\ne0$), and then the coefficient of $I_{2r}$ gives $\mu_r=0$; the sum contributes at $k=r$ with coefficient zero. Thus
$$\Delta(x_r)=0\qquad(r\ne0). \tag{4.5}$$

### Step 4: form of a derivation killing $x_r$

For any $y$, choose $E$ matching $\Delta$ on $(x_r,y)$. Then $E(x_r)=0$. In the general normal form (3.1), this says
$$\begin{aligned}
0={}&\sum_k a_k(k-r)L_{k+r}+\sum_k a_k(k-2r)I_{k+2r}\\
&+\sum_k b_k(k-r)I_{k+r}+\lambda I_{2r}.
\end{aligned} \tag{4.6}$$
The $L$-components give $a_k=0$ for $k\ne r$. The $I$-components then give $\lambda=0$, $b_k=0$ for $k\notin\{r,2r\}$, and $-ra_r+rb_{2r}=0$. Consequently
$$E=\operatorname{ad}(\xi L_r+\eta I_r+\xi I_{2r}),\qquad \xi=a_r,\quad \eta=b_r. \tag{4.7}$$

### Step 5: finite-support comparison kills $\Delta(x)$

For arbitrary $x=w+v$ as above, choose $E_r$ matching $\Delta$ on $(x_r,x)$. By (4.7), there are $\xi_r,\eta_r$ such that
$$\begin{aligned}
\Delta(x)=E_r(x)={}&\sum_t(r-t)\xi_r\alpha_tL_{r+t}\\
&+\sum_t(r-t)(\xi_r\beta_t+\eta_r\alpha_t)I_{r+t}\\
&+\sum_t(2r-t)\xi_r\alpha_tI_{2r+t}.
\end{aligned} \tag{4.8}$$
Also $\Delta(x)=\mu_xv$ by (4.3).

* If $w\ne0$, fix $t_0$ with $\alpha_{t_0}\ne0$. The left side $\mu_xv$ has no $L$-component. For all sufficiently large $r$, the coefficient of $L_{r+t_0}$ in (4.8) gives $(r-t_0)\xi_r\alpha_{t_0}=0$, hence $\xi_r=0$. With $\xi_r=0$, choose $r$ also so large that $r+t_0\notin\operatorname{supp}v$. Comparing the coefficient of $I_{r+t_0}$ now gives $(r-t_0)\eta_r\alpha_{t_0}=0$, hence $\eta_r=0$. Equation (4.8) then gives $\Delta(x)=0$.
* If $w=0$ and $v\ne0$, fix $t_0$ with $\beta_{t_0}\ne0$. For sufficiently large $r$ with $r+t_0\notin\operatorname{supp}v$, the coefficient of $I_{r+t_0}$ in (4.8) is $(r-t_0)\xi_r\beta_{t_0}$ on the right and zero on the left. Thus $\xi_r=0$; since all $\alpha_t=0$, equation (4.8) again gives $\Delta(x)=0$.

The case $x=0$ is trivial. Therefore the normalized $\Delta$ is zero, and the original map is the sum of the two derivations subtracted above. This completes the proof:
$$\boxed{\text{every 2-local derivation of }W(2,2)\text{ is a derivation in characteristic zero}.}$$

## 5. Audit of Tang’s printed Section 3

The mathematical conclusion is correct in characteristic zero, but the arXiv v1 text needs the following repairs:

* In Lemma 3.2(ii), the printed $L_k$ in the expansion of $[a_kL_k,I_0]$ should be $I_k$.
* In Lemma 3.3, the second expansion should use the coefficients associated with $L_1$ (the text repeatedly prints the $L_0$ coefficients), and some $I$-indices are misprinted. The corrected comparison is in Step 1 above.
* Lemma 3.4’s “taking enough diffident $i$” is not by itself a proof. Step 2 gives the required explicit finite-support comparison and also explains why the scalar is independent of the chosen large $i$.
* Lemma 3.5’s coefficient computations are essentially correct; equations (4.4)–(4.7) give a cleaner version.
* Lemma 3.6’s three cases can be replaced by the two support arguments in Step 5. This avoids the unclear choices of “large enough” $p_1,p_2$ in the printed text.

This audit applies to the **arXiv v1 text** supplied locally. The publisher page was not readable by automated access, so no claim is made about possible changes in the published version.

## 6. Characteristic dependence

Characteristic zero is used to divide by nonzero integers in Lemma 2.1, to conclude that off-diagonal coefficients vanish in both Witt lemmas, and to make the integer coefficients in Steps 1–5 nonzero. Algebraic closure is never used.

There is a genuine characteristic-$2$ exception to (3.1). Define
$$T(L_m)=0,\qquad T(I_m)=L_m.$$
The $LL$ and $LI$ derivation identities hold in every characteristic. For $II$,
$$T([I_m,I_n])-[T(I_m),I_n]-[I_m,T(I_n)]
=-2(m-n)I_{m+n},$$
which is zero for all $m,n$ exactly in characteristic $2$. Thus $T$ is a derivation in characteristic $2$. It is outer relative to the stated family: every $\operatorname{ad}(a+b)+\lambda D_0$ maps $V$ into $V$, whereas $T(I_0)=L_0\notin V$. Hence Tang’s derivation decomposition cannot be extended unchanged to characteristic $2$. This example does not assert a complete characteristic-$2$ classification.

## 7. Exact computation certificates

Run from this directory:

```bash
python3 check_w22.py > check_w22_output.json
```

The program uses only `fractions.Fraction` over $\mathbb Q$ and integer residue arithmetic modulo $p$. It uses no floating point, randomness, or third-party packages. On basis indices $-3,\ldots,3$ (14 basis vectors), the recorded results are:

| Field | Alternating checks | Jacobi checks | Derivation-pair checks for three normal-form maps | Coordinate-formula checks | $T$ derivation check |
|---|---:|---:|---:|---:|---|
| $\mathbb Q$ | 14 | 2,744 | 588 | 32 | fails; witness below |
| $\mathbb F_2$ | 14 | 2,744 | 588 | 32 | all 196 pairs pass |
| $\mathbb F_3$ | 14 | 2,744 | 588 | 32 | fails; witness below |
| $\mathbb F_5$ | 14 | 2,744 | 588 | 32 | fails; witness below |
| $\mathbb F_7$ | 14 | 2,744 | 588 | 32 | fails; witness below |

For $\mathbb Q,\mathbb F_3,\mathbb F_5,\mathbb F_7$, the first recorded failure for $T$ is at $x=I_{-3},y=I_{-2}$, with residual $2I_{-5}$ (interpreted modulo $p$). The coordinate checks compare direct bracket evaluation with formulas (4.2), (4.4), and (4.8). A separate deterministic example over $\mathbb Q$ records 117 checks of coefficient identity (2.1), nine diagonal-index checks, and nine reconstruction checks for the normalization in Lemma 2.1; this example check specifically guards the sign of the correcting inner derivation. It is not a proof that an arbitrary derivation is inner.

**Scope limitation.** These computations evaluate identities on finite deterministic samples; outputs are allowed to leave the sample index window. No finite quotient is asserted to be $W(2,2)$, and no classification or infinite 2-local statement is inferred from these tests.

## 8. Sources and dated literature-query log

All queries below were made on **2027-01-01 UTC**.

1. Local primary text: `research/bd75-semrl-2-local/source/tang-2003.05627.txt`, arXiv v1. Outcome: Sections 2–3 read in full; this is the text audited here.
2. `search_web`, provider `ceramic`, query `Gao Jiang Pei Derivations central extensions automorphisms W(2,2) derivation algebra outer derivations`. Outcome: irrelevant results; no usable primary source.
3. `search_web`, provider `ceramic`, query `"W(2,2)" "Der" "Inn" derivation D Im`. Outcome: irrelevant results; no usable primary source.
4. `search_web`, provider `ceramic`, query `"2-local derivations" "W(2,2)" Tang correction`. Outcome: no relevant correction or usable primary result found.
5. `search_web`, provider `linkup`, query `"Derivations, central extensions and automorphisms of a Lie algebra" Gao Jiang Pei 2009`. Outcome: located the Acta Mathematica Sinica metadata and DOI [10.12386/A2009sxxb0033](https://doi.org/10.12386/A2009sxxb0033), Tang’s published DOI [10.1142/S0219498821502376](https://doi.org/10.1142/S0219498821502376), and the arXiv paper 2407.14809.
6. `web_fetch`, `https://arxiv.org/abs/2003.05627`. Outcome: confirmed title, author, abstract, and submission of v1 on 12 March 2020; the page displayed only v1.
7. `web_fetch`, `https://arxiv.org/html/2407.14809`. Outcome: read Definitions 2.6–2.7, the module action (2.3), Theorem 2.10, and Corollary 8.10. The adjoint module is identified there as $I(0,-1)$; the stated outer dimension is consistent with Section 3 above.
8. `web_fetch`, `https://actamath.cjoe.ac.cn/Jwk_sxxb_cn/EN/10.12386/A2009sxxb0033`. Outcome: redirected to a human-captcha page; no article content was read and the site was not used further.
9. `web_fetch`, `https://www.worldscientific.com/doi/abs/10.1142/S0219498821502376`. Outcome: automated access was refused by a Cloudflare human check; no publisher text was read and the site was not used further.

## Files

* `report.md` — this self-contained proof and audit.
* `check_w22.py` — runnable deterministic exact-arithmetic checker.
* `check_w22_output.json` — recorded output of the run reported above.
