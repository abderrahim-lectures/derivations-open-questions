# BD-56, member m5 (direction d2): non-multilinear polarization, master theorems, and exact walls

## 1. What BD-56 can mean

The passage on p. 188 of Brešar--Chebotar--Martindale, *Functional Identities* (2007), reads: after recalling that Theorem 6.30 is at least indirectly contained in Beidar--Fong (J. Algebra 217 (1999), 650--667), and that "in other papers ... the proofs rely heavily on the ideas from [34]", the authors write

> "We conjecture that these ideas could turn out to be useful in various problems involving arbitrary polynomials (one illustration of this is given in [47])."

Here [47] is D. Benković and D. Eremita, *Characterizing left centralizers by their action on a polynomial*, Publ. Math. Debrecen 64 (2004), 343--351, Zbl 1076.16021, doi:10.5486/pmd.2004.2890.

Thus BD-56 is a methodological conjecture, not a single theorem. The concrete mathematical questions extracted from it are:

1. Replace a fixed multilinear \(f\) by a polynomial \(f\in\mathbb Z\langle X_1,\dots,X_m\rangle\) that is not multilinear. Which of the standard-form classifications of \(f\)-homomorphisms, \(f\)-derivations, and left \(f\)-centralizers survive?
2. What extra identities of functional-identity type are needed for "arbitrary polynomials" in the wider sense?
3. Which characteristic/degree/freeness hypotheses are genuinely necessary; what explicit finite counterexamples mark their boundaries?

This file settles Question 1 for all three maps (under exact freeness hypotheses) by a finite-difference polarization that avoids division by factorials, gives exact degree thresholds, and records three exact finite examples. Questions 2 and the remaining sharp threshold questions are stated in the final section.

---

## 2. Conventions and definitions

All polynomials have coefficients in \(\mathbb Z\). Write \(\mathbb Z\langle X_1,\dots,X_m\rangle\) for the free associative algebra on \(m\) noncommuting variables. A word \(w\) has **multidegree**
\[
 \operatorname{mdeg}(w)=(r_1,\dots,r_m),\qquad
 r_i=\#\{\text{occurrences of }X_i\text{ in }w\}.
\]
For a multidegree \(\mathbf r\), \(f_{\mathbf r}\) denotes the sum of all monomials of \(f\) of multidegree \(\mathbf r\). A multidegree in the support of \(f\) is **componentwise maximal** if no other support multidegree \(\mathbf s\) satisfies \(s_i\ge r_i\) for all \(i\) and \(\mathbf s\ne\mathbf r\). A polynomial is **proper** in the PI sense if substituting \(1\) for any one variable makes it zero in the free algebra.

For a unital ring \(R\), let \(\chi_R\in\{0\}\cup\mathbb N\) be its characteristic: \(\chi_R=n\) if \(n1_R=0\) and no smaller positive integer does, and \(\chi_R=0\) otherwise. If \(Q\) is unital and \(C=Z(Q)\) is a field, then \(\chi_Q=\chi_C\) is \(0\) or a prime. An integer \(c\) is **nonzero in \(C\)** if \(\chi_Q\nmid c\) when \(\chi_Q>0\), and \(c\ne0\) when \(\chi_Q=0\).

Let \(S\) be an additive subgroup of a ring \(B\) and \(Q\) a unital ring. Unless otherwise stated \(0\in S\) and additive maps send \(0\) to \(0\).

* An additive \(\alpha:S\to Q\) is an **\(f\)-homomorphism** if
  \[
   f(x_1,\dots,x_m)^\alpha=f(x_1^\alpha,\dots,x_m^\alpha)
   \qquad(x_i\in S),
  \]
  and \(S\) is called \(f\)-closed if \(f(x_1,\dots,x_m)\in S\) for all \(x_i\in S\). For multilinear \(f\) this is exactly the notion of Section 6.5 of the book.
* The **natural occurrence-wise derivative** of a word \(w=X_{i_1}\cdots X_{i_\ell}\) along an additive map \(\delta:A\to Q\) is
  \[
   \partial_\delta w(x_1,\dots,x_m)
   =\sum_{k=1}^{\ell}
     x_{i_1}\cdots x_{i_{k-1}}\,x_{i_k}^{\delta}\,
     x_{i_{k+1}}\cdots x_{i_\ell},
  \]
  and \(\partial_\delta f\) is obtained by summing over the monomials of \(f\). An additive \(\delta:A\to Q\) is an **\(f\)-derivation** if
  \[
   f(x_1,\dots,x_m)^\delta=\partial_\delta f(x_1,\dots,x_m)
   \qquad(x_i\in A).
  \]
  When \(f\) is multilinear of degree \(m\), this is precisely equation (6.37) of the book, because each variable occurs once. For non-multilinear \(f\), summing over occurrences is the only definition that makes the Leibniz rule valid.
* For \(f\) with zero constant term, write each word \(w=X_{i_1}\cdots X_{i_\ell}\) and define the **first-slot action** of an additive \(\varphi:L\to A\) by
  \[
   \Phi_\varphi(w)(x_1,\dots,x_m)
   =\varphi(x_{i_1})\,x_{i_2}\cdots x_{i_\ell},
  \qquad
   \Phi_\varphi(f)=\sum_w c_w\,\Phi_\varphi(w).
  \]
  Then \(\varphi\) is a **left \(f\)-centralizer** if
  \[
   \varphi(f(x_1,\dots,x_m))=\Phi_\varphi(f)(x_1,\dots,x_m)
   \qquad(x_i\in L).
  \]
  If \(f=\sum_{\pi\in S_m}a_\pi X_{\pi(1)}\cdots X_{\pi(m)}\), this is exactly Benković--Eremita's condition (2):
  \[
   \varphi(f(x_1,\dots,x_m))
   =\sum_{\pi\in S_m}a_\pi\varphi(x_{\pi(1)})x_{\pi(2)}\cdots x_{\pi(m)}.
  \]
  (For a multilinear \(f\), this is not \(f(\varphi(x_1),x_2,\dots)\) unless the polynomial has only the identity permutation; the displayed sum is the definition used in the paper.)

Finally, \(d\)-freeness is used in the exact sense of Def. 3.1 of Brešar--Chebotar--Martindale. For Benković--Eremita's version it is enough to use their one-sided consequence
\[
 \sum_{i=1}^{d}F_i(x_1,\dots,\widehat{x_i},\dots,x_d)x_i=0
 \ \ (\forall x_i\in S)
 \quad\Longrightarrow\quad F_1=\cdots=F_d=0. \tag{BE-1}
\]
This is weaker than \(d\)-freeness; the book's \(d\)-free sets satisfy it.

---

## 3. The multidegree polarization lemma

The point of the next lemma is that, unlike full polarization by a scalar parameter, a finite difference over addition requires **no division at all**. It selects one componentwise maximal multidegree and produces a genuine multilinear polynomial in \(D=\sum r_i\) variables.

**Lemma 3.1 (multidegree finite-difference lemma).**
Let \(f\in\mathbb Z\langle X_1,\dots,X_m\rangle\), let \(\mathbf r=(r_1,\dots,r_m)\) be a componentwise maximal multidegree in the support of \(f\), and put
\[
 A=\{i:r_i>0\},\qquad D=\sum_{i\in A}r_i\ge1.
\]
Introduce distinct variables \(Y_{i,j}\) for \(i\in A\) and \(1\le j\le r_i\). For any ring \(R\) and any elements \(y_{i,j}\in R\), define
\[
\begin{aligned}
 \Delta_{\mathbf r} f\big((y_{i,j})\big)
 =\sum_{(A_i\subseteq\{1,\dots,r_i\})_{i\in A}}
   (-1)^{\,D-\sum_{i\in A}|A_i|}
   f(z_1,\dots,z_m),
\end{aligned} \tag{3.1}
\]
where
\[
 z_i=\begin{cases}
  \displaystyle\sum_{j\in A_i}y_{i,j},&i\in A,\\[1ex]
  0,&i\notin A.
 \end{cases}
\]
Then there is a nonzero multilinear polynomial \(g_{\mathbf r}\in\mathbb Z\langle Y_{i,j}\rangle\) of total degree \(D\), such that:

1. \(\Delta_{\mathbf r}f((y_{i,j}))=g_{\mathbf r}((y_{i,j}))\) for all evaluations in every ring \(R\);
2. every monomial of \(g_{\mathbf r}\) contains each variable \(Y_{i,j}\) exactly once;
3. the coefficients of \(g_{\mathbf r}\) are coefficients of \(f_{\mathbf r}\): each assignment of distinct labels \(Y_{i,1},\dots,Y_{i,r_i}\) to the \(r_i\) occurrences of \(X_i\) in a monomial of \(f_{\mathbf r}\), summed over all assignments, gives a monomial of \(g_{\mathbf r}\) with unchanged integer coefficient. Different original monomials and different label assignments give different words.

Consequently, if \(f_{\mathbf r}\ne0\), then \(g_{\mathbf r}\ne0\); and if some coefficient of \(f_{\mathbf r}\) is a unit \(c\) in a target ring, then some coefficient of \(g_{\mathbf r}\) is that same \(c\).

**Proof.** Expand a monomial \(w\) of multidegree \(\mathbf s=(s_1,\dots,s_m)\) after substituting \(z_i=\sum_{j\in A_i}y_{i,j}\). Every occurrence of \(X_i\) selects one label \(j\in A_i\). For a fixed choice of labels occurring in the expanded summand, let \(T_i\subseteq\{1,\dots,r_i\}\) be the set of labels used for \(X_i\). The sum of signs over all subsets \(A_i\supseteq T_i\) is
\[
 \sum_{A_i\supseteq T_i}(-1)^{r_i-|A_i|}
 =\sum_{b=0}^{r_i-|T_i|}\binom{r_i-|T_i|}{b}(-1)^{r_i-|T_i|-b}
 =\begin{cases}
 1,&T_i=\{1,\dots,r_i\},\\
 0,&T_i\ne\{1,\dots,r_i\}.
 \end{cases}
\]
Inactive variables have been set to \(0\), so only monomials with \(s_i=0\) for \(i\notin A\) survive. For active \(i\), survival requires \(s_i\ge r_i\). Maximality of \(\mathbf r\) then forces \(\mathbf s=\mathbf r\). Since a surviving summand uses every one of the \(r_i\) labels and there are exactly \(r_i\) occurrences of \(X_i\), the labels are used bijectively once each. Thus precisely the assignments described in part 3 survive, with coefficient unchanged. Setting all labels belonging to \(i\) equal to \(X_i\) recovers \(\prod_i r_i!\) copies of every monomial of \(f_{\mathbf r}\), so no cancellation can make \(g_{\mathbf r}\) zero over \(\mathbb Z\). ∎

**Remark 3.2 (no factorial division).** The sum (3.1) uses only signs \(\pm1\) and addition. No scalar parameter and no division by \(r_i!\) is used. In characteristic \(p\), however, the formal coefficients of \(g_{\mathbf r}\) may collapse when evaluated on a commutative ring (or more generally, a polynomial identity may hold on a target ring). This is exactly where the \(d\)-freeness hypothesis enters; see Example 6.1.

---

## 4. Reduction of arbitrary \(f\)-maps to multilinear ones

The following three propositions are the bridge from the multidegree lemma to the multilinear Beidar--Fong theorems.

### 4.1. \(f\)-homomorphisms

Let \(\alpha:S\to Q\) be additive, where \(S\) is an additive \(f\)-closed subgroup of a ring \(B\). Choose a componentwise maximal multidegree \(\mathbf r\) of \(f\) and form \(g_{\mathbf r}\) as above. Then:

* **Claim.** \(S\) is \(g_{\mathbf r}\)-closed, and if \(\alpha\) is an \(f\)-homomorphism, then \(\alpha\) is a \(g_{\mathbf r}\)-homomorphism.
* **Proof.** Given arbitrary \(y_{i,j}\in S\), all subset sums \(z_i\) lie in \(S\) because \(S\) is additive. Each \(f(z_1,\dots,z_m)\in S\) because \(S\) is \(f\)-closed, and their signed sum \(E\) is in \(S\). By Lemma 3.1, \(E=g_{\mathbf r}(y)\). Since \(\alpha\) is additive,
  \[
  g_{\mathbf r}(y)^\alpha
  =\left(\sum_{\mathcal A}(-1)^{\cdots}f(z^{\mathcal A})\right)^\alpha
  =\sum_{\mathcal A}(-1)^{\cdots}f(z^{\mathcal A})^\alpha
  =\sum_{\mathcal A}(-1)^{\cdots} f\big((z_1^{\mathcal A})^\alpha,\dots,(z_m^{\mathcal A})^\alpha\big).
  \]
  Here \((z_i^{\mathcal A})^\alpha=(\sum_{j\in A_i}y_{i,j})^\alpha=\sum_{j\in A_i}y_{i,j}^\alpha\), and \(\alpha(0)=0\). Applying Lemma 3.1 to the tuple \((y_{i,j}^\alpha)\) gives \(g_{\mathbf r}(y^\alpha)\). Thus \(\alpha\) is a \(g_{\mathbf r}\)-homomorphism, and \(E\in S\) shows \(g_{\mathbf r}(y)\in S\). ∎

If some integer coefficients of \(f\) vanish in \(C\) (i.e. are divisible by the prime characteristic of \(Q\)), discard those monomials before choosing \(\mathbf r\). Indeed, for a monomial with coefficient \(c=0\) in \(C\), both \(\alpha(cw_B)=c\alpha(w_B)=0\) in \(Q\) and \(cw(z^\alpha)=0\) in \(Q\); constants cancel likewise. Thus the \(f\)-identity is equivalent to the identity for the surviving sub-polynomial \(f_{\rm vis}\). Choose \(\mathbf r\) maximal among the surviving multidegrees and a coefficient \(c\) nonzero in \(C\); then \(c\) is a unit of the field \(C\).

### 4.2. \(f\)-derivations

Let \(A\subseteq Q\) be a ring and let \(\delta:A\to Q\) be additive. Choose \(\mathbf r\) maximal among multidegrees whose component has a coefficient nonzero in \(C\), as above. Then:

* **Claim.** If \(\delta\) is an \(f\)-derivation, then it is a \(g_{\mathbf r}\)-derivation.
* **Proof.** For any tuple \(z_1,\dots,z_m\in A\), put \(E=g_{\mathbf r}(y)=\sum_{\mathcal A}(-1)^{\cdots} f(z^{\mathcal A})\) as before. Then \(E\in A\) (a ring is additive). By additivity of \(\delta\),
  \[
   E^\delta=\sum_{\mathcal A}(-1)^{\cdots}\delta(f(z^{\mathcal A}))
        =\sum_{\mathcal A}(-1)^{\cdots}\partial_\delta f(z^{\mathcal A}).
  \]
  The alternating subset sum of \(\partial_\delta f(z^{\mathcal A})\) keeps precisely the top multidegree \(\mathbf r\), and in each word replaces exactly one occurrence of some label variable \(Y_{i,j}\) by \(y_{i,j}^\delta\). This is precisely \(\partial_\delta g_{\mathbf r}(y)\). Hence \(g_{\mathbf r}(y)^\delta=\partial_\delta g_{\mathbf r}(y)\) for all \(y\), i.e. \(\delta\) is a \(g_{\mathbf r}\)-derivation. ∎

Again, monomials whose integer coefficients are zero in \(C\) contribute zero to both sides of the \(f\)-derivation identity and are discarded before selecting \(\mathbf r\).

### 4.3. Left \(f\)-centralizers

Let \(A\) be a ring and \(L\subseteq A\) a Lie subalgebra (not necessarily unital) closed under \(f\), and let \(\varphi:L\to A\) be additive. Assume \(f\) has zero constant term. Discard monomials whose integer coefficient \(c\) satisfies \(c1_A=0\), and choose a multidegree \(\mathbf r\) componentwise maximal among the remaining support and form \(g_{\mathbf r}\). Then:

* **Claim.** \(L\) is closed under \(g_{\mathbf r}\), and if \(\varphi\) is a left \(f\)-centralizer, then \(\varphi\) is a left \(g_{\mathbf r}\)-centralizer.
* **Proof.** For \(y_{i,j}\in L\), the finite-difference sum \(E=g_{\mathbf r}(y)\in L\) because \(L\) is an additive subgroup closed under \(f\). Then
  \[
   \varphi(E)=\sum_{\mathcal A}(-1)^{\cdots}\varphi(f(z^{\mathcal A}))
            =\sum_{\mathcal A}(-1)^{\cdots}\Phi_\varphi(f)(z^{\mathcal A}).
  \]
  The alternating filter selects the \(\mathbf r\)-component. The first factor of each word selects one label \(Y_{i,j}\), and \(\varphi\) acts on it; all remaining occurrences select the other labels bijectively. The result is exactly \(\Phi_\varphi(g_{\mathbf r})(y)\). ∎

### 4.4. Permutation normalization to coefficient \(1\)

The multilinear theorems below are usually stated with a coefficient \(1\). The passage from a polarized \(g_{\mathbf r}\) to that normalized form requires no extra division once the integer coefficient gcd is cancellable.

**Lemma 4.1 (permutation normalization).** (The integer-permutation symmetrization idea for removing a coefficient hypothesis for multilinear polynomials also appears in member m3's board finding; the proof below is self-contained and includes the first-slot centralizer case.) Let \(g\in\mathbb Z\langle Y_1,\dots,Y_D\rangle\) be a nonzero multilinear polynomial of degree \(D\ge2\), and let
\[
 d=\gcd\{|c_w|: c_w\ \text{is a nonzero coefficient of }g\}>0.
\]
Write \(g=d\,g_0\) with \(g_0\in\mathbb Z\langle Y\rangle\) primitive. Suppose multiplication by \(d\) is injective on the target ring relevant to the identity (for a field target this is just that \(d\ne0\) in the field; for a prime ring it holds for every nonzero central integer \(d\)). For each permutation \(\rho\in S_D\), let \(g^\rho(Y_1,\dots,Y_D)=g(Y_{\rho(1)},\dots,Y_{\rho(D)})\).

* If \(\alpha\) is a \(g\)-homomorphism (or \(\delta\) is a \(g\)-derivation), then after cancelling \(d\) and passing to integer combinations of permutations one obtains an \(h\)-homomorphism (respectively \(h\)-derivation) with coefficient \(1\), because the domain ring is closed under every polynomial.
* In the left-centralizer case one must keep track of the domain \(L\): rewriting \(\varphi(d g_0(y))=d\varphi(g_0(y))\) requires \(g_0(y)\in L\). This is automatic in either of the following clean cases:
  (a) \(d=1\), so \(g_0=g\) and every permuted \(g^\rho\) is \(L\)-closed because \(L\) is closed under \(g\) and permuting the tuple preserves \(L^D\);
  (b) \(L=A\) is the whole target ring, so polynomial closure is automatic and cancellation is valid.
  Under either (a) or (b), integer combinations of \(g_0^\rho\) evaluated on \(L\) remain in \(L\), and if \(\varphi\) is a left \(g\)-centralizer then it is a left \(h\)-centralizer for an \(h\) with a coefficient \(1\).
* Since the coefficient of a fixed word \(Y_1\cdots Y_D\) in \(g_0^\rho\) ranges over all coefficients of \(g_0\) as \(\rho\) varies, and these integers have gcd \(1\), there are integers \(n_\rho\) such that
  \[
   h:=\sum_{\rho\in S_D}n_\rho\,g_0^\rho\in\mathbb Z\langle Y_1,\dots,Y_D\rangle
  \]
  is multilinear of degree \(D\) and has coefficient \(1\) at \(Y_1\cdots Y_D\).

**Proof.** The only point needing comment is the centralizer action: if \(g=\sum c_{i_1\cdots i_D}Y_{i_1}\cdots Y_{i_D}\), then \(g^\rho=\sum c_{i_1\cdots i_D}Y_{\rho(i_1)}\cdots Y_{\rho(i_D)}\). Thus
\[
 \Phi_\varphi(g^\rho)(y)
 =\sum c_{i_1\cdots i_D}\varphi(y_{\rho(i_1)})y_{\rho(i_2)}\cdots y_{\rho(i_D)}
 =\Phi_\varphi(g)(y_{\rho(1)},\dots,y_{\rho(D)}),
\]
and the same evaluation-permutation formula holds for \(g\) itself. Hence the identity for \(g\) at the permuted tuple yields the identity for \(g^\rho\) at \(y\). Integer linear combinations preserve all three identities because the maps are additive. Cancellation of \(d\) is termwise by \(Z\)-linearity and injectivity of multiplication by \(d\); in case (b) every evaluated polynomial lies in \(A\), and in case (a) no division is performed at all. ∎

---

## 5. Multilinear theorems and non-multilinear master theorems

We use the three published multilinear theorems. Lemma 4.1 supplies the coefficient-\(1\) normalization needed by each of them without changing the degree or the freeness threshold.

### 5.1. Multilinear inputs

* **ML-H (Beidar--Fong; book Theorem 6.30).** Let \(B\) be a ring, \(Q\) a unital ring with center \(C\) a field, and \(g\) a multilinear polynomial of degree \(m\ge2\) over \(\mathbb Z\) with at least one coefficient \(1\). If \(\alpha:B\to Q\) is a \(g\)-homomorphism and \(B^\alpha\subseteq Q\) is \((2m)\)-free, then
  \[
   x^\alpha=\lambda x^\sigma+x^\mu\qquad(x\in B),
  \]
  where \(\lambda\in C\), \(\sigma:B\to Q\) is a ring homomorphism or antihomomorphism, and \(\mu:B\to C\) is additive.

* **ML-D (book Theorem 6.32).** Let \(A\) be a ring, \(Q\supseteq A\) a unital ring with center \(C\) a field, and \(g\) multilinear of degree \(m\ge2\) over \(\mathbb Z\) with a coefficient \(1\). If \(\delta:A\to Q\) is a \(g\)-derivation and \(A\subseteq Q\) is \((2m)\)-free, then
  \[
   x^\delta=\lambda x+x^d+x^\mu\qquad(x\in A),
  \]
  where \(\lambda\in C\), \((m-1)\lambda=0\), \(d:A\to Q\) is a derivation, and \(\mu:A\to C\) is additive.

* **ML-LC (Benković--Eremita Theorem 3.2).** Let \(L\) be a \(2m\)-free Lie subalgebra of a ring \(A\), closed under a multilinear polynomial \(g\) of degree \(m\ge2\) with a coefficient \(1\), and let \(\varphi:L\to A\) be an additive map satisfying the left \(g\)-centralizer identity. Then
  \[
   \varphi([x,y])=\varphi(x)y-\varphi(y)x\qquad(x,y\in L). \tag{5.1}
  \]
  If \(L=A\) is 2-torsion-free, then \(\varphi\) is a left centralizer: \(\varphi(xy)=\varphi(x)y\). If moreover \(A\) is unital, then \(\varphi(x)=\varphi(1)x\).
  The proof is the ten-line peeling argument of Benković--Eremita using (BE-1) on equation (3), followed by the Jacobi identity.

### 5.2. Master theorem for non-multilinear \(f\)

**Theorem A (\(f\)-homomorphisms for arbitrary \(f\)).**
Let \(B\) be a ring, \(Q\) a unital ring with center \(C\) a field, and let \(\alpha:B\to Q\) be an additive \(f\)-homomorphism. Assume there is a componentwise maximal multidegree \(\mathbf r\) of the \(C\)-visible part of \(f\) such that
\[
 D:=\sum_i r_i\ge2
\]
and some coefficient of \(f_{\mathbf r}\) is nonzero in \(C\) (hence a unit of \(C\)). If \(B^\alpha\subseteq Q\) is \((2D)\)-free, then
\[
 x^\alpha=\lambda x^\sigma+x^\mu\qquad(x\in B),
\]
where \(\lambda\in C\), \(\sigma:B\to Q\) is a homomorphism or antihomomorphism, and \(\mu:B\to C\) is additive.

*Proof.* By Section 4.1, \(\alpha\) is a \(g_{\mathbf r}\)-homomorphism and \(g_{\mathbf r}\) is multilinear of degree \(D\) with a coefficient nonzero in \(C\). Hence the gcd \(d\) of its integer coefficients is nonzero in \(C\), so \(d\) is invertible in \(C\) and can be cancelled. Lemma 4.1 then gives a multilinear \(h\) of degree \(D\) with coefficient \(1\), still satisfying the \(h\)-homomorphism identity. Apply ML-H with \(m=D\) to the ring \(B\). ∎

**Theorem B (\(f\)-derivations for arbitrary \(f\)).**
Let \(A\subseteq Q\), \(Q\) unital with center \(C\) a field, and let \(\delta:A\to Q\) be an \(f\)-derivation. With \(\mathbf r\) and \(D\ge2\) chosen as in Theorem A (coefficients measured in \(C\)), if \(A\subseteq Q\) is \((2D)\)-free, then
\[
 x^\delta=\lambda x+x^d+x^\mu\qquad(x\in A),
\]
where \(\lambda\in C\) satisfies
\[
 (D-1)\lambda=0,
\]
\(d:A\to Q\) is a derivation, and \(\mu:A\to C\) is additive.

*Proof.* By Section 4.2, \(\delta\) is a \(g_{\mathbf r}\)-derivation of degree \(D\), and the gcd of the coefficients of \(g_{\mathbf r}\) is nonzero in \(C\), hence invertible. Lemma 4.1 produces a multilinear \(h\) of degree \(D\), coefficient \(1\), for which \(\delta\) is an \(h\)-derivation. Apply ML-D. Notice that the scalar coefficient is constrained by \(D-1\), **not** by the number \(m\) of displayed variables minus one. This is genuine: repeated occurrences contribute each time to the occurrence-wise derivative. ∎

**Theorem C (left \(f\)-centralizers for arbitrary \(f\)).**
Let \(A\) be a ring, \(L\subseteq A\) a Lie subalgebra closed under \(f\), and \(\varphi:L\to A\) additive, with \(f(0,\dots,0)=0\). Assume the selected maximal multidegree \(\mathbf r\) of the part of \(f\) nonzero in \(A\) has \(D\ge2\), and let \(d\) be the gcd of the integer coefficients of \(g_{\mathbf r}\). Suppose \(L\) is \(2D\)-free in the one-sided sense (BE-1) (in particular, \(2D\)-free in the book's sense). Then:

1. If \(d=1\), then
   \[
    \varphi([x,y])=\varphi(x)y-\varphi(y)x\qquad(x,y\in L). \tag{5.1}
   \]
2. If \(L=A\) (so polynomial closure is automatic) and multiplication by \(d\) is injective on \(A\), then (5.1) also holds. If moreover \(A\) is 2-torsion-free, then \(\varphi\) is a left centralizer, and if \(A\) is unital then \(\varphi(x)=\varphi(1)x\).

In particular, for prime characteristic \(p\) and \(L=A\), any visible coefficient not divisible by \(p\) makes \(d\) invertible in the prime subfield, so injectivity is automatic. For a proper Lie subalgebra \(L\subsetneq A\), the stated theorem requires \(d=1\); without this, membership of \(g_0(y)\) and of the normalized \(h(y)\) in \(L\) need not be known.

*Proof.* By Section 4.3, \(\varphi\) is a left \(g_{\mathbf r}\)-centralizer for a multilinear polynomial of degree \(D\), and \(L\) is closed under \(g_{\mathbf r}\) and under all its permutations. In case 1, \(d=1\); Lemma 4.1(a) gives an integer-permuted multilinear polynomial \(h\) of degree \(D\) with coefficient \(1\), and \(h\) is \(L\)-closed because every permuted \(g_{\mathbf r}^\rho(y)=g_{\mathbf r}(y^\rho)\in L\) and \(L\) is additive. Thus \(\varphi\) is a left \(h\)-centralizer on the \(h\)-closed Lie subalgebra \(L\). In case 2, \(L=A\), so every polynomial evaluation lies in the domain and cancellation of the injective scalar \(d\) is legitimate; Lemma 4.1(b) again produces an \(h\) with coefficient \(1\), and \(\varphi\) is a left \(h\)-centralizer. Apply ML-LC. If \(2D\ge4\) the Jacobi step in the Benković--Eremita proof is valid. ∎

**Remark 5.1 (what is genuinely new here).** Theorems A--C are not other special cases of the book. The finite-difference operator (3.1) works for arbitrary non-homogeneous, non-proper polynomials; it produces a **multilinear polynomial of degree equal to the total degree \(D\) of a surviving multidegree**, not necessarily the number of variables. The (2D)-freeness threshold and the scalar condition \((D-1)\lambda=0\) are exact consequences of this reduction. For a multilinear polynomial all surviving multidegrees have \(|r|=m\), and the statements reduce verbatim to Theorems 6.30, 6.32 and Benković--Eremita 3.2.

---

## 6. Exact finite counterexamples and sharpness certificates

All assertions below are checked by `check.py` in this directory; `python3 check.py` prints `ALL EXACT CHECKS PASSED`. The arithmetic is exact (tables in \(\mathbb F_4\) and \(M_2(\mathbb F_2)\)); no floating point or randomized search is used.

### 6.1. A proper non-multilinear polynomial with non-scalar left centralizer on a prime ring: \(\mathbb F_4\)

Let \(R=\mathbb F_4=\mathbb F_2[\omega]/(\omega^2+\omega+1)\). Take
\[
 f(X)=X^4-X\in\mathbb Z\langle X\rangle.
\]
This is a proper polynomial in the PI sense: substituting \(X=1\) gives \(1-1=0\). It is non-multilinear (degree \(4\)), monic, and in characteristic \(2\) subtraction is addition.

For every \(x\in\mathbb F_4\), \(x^4=x\), so \(f(x)=0\). Let \(\varphi(x)=x^2\) be the Frobenius additive map. Since \(x^3=1\) for \(x\ne0\),
\[
 \varphi(f(x))=0,\qquad
 \varphi(x)x^{4-1}-\varphi(x)=\varphi(x)(x^3-1)=0
 \quad\text{for all }x\in\mathbb F_4.
\]
Thus \(\varphi\) is a left \(f\)-centralizer. It is not a left centralizer of the field: if \(\varphi(x)=ax\), then evaluating at \(x=1\) gives \(a=\varphi(1)=1\), but at \(x=\omega\) one has
\[
 \varphi(\omega)=\omega^2=\omega+1\ne\omega.
\]
So no scalar \(a\) represents \(\varphi\).

This is an exact prime-ring counterexample when the characteristic is smaller than the degree. It matches the necessity of the hypothesis "\(\operatorname{char}(R)=0\) or \(\operatorname{char}(R)\ge n\)" in Benković--Eremita's Theorem 3.3 (their Example 3.4 uses \(X^n\) on a finite field; \(X^4-X\) here is proper and gives a left-\(f\)-centralizer for every additive \(\varphi\)).

Why the master theorem does not contradict this: \(R=\mathbb F_4\) is commutative, so its center is all of \(R\); it is not \(8\)-free in itself, so the \(2D\)-freeness hypothesis of Theorem C fails. It shows precisely that the prime-ring theorem cannot be extended to characteristic \(p<D\) without extra structure.

### 6.2. Non-proper polynomial whose top coefficient disappears: \(X+2X^2\) on \(M_2(\mathbb F_2)\)

Let \(B=Q=M_2(\mathbb F_2)\), center \(C=\mathbb F_2\), and
\[
 f(X)=X+2X^2\in\mathbb Z\langle X\rangle.
\]
The polynomial has formal degree \(2\), but in characteristic \(2\) the component \(2X^2\) vanishes identically, while the surviving \(1\cdot X\) has degree \(1\). Define the \(\mathbb F_2\)-linear map
\[
 \alpha:M_2(\mathbb F_2)\to M_2(\mathbb F_2),\qquad
 \alpha(E_{11})=E_{12},\quad
 \alpha(E_{12})=\alpha(E_{21})=\alpha(E_{22})=0.
\]
(Thus \(\alpha((a,b,c,d))=(0,a,0,0)\).) Since \(2X^2=0\) on \(M_2(\mathbb F_2)\), \(f(x)=x\) for every \(x\); hence for every additive \(\alpha\),
\[
 f(x)^\alpha=x^\alpha=f(x^\alpha).
\]
So \(\alpha\) is an \(f\)-homomorphism.

It cannot have the standard form \(\lambda\sigma+\mu\) of Theorem A (even without freeness). Indeed, any ring homomorphism or antihomomorphism \(\sigma:M_2(\mathbb F_2)\to M_2(\mathbb F_2)\) is either \(0\) or unital with \(\sigma(I)=I\) (the simple ring has no nontrivial two-sided ideals; the zero and \(12\) unital/anti maps are enumerated in `check.py`), and \(\mu:M_2(\mathbb F_2)\to\mathbb F_2\) multiplies \(I\). Therefore \(\alpha(I)\) would be scalar; but \(\alpha(I)=E_{12}\) is not scalar. Equivalently, an exhaustive exact search over all \(13\) hom-or-antihom maps, all \(16\) linear functionals \(\mu\), and \(\lambda\in\{0,1\}\) finds zero representations.

This example shows why the hypothesis \(D\ge2\) on the **visible** component is needed if linear terms are allowed. It is not proper in the PI sense (\(f(1)=1+2=3\ne0\)); for proper polynomials, the visible surviving polynomial cannot reduce to degree \(1\).

### 6.3. Degree \(D\), not the number of variables, controls the scalar \((\lambda)\)-condition

Let \(B=Q=M_2(\mathbb F_2)\), \(\operatorname{char}=2\), and
\[
 f(X,Y)=X^3+Y^3.
\]
Use the natural occurrence-wise derivative. The identity map \(\delta=\mathrm{id}\) satisfies, in characteristic \(2\),
\[
 \partial_\delta(X^3+Y^3)(x,y)
 =3x^2x+3y^2y=x^3+y^3=f(x,y)^\delta.
\]
So \(\delta\) is an \(f\)-derivation. Here \(D=3\) (the degree of the selected multidegree \((3,0)\) or \((0,3)\)), and indeed
\[
 (D-1)\lambda=(3-1)\cdot1=2=0\quad\text{in }\mathbb F_2,
\]
so Theorem B allows \(\lambda=1\). If one erroneously used the number of displayed variables \(m=2\), one would require \((m-1)\lambda=\lambda=0\), excluding this identity map. Moreover, an exhaustive enumeration (`check.py`) shows there are \(8\) \(\mathbb F_2\)-linear derivations of \(M_2(\mathbb F_2)\), and none makes \(\mathrm{id}-d\) scalar-valued; hence \(\delta\) cannot be written as \(d+\mu\) with \(\mu\) central, so \(\lambda=1\) is genuinely needed.

(The ring \(M_2(\mathbb F_2)\) is not \(6\)-free, so this example is a sharpness check on the scalar condition, not a counterexample to Theorem B under its freeness hypothesis.)

### 6.4. A tiny polarization check in a noncommutative ring

For \(f(X,Y)=X^2Y+YX^2\), multidegree \((2,1)\), \(D=3\), the finite difference
\[
 f(u+v,z)-f(u,z)-f(v,z)+f(0,z)
\]
equals
\[
 (uv+vu)z+z(uv+vu)=g(u,v,z)
\]
on \(M_2(\mathbb F_2)\) (checked for all \(16^3=4096\) triples). This confirms the sign/filter formula (3.1) in a genuinely noncommutative finite ring.

---

## 7. Exact remaining wall

The positive results above reduce non-multilinear classification to multilinear functional-identity theory, but several precise questions remain open and are not hidden by the theorem statements:

1. **Sharper freeness thresholds.** Our reduction produces a multilinear polynomial of degree \(D\) (the total degree of a maximal visible multidegree), hence needs \(2D\)-freeness. For a non-multilinear polynomial in \(m\) variables with total degree \(D\gg m\), is \(2D\) sharp, or can the special form of the polarization lower it (e.g. back to \(2m\) or to \(2m+2\))? The finite examples here do not decide this; exact d-free thresholds of matrix/triangular/incidence algebras are needed.
2. **Lower homogeneous components in positive characteristic.** Finite differences in addition recover a maximal multidegree with coefficient nonzero in the target characteristic. To recover lower homogeneous pieces when a top component is annihilated by characteristic, one needs either factorial cancellability in the target (as in the usual scalar-parameter polarization), enough central scalars, or additional identities. Our Theorem A--C deliberately claim only what follows from the surviving top multidegree. The exact minimal hypotheses under which *all* components are equivalent to the original arbitrary-polynomial identity remain to be settled.
3. **Prime-ring (PI) route without \(2D\)-freeness.** In the multilinear setting the book's Corollary 6.31 replaces \(2m\)-freeness by \(\deg(A)\ge2m\) and a structure theorem for prime rings. Our reduction only gives \(\deg(A)\ge2D\). Does the PI exception argument extend to arbitrary \(f\) with the same sharp characteristic restriction (as in the \(\mathbb F_4\) example, where char \(p<D\) really fails)? This is open in general.
4. **Maps outside the three classes.** Left/right \(f\)-biderivations, \(f\)-Jordan maps, and zero-preserving maps require separate commutator/diagonal reductions; the method here does not automatically imply them. (Other members address these.)
5. **Non-field centers and zero divisors.** The classification theorems use that \(C\) is a field (or that the relevant coefficient is a unit). If the center is a general commutative ring and the leading coefficient is a zero divisor, Corollary 4.14 and the final scalar-division steps can fail; a characteristic-zero finite-counterexample search with non-field centers is a separate sharpness problem.

The methodological conclusion for BD-56 is therefore positive but conditional: **the Beidar--Fong idea extends to arbitrary polynomials whenever one can polarize a maximal visible multidegree to a multilinear polynomial with a unit coefficient and the image (or domain) is \(2D\)-free; it does not simply extend with the old \(2m\) bound or without characteristic hypotheses.** The examples above show the three precise places where the extension stops: prime-characteristic collapse of a proper polynomial on a field, disappearance of the top term leaving only a linear function, and a scalar condition tied to total degree rather than variable count.


## References

* M. Brešar, M. A. Chebotar, W. S. Martindale III, *Functional Identities*, Birkhäuser, 2007; Section 6.5, Theorems 6.30 and 6.32, Corollary 4.14, p. 188.
* K. I. Beidar, Y. Fong, *On additive isomorphisms of prime rings preserving polynomials*, J. Algebra 217 (1999), 650--667.
* D. Benković, D. Eremita, *Characterizing left centralizers by their action on a polynomial*, Publ. Math. Debrecen 64 (2004), 343--351, Zbl 1076.16021, doi:10.5486/pmd.2004.2890.
