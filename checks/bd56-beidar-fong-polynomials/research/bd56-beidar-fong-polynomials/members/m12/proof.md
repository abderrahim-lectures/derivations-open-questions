# BD-56: polarization of one-variable polynomial map identities

**Status: PROVED #5 for the scoped one-variable reduction and exact counterexamples.** Gate: `PROVED #5. The argument was read only by the model that wrote it.` Self-read and exact-compute checks passed. Independent model review was not assigned; Lean was not started because no Lean statement was supplied. A Ceramic search returned no results, and no external mathematical facts are used. Section 9 states the open extensions and limits.

## 1. Scope and definitions

This file proves a precise reduction for **one-variable** polynomials with central coefficients. No properness hypothesis is used. The reduction covers additive f-homomorphisms and the natural occurrence-wise extension of f-derivations. It does not by itself classify the resulting maps.

Let Q be a unital associative ring, let S be a subring of Q, and let

\[
f(X)=\sum_{k=0}^{n}c_kX^k,\qquad c_k\in Z(Q),
\]

with every c_k contained in S. Assume c_0=0 until the remark at the end of Section 3. For k≥1 define the homogeneous multilinear polarization

\[
P_k(x_1,\ldots,x_k)=c_k\sum_{\sigma\in S_k}
 x_{\sigma(1)}\cdots x_{\sigma(k)} .
\]

For an additive map α:S→Q, the original one-variable f-homomorphism identity is

\[
\alpha(f(x))=f(\alpha(x))\qquad(x\in S). \tag{H_f}
\]

For k≥1, its polarized identity is

\[
\alpha(P_k(x_1,\ldots,x_k))
 =P_k(\alpha(x_1),\ldots,\alpha(x_k)). \tag{H_k}
\]

For an additive map δ:S→Q, we use the occurrence-wise f-derivation identity

\[
\delta(f(x))=\sum_{k=1}^{n}c_k\sum_{j=0}^{k-1}
 x^j\delta(x)x^{k-1-j}\qquad(x\in S). \tag{J_f}
\]

This is the natural non-multilinear extension of book equation (6.37): every occurrence of X in every monomial is differentiated once. Its polarized identity is

\[
\delta(P_k(x_1,\ldots,x_k))
 =\sum_{i=1}^{k}P_k(x_1,\ldots,x_{i-1},\delta(x_i),x_{i+1},\ldots,x_k). \tag{J_k}
\]

Thus H_k and J_k are exactly the usual multilinear f-homomorphism and f-derivation identities for P_k.

## 2. Finite-difference lemma

For a function F on S and increments x_1,\ldots,x_r∈S, put

\[
(\Delta_{x_1}\cdots\Delta_{x_r}F)(0)
 =\sum_{\varepsilon\in\{0,1\}^r}(-1)^{r-|\varepsilon|}
 F(\varepsilon_1x_1+\cdots+\varepsilon_rx_r).
\]

Define the noncommutative word sum

\[
W_{k,r}(x_1,\ldots,x_r)=
\sum_{\varepsilon\in\{0,1\}^r}(-1)^{r-|\varepsilon|}
 (\varepsilon_1x_1+\cdots+\varepsilon_rx_r)^k .
\]

Expanding into words and performing the signed sum over each ε_i separately gives the following exact combinatorial statement:

* W_{k,r} is the sum of all length-k words in which **every** increment x_i occurs at least once; every such word has coefficient 1.
* Consequently W_{k,r}=0 for k<r.
* W_{r,r}=∑_{σ∈S_r}x_{σ(1)}⋯x_{σ(r)}.

Indeed, a letter occurring zero times contributes the signed factor -1+1=0; a letter occurring at least once contributes only its ε_i=1 term, with coefficient 1.

For the derivation calculation, let V_{k,r} be the analogous sum of length-k words with one distinguished position, where every increment occurs at least once in the whole word and the distinguished occurrence is replaced by δ of its increment. The same signed-sum argument gives V_{k,r}=0 for k<r. Also V_{r,r} is precisely

\[
\sum_{i=1}^{r}\sum_{\sigma\in S_r}
 y^{(i,\sigma)}_1\cdots y^{(i,\sigma)}_r,
\qquad
 y^{(i,\sigma)}_j=
 \begin{cases}
 \delta(x_i),&\sigma(j)=i,\\
 x_{\sigma(j)},&\sigma(j)\ne i.
 \end{cases}
\]

Equivalently, V_{r,r} is the sum over all permutation words and all r choices of the differentiated position.

## 3. Main reduction theorem

**Theorem.** Assume that multiplication by r! on Q is injective for every 2≤r≤n; that is, r!q=0 implies q=0. Then:

1. (H_f) holds if and only if (H_k) holds for every 1≤k≤n.
2. (J_f) holds if and only if (J_k) holds for every 1≤k≤n.

Without any factorial-cancellability hypothesis, (H_f) always implies (H_n), and (J_f) always implies (J_n).

**Proof.** Define the homogeneous defects

\[
E_k^\alpha(x)=\alpha(c_kx^k)-c_k\alpha(x)^k,
\]

\[
E_k^\delta(x)=\delta(c_kx^k)-c_k\sum_{j=0}^{k-1}x^j\delta(x)x^{k-1-j}.
\]

Additivity gives ∑_kE_k^α(x)=0 under (H_f), and ∑_kE_k^δ(x)=0 under (J_f).

Because α and δ are additive, applying the r-th finite difference at zero to E_k^α gives

\[
\alpha(c_kW_{k,r}(x_1,\ldots,x_r))
 -c_kW_{k,r}(\alpha(x_1),\ldots,\alpha(x_r)).
\]

Similarly, the finite difference of E_k^δ is

\[
\delta(c_kW_{k,r}(x_1,\ldots,x_r))-c_kV_{k,r}(x_1,\ldots,x_r).
\]

There is no need for α or δ to commute with the central coefficients c_k: those coefficients remain inside α or δ on the left and outside the word sums on the right.

We induct downwards from r=n. Suppose E_k=0 for all k>r (vacuous when r=n). Taking the r-th finite difference of ∑_kE_k=0 kills all terms with k<r by the word lemma and all terms with k>r by the induction hypothesis. What remains is precisely the polarized defect for P_r. Hence (H_r), respectively (J_r), holds. For r=n this proves the characteristic-free top-degree assertion.

Now set all x_i=x in the polarized identity. Since P_r(x,\ldots,x)=r!c_rx^r, the homomorphism case gives

\[
r!E_r^\alpha(x)=0.
\]

In the derivation case, for each differentiated position j there are exactly r! diagonal terms, all equal to x^jδ(x)x^{r-1-j}; therefore

\[
r!E_r^\delta(x)=0.
\]

The hypothesized injectivity of multiplication by r! gives E_r(x)=0 for every x. This completes the induction and proves the forward implications.

Conversely, diagonal evaluation of (H_r), respectively (J_r), gives r!E_r(x)=0. Factorial cancellability gives E_r=0 for every r, and summing the defects yields (H_f), respectively (J_f). ∎

**Constant term.** If c_0≠0, the same argument recovers all positive-degree identities. One must additionally retain α(c_0)=c_0 for a homomorphism or δ(c_0)=0 for a derivation. The original identity at x=0 already gives these conditions; they are also sufficient together with all positive-degree polarized identities.

**Exact characteristic hypothesis.** If Q is an algebra over a field K whose image lies in Z(Q), and char K=0 or char K>n, then every r! with r≤n is invertible, so the theorem applies. More generally, injectivity of multiplication by r! on Q suffices. Characteristic zero of an arbitrary unital ring alone is not enough: for example, Z×F_2 has characteristic zero but nonzero 2-torsion. One needs the stated torsion-freeness or invertibility. The maps are only assumed additive, not K-linear.

## 4. Consequence for the Beidar--Fong method

Under the theorem's hypotheses, an arbitrary one-variable f-homomorphism is in particular a P_n-homomorphism, and an occurrence-wise f-derivation is a P_n-derivation. If the image and ring satisfy the additional hypotheses of book Theorem 6.30 or 6.32, those theorems can therefore be applied to the **multilinear** polynomial P_n. The lower-degree identities H_k or J_k remain as additional constraints on the resulting standard form.

This is a reduction, not a new classification: this file does not solve those lower-degree central constraints and does not assert that every standard form satisfies them. It also does not remove any image-freeness hypothesis from the book theorems.

## 5. Exact counterexample I: prime matrix rings in characteristic 2

Let k≥2, Q=S=M_k(F_2), f(X)=X^2, and let N=e_{12}. Define

\[
\alpha(x)=\operatorname{tr}(x)N.
\]

This map is F_2-linear, hence additive. Its polarized polynomial is P_2(x,y)=xy+yx. Since trace is cyclic and the characteristic is 2,

\[
\alpha(xy+yx)=\operatorname{tr}(xy+yx)N
 =(\operatorname{tr}(xy)+\operatorname{tr}(yx))N=0.
\]

Also N^2=0, so

\[
P_2(\alpha(x),\alpha(y))
 =\operatorname{tr}(x)\operatorname{tr}(y)(N^2+N^2)=0.
\]

Thus (H_2) holds for all x,y. But e_{11}^2=e_{11} and tr(e_{11})=1, so

\[
\alpha(e_{11}^2)=N\ne0=\alpha(e_{11})^2.
\]

Hence the original square identity (H_f) fails. This works in the simple prime ring M_k(F_2) for every k≥2, including arbitrarily large k. It shows that polarization cannot recover the diagonal square identity in characteristic 2, even when the ambient matrix degree is large.

This is **not** a counterexample to book Theorem 6.30: the image α(Q)=F_2N is a one-dimensional nilpotent space and does not satisfy the theorem's image-freeness hypothesis. The example isolates the prior polarization wall.

**Derivation variant.** On Q=S=M_2(F_2), define δ(x)=x_{12}e_{21}; thus δ([[a,b],[c,d]])=b e_{21}. For f(X)=X^2, the polarized derivation identity (J_2) holds. Indeed, if y=[[e,f],[g,h]], direct expansion shows that both sides of

\[
\delta(xy+yx)=\delta(x)y+y\delta(x)+x\delta(y)+\delta(y)x
\]

equal (af+bh+be+df)e_{21}. But the original occurrence-wise square-derivation identity fails at x=e_{12}: δ(x^2)=0, while

\[
\delta(x)x+x\delta(x)=e_{21}e_{12}+e_{12}e_{21}
 =e_{22}+e_{11}\ne0.
\]

So the derivation reduction also cannot recover the diagonal identity from its polarization in characteristic 2. This is not offered as a counterexample to book Theorem 6.32; the image is again only the one-dimensional nilpotent space F_2e_{21}, and no image-freeness is claimed.

## 6. Exact counterexample II: the top-degree statement is sharp

Let Q=S=T_2(F_2), the upper-triangular 2×2 matrices. Write

\[
(a,b,d)=\begin{pmatrix}a&b\\0&d\end{pmatrix},\qquad a,b,d\in F_2,
\]

so multiplication is (a,b,d)(e,f,h)=(ae,af+bh,dh). Define the additive map

\[
\alpha(a,b,d)=(d,a,0),\qquad f(X)=X^3+X^2.
\]

Direct calculation in characteristic 2 gives

\[
x^2=(a,b(a+d),d),\qquad
x^3=(a,b(a+d+ad),d),\qquad
f(x)=(0,abd,0).
\]

Since f(x) has zero first and third coordinates, α(f(x))=0. On the other hand,

\[
\alpha(x)=(d,a,0),\qquad
\alpha(x)^2=\alpha(x)^3=(d,ad,0),
\]

so f(α(x))=0. Thus the original identity (H_f) holds. By the characteristic-free top-degree assertion in Section 3, (H_3) also holds.

The lower polarized identity (H_2) fails. Indeed, for e_{11}=(1,0,0) and e_{22}=(0,0,1),

\[
P_2(e_{11},e_{22})=e_{11}e_{22}+e_{22}e_{11}=0,
\]

whereas α(e_{11})=e_{12}, α(e_{22})=e_{11}, and

\[
P_2(\alpha(e_{11}),\alpha(e_{22}))
 =e_{12}e_{11}+e_{11}e_{12}=e_{12}\ne0.
\]

Hence the original non-multilinear identity does not imply all lower-degree polarized identities when factorial cancellability fails; the top-degree-only assertion cannot be extended downward in general.

The homogeneous defects also cancel without vanishing:

\[
E_2^\alpha(x)=E_3^\alpha(x)=(0,a(1+d),0).
\]

At x=e_{11} both equal e_{12}≠0, while their sum is zero in characteristic 2.

## 7. A minimal commutative mixed-degree example

Let Q=S=F_2[u]/(u^2), and let

\[
f(X)=X^3+X^2,\qquad \alpha(a+bu)=au\quad(a,b\in F_2).
\]

For x=a+bu, direct exact calculation in characteristic 2 gives

\[
x^2=a,\qquad x^3=a+abu,\qquad f(x)=abu.
\]

Moreover α(x)=au, so α(x)^2=α(x)^3=0. Since abu has zero scalar part, α(f(x))=α(abu)=0, while f(α(x))=0. Thus α satisfies (H_f).

The homogeneous defects are nevertheless

\[
E_2^\alpha(x)=\alpha(x^2)-\alpha(x)^2=au,
\]
\[
E_3^\alpha(x)=\alpha(x^3)-\alpha(x)^3=au.
\]

At x=1 both equal u≠0, so neither component identity holds; only their sum cancels because 2u=0. In this commutative characteristic-2 ring P_2(x,y)=2xy=0 and P_3(x,y,z)=6xyz=0, so all polarized identities are automatic. This example shows that the original non-multilinear identity need not split into homogeneous component identities when factorial cancellability fails.

## 8. Exact reproduction

From this directory run:

```bash
python3 checker.py
python3 checks/recompute.py
```

The first checker uses only Python integers and exhaustive finite enumeration. It checks all 256 pairs in M_2(F_2), checks the M_4(F_2) identity on all 256 basis pairs (sufficient by bilinearity), exhibits the square failure at e_11, checks the derivation variant on all 256 pairs and its e_12 witness, checks the triangular example on all 8 elements and all 512 top-polarization triples together with its lower-degree witness, and exhaustively checks all elements and polarization tuples in the four-element dual-number example. The second, independently written program recomputes 102 integer finite-difference/polarization cases and separately rechecks the finite counterexamples. Neither program uses randomness or floating point.

## 9. Remaining wall

The proved reduction is for one-variable polynomials and for the explicitly defined occurrence-wise derivation identity. Still open are: (i) a comparably sharp reduction for arbitrary multivariate non-multilinear polynomials with repeated variables across several arguments; (ii) the explicit lower-degree constraints on the λ,σ,μ or λ,d,μ standard forms; and (iii) classification under the book's image-freeness hypotheses in small characteristic. The matrix examples show that a polarized homomorphism or derivation identity can hold while the original diagonal identity fails; the triangular example shows that the original homomorphism identity and its top polarization can hold while a lower polarized identity fails. No analogous lower-degree derivation example is claimed. Thus small-characteristic classification cannot be obtained by diagonal polarization alone.
