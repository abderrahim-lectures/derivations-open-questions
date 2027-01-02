# Zero-Jordan-product preservers on finite chain rings and truncated polynomial rings

## 1. Definitions and scope

Let \(A,B\) be associative rings (not necessarily commutative or unital unless explicitly stated). The **Jordan product** is
\[
x\circ y=xy+yx,\qquad x,y\in A.
\]
A map \(\alpha:A\to B\) (not assumed additive or surjective) is **zero-Jordan-product preserving** if
\[
x\circ y=0\ \Longrightarrow\ \alpha(x)\circ\alpha(y)=0\qquad(x,y\in A). \tag{1.1}
\]
In characteristic \(2\), \(x\circ y=[x,y]=xy-yx\), so (1.1) is preservation of commuting pairs. In a commutative ring, \(x\circ y=2xy\): if \(2\) is invertible, (1.1) is **zero-product preservation**; if \(2=0\), then \(x\circ y=0\) for **all** \(x,y\).

The known Chebotar–Ke–Lee–Zhang theorem (Theorem 7.20 / Corollary 7.21 of Brešar's *Functional Identities*) says that for \(B=M_n(R)\), \(n\ge 4\), \(R\) unital with \(1/2\), a surjective additive zero-Jordan-product preserver is \(\lambda\sigma\) with \(\lambda\) central and \(\sigma\) a Jordan homomorphism. That theorem is specifically about full matrix rings and its codomain/image hypotheses. The present paper classifies an entirely different, commutative, local family completely, where the standard form fails in an explicit and quantifiable way.

### 1.1 Finite chain rings

A **finite chain ring** is a finite commutative local ring \(R\) whose maximal ideal \(\mathfrak m\) is principal, say \(\mathfrak m=(\pi)\). Thus there is a least integer \(n\ge 1\) with \(\pi^n=0\); \(\pi^{n-1}\ne0\). Every element of \(R\) is either \(0\) or of the form \(\pi^i u\) with \(0\le i<n\) and \(u\in R^\times\). (For a field, \(n=1\), \(\mathfrak m=(0)\), and we use \(\pi=0\).) The residue field \(k=R/\mathfrak m\) has finite size \(q\).

Define the **valuation** \(v:R\to\{0,\ldots,n-1\}\cup\{\infty\}\) by
\[
v(0)=\infty,\qquad v(\pi^i u)=i\quad(u\in R^\times).
\]
Then for \(x,y\in R\),
\[
xy=0\iff v(x)+v(y)\ge n,\qquad
\text{and if }v(x)+v(y)<n\text{ then }v(xy)=v(x)+v(y). \tag{1.2}
\]
The **layers** are \(L_i(R)=\{x\in R:v(x)=i\}\) for \(0\le i<n\), with
\[
|L_i(R)|=q^{\,n-i}-q^{\,n-i-1}=q^{\,n-i-1}(q-1). \tag{1.3}
\]
The basic examples are
\[
R=F_q[t]/(t^n),\qquad R=\mathbb Z/p^n,\qquad R=\mathrm{GR}(p^r,m)\text{ Galois rings},
\]
and more generally quotients \(\mathcal O/\varpi^n\) of discrete valuation rings. A finite commutative local ring with principal maximal ideal has all these properties; this is the standard structure of finite chain rings.

### 1.2 The Jordan threshold

Let \(e(R)=v(2)\in\{0,\ldots,n-1,\infty\}\), where \(e=\infty\) means \(2=0\) in \(R\). Put
\[
N(R):=\begin{cases}
0,&2=0\text{ in }R,\\
n-v(2),&2\ne0\text{ in }R.
\end{cases} \tag{1.4}
\]
Then \(0\le N(R)\le n\).

**Lemma 1 (threshold lemma).** For all \(x,y\in R\),
\[
x\circ y=0\iff v(x)+v(y)\ge N(R), \tag{1.5}
\]
with the convention \(\infty+c=\infty\).

*Proof.* \(x\circ y=2xy\). If \(2=0\), both sides hold for all pairs and \(N=0\). If \(2\ne0\), then \(2xy=0\) iff \(v(2)+v(x)+v(y)\ge n\) by (1.2), i.e. \(v(x)+v(y)\ge n-v(2)=N\). \(\square\)

Examples:

| \(R\) | \(n\) | \(v(2)\) | \(N(R)\) | zero Jordan condition |
|---|---:|---:|---:|---|
| \(F_q[t]/(t^n)\), \(p=\operatorname{char}k\ne2\) | \(n\) | \(0\) | \(n\) | \(xy=0\) |
| \(F_q[t]/(t^n)\), \(q=2^r\) | \(n\) | \(\infty\) | \(0\) | all pairs |
| \(\mathbb Z/p^n\), \(p\) odd | \(n\) | \(0\) | \(n\) | \(xy=0\) |
| \(\mathbb Z/2^n\), \(n\ge2\) | \(n\) | \(1\) | \(n-1\) | \(v(x)+v(y)\ge n-1\) |
| field \(F_q\), \(q\) odd | \(1\) | \(0\) | \(1\) | \(x=0\) or \(y=0\) |

For a ramified example with \(e>1\): \(R=\mathbb Z[x]/(x^2-2,x^{2k})\) is a finite chain ring with \(\pi=x\), \(n=2k\), \(v(2)=2\), and \(N=2k-2\) (\(k\ge2\)). This shows that \(N<n\) is not confined to \(e=1\).

---

## 2. Arbitrary maps between finite chain rings

Let \(R,S\) be finite chain rings with parameters \((n_R,N_R)\) and \((n_S,N_S)\) (see (1.4)). For a function \(f:R\to S\), set
\[
c:=v_S(f(0))\in\{0,\ldots,n_S-1,\infty\},
\]
and for \(0\le i<n_R\),
\[
s_i:=\min_{x\in L_i(R)} v_S(f(x))\in\{0,\ldots,n_S-1,\infty\}. \tag{2.1}
\]
(The minimum exists because \(L_i(R)\) is finite and nonempty; if \(f\) maps all of \(L_i(R)\) to \(0\), then \(s_i=\infty\).)

**Theorem 1 (arbitrary maps).** Let \(f:R\to S\) be any function.

1. If \(N_S=0\) (equivalently \(2=0\) in \(S\)), then \(f\) always preserves zero Jordan products.
2. If \(N_R=0\) and \(N_S>0\), then \(f\) preserves zero Jordan products iff
   \[
   2\min_{x\in R}v_S(f(x))\ge N_S. \tag{2.2}
   \]
   Equivalently, \(f(R)\) is contained in a totally zero-Jordan subset of \(S\).
3. Suppose \(N_R>0\) and \(N_S>0\). Then \(f\) preserves zero Jordan products iff:
   \[
   c+v_S(f(y))\ge N_S\quad\text{for every }y\in R, \tag{2.3}
   \]
   and
   \[
   s_i+s_j\ge N_S\qquad\text{for all }0\le i,j<n_R\text{ with }i+j\ge N_R. \tag{2.4}
   \]
   Condition (2.3) is equivalent to \(2c\ge N_S\) and \(c+s_i\ge N_S\) for every \(i\).

*Proof.* By Lemma 1, \(x\circ y=0\) in \(R\) iff \(v_R(x)+v_R(y)\ge N_R\), and the same with \(N_S\) in \(S\). Thus \(f\) preserves (1.1) iff
\[
v_R(x)+v_R(y)\ge N_R\ \Longrightarrow\ v_S(f(x))+v_S(f(y))\ge N_S. \tag{2.5}
\]
(1) is immediate because the right side of (2.5) is always true when \(N_S=0\).

(2) If \(N_R=0\), the left side holds for all \(x,y\), so (2.5) says \(v_S(f(x))+v_S(f(y))\ge N_S\) for all \(x,y\). Taking the minimum valuation \(m_0=\min_{x\in R}v_S(f(x))\), this is equivalent to \(2m_0\ge N_S\). Note that \(x=0,y=0\) is included.

(3) Necessity: taking \(y=0\) in (2.5) (and noting \(v_R(x)+v_R(0)=\infty\ge N_R\)) gives \(c+v_S(f(x))\ge N_S\) for every \(x\in R\), which is (2.3). If \(i+j\ge N_R\), choose \(x_i\in L_i(R)\) and \(x_j\in L_j(R)\) attaining the minima \(s_i,s_j\); if either \(s\) is \(\infty\), the corresponding value is \(0\) and the inequality is automatic; otherwise \(v_R(x_i)+v_R(x_j)\ge i+j\ge N_R\), so \(x_i\circ x_j=0\) and hence \(v_S(f(x_i))+v_S(f(x_j))\ge N_S\), i.e. \(s_i+s_j\ge N_S\). Sufficiency: if \(x,y\in R\) and \(v_R(x)+v_R(y)\ge N_R\), then either one is zero (and (2.3) applies, with the value \(\infty\) if both are zero) or \(x\in L_i(R),y\in L_j(R)\) with \(i+j\ge N_R\). Then \(v_S(f(x))\ge s_i\), \(v_S(f(y))\ge s_j\), and (2.4) gives the desired inequality. \(\square\)

### 2.1 Enumeration of arbitrary maps

The minima criterion also gives an exact finite sum for the number of preservers. For \(t\in\{0,\ldots,n_S-1\}\), put
\[
M_S(t):=q_S^{\,n_S-t}-q_S^{\,n_S-t-1}=|L_t(S)|,\qquad M_S(\infty):=1.
\]
The number of functions from a layer of size \(L\) to \(S\) whose images have minimum valuation exactly \(s\) is
\[
\Phi_S(L,s):=\begin{cases}
(q_S^{\,n_S-s})^L-(q_S^{\,n_S-s-1})^L,&0\le s<n_S,\\
1,&s=\infty.
\end{cases} \tag{2.6}
\]
For \(c\in\{0,\ldots,n_S-1,\infty\}\), the number of choices for \(f(0)\) with value \(c\) is \(M_S(c)\). Hence for \(N_R,N_S>0\),
\[
\#\{f:R\to S:\ f\text{ preserves zero Jordan}\}
=
\sum_{\substack{c,s_0,\ldots,s_{n_R-1}\in\{0,\ldots,n_S-1,\infty\}\\
c+c\ge N_S,\ c+s_i\ge N_S\ \forall i\\
s_i+s_j\ge N_S\ \forall i,j:\ i+j\ge N_R}}
M_S(c)\prod_{i=0}^{n_R-1}\Phi_S\bigl(|L_i(R)|,s_i\bigr). \tag{2.7}
\]
If \(N_R=0,N_S>0\), the count is
\[
\left(q_S^{\,n_S-\lceil N_S/2\rceil}\right)^{|R|}, \tag{2.8}
\]
and if \(N_S=0\) it is \(|S|^{|R|}\).

For example, (2.7) gives \(64\) arbitrary preservers \(R\to R\) for \(R=\mathbb Z/4\) (out of \(256\) functions), \(4{,}796{,}091\) for \(R=\mathbb Z/9\) or \(F_3[t]/(t^2)\) (out of \(9^9=387{,}420{,}489\)), and \(311{,}296\) for \(\mathbb Z/8\) (out of \(16{,}777{,}216\)). The \(\mathbb Z/4\) value and the assertion that all \(256\) functions on \(F_2[t]/(t^2)\) preserve were checked by exhaustive enumeration; the remaining values were computed from (2.7) (see `verify.py` and `verify_output.txt`).

Notice that the zero-Jordan graph of a finite chain ring depends only on the triple \((q,n,N)\): the layers have sizes determined by \(q,n\), and adjacency of layers only by \(N\). Hence arbitrary-map counts are identical for \(\mathbb Z/9\) and \(F_3[t]/(t^2)\) (both \(q=3,n=2,N=2\)), although their additive structures—and therefore their additive-preserver counts—are completely different: all \(9\) additive self-homs of \(\mathbb Z/9\) preserve, while only \(27\) of the \(81\) \(F_3\)-linear self-maps of \(F_3[t]/(t^2)\) preserve.

### 2.2 Surjective arbitrary self-maps: graph automorphisms

For \(R=S\) finite chain ring with \(N=N(R)>0\), put
\[
U:=U_R=\{x\in R:v(x)\ge N\}=\mathfrak m^N,
\]
which includes \(0\) and has size \(q^{n-N}\). (For \(N=0\), take \(U=R\).)

**Corollary 1 (bijective arbitrary preservers).** A bijection \(f:R\to R\) preserves zero Jordan products iff
\[
f(L_i(R))=L_i(R)\quad(0\le i<N),\qquad f(U_R)=U_R. \tag{2.9}
\]
The elements of \(U_R\) may be permuted arbitrarily among themselves. Consequently
\[
|\operatorname{Aut}_{\text{Jordan0}}(R)|
=\left(\prod_{i=0}^{N-1}|L_i(R)|!\right)\cdot |U_R|!
=\left(\prod_{i=0}^{N-1}\bigl(q^{\,n-i}-q^{\,n-i-1}\bigr)!\right)(q^{\,n-N})! \tag{2.10}
\]
(empty product when \(N=0\); then the count is \((q^n)!\)).

*Proof.* A bijection preserving the symmetric relation in (1.5) forward maps the set of zero-Jordan pairs into itself; since the relation is finite and the map is bijective on pairs, it preserves the relation in both directions, so it preserves the degree
\[
d(x):=|\{y\in R:v(x)+v(y)\ge N\}|.
\]
For \(x\in L_i(R)\) with \(i<N\), this count is
\[
d(x)=|\{y:v(y)\ge N-i\}|=|\mathfrak m^{N-i}|=q^{\,n-(N-i)}=q^{\,n-N+i},
\]
whereas for \(x\in U_R\) (including \(x=0\)) one has \(d(x)=q^n\). Since \(N>0\), the numbers \(q^{n-N+i}\) for \(0\le i<N\) are pairwise distinct and strictly less than \(q^n\). Hence any bijection preserving zero Jordan products preserves each \(L_i(R)\), \(i<N\), and also \(U_R\). Conversely, if (2.9) holds, then for \(x,y\) with neither in \(U_R\) we have \(v(x)=i, v(y)=j<N\) and \(x\circ y=0\iff i+j\ge N\iff f(x)\circ f(y)=0\); if one of \(x,y\) lies in \(U_R\), both the original and image pairs have valuation sum \(\ge N\), so both are zero. The count (2.10) is immediate. \(\square\)

For \(N=n\) (zero-product case), \(U_R=\{0\}\), and Corollary 1 simply says that arbitrary bijections may permute each nonzero valuation layer independently; there are \(\prod_{i=0}^{n-1}|L_i(R)|!\) such maps, vastly more than ring automorphisms. For example, on \(R=F_3[t]/(t^2)\) (\(n=2,N=2,q=3\)) the number is \(6!\cdot2!=1440\), whereas only \(12\) of these (see Theorem 3) are additive.

Explicit wild examples:
* On \(R=F_3[t]/(t^2)\), the bijection fixing \(0,t,2t\) and all elements of \(L_0(R)\) except swapping \(1\) and \(1+t\) preserves zero Jordan products by Corollary 1, but is not additive: \(f(1)+f(t)=(1+t)+t=1+2t\ne1=f(1+t)\).
* On \(R=\mathbb Z/4\), where \(N=1\), \(U=\{0,2\}\) and \(L_0=\{1,3\}\). Swapping \(0\) and \(2\) and fixing \(1,3\) preserves zero Jordan products (indeed pairs involving an even element are zero and map to pairs involving an even element), but is not additive because \(f(0)=2\ne0\).

In characteristic \(2\), if both source and target are chain rings with \(2=0\), then \(N_R=N_S=0\), and **every** function is a zero-Jordan-product preserver. If only the source has \(2=0\), (2.2) says that the image must be a zero-Jordan clique in the target; this is not automatic when the target has \(N_S>0\).

---

## 3. Additive maps between finite chain rings

For a finite chain ring \(R\), let \(I_i(R)=\mathfrak m^i=\{x\in R:v(x)\ge i\}\) for \(0\le i\le n_R\), with \(I_{n_R}=\{0\}\).

**Theorem 2 (additive maps).** Let \(f:R\to S\) be an additive group homomorphism. For \(0\le i<n_R\), put
\[
a_i:=\min_{x\in I_i(R)}v_S(f(x))\in\{0,\ldots,n_S-1,\infty\}. \tag{3.1}
\]
Then \(f\) preserves zero Jordan products iff
\[
a_i+a_j\ge N_S\qquad\text{for all }0\le i,j<n_R\text{ with }i+j\ge N_R. \tag{3.2}
\]
In particular, when \(N_S=0\) every additive map preserves, and when \(N_R=0\) condition (3.2) reduces to \(2a_0\ge N_S\).

*Proof.* Because \(f\) is additive, \(f(0)=0\). Sufficiency: if \(x,y\in R\) with \(v_R(x)+v_R(y)\ge N_R\), then \(x\in I_i(R), y\in I_j(R)\) for \(i=v_R(x)\), \(j=v_R(y)\) (with \(i=\infty\) if \(x=0\); then use \(f(0)=0\)); in the nonzero case \(i+j\ge N_R\), and \(v_S(f(x))\ge a_i, v_S(f(y))\ge a_j\), so (3.2) yields \(v_S(f(x))+v_S(f(y))\ge N_S\), hence \(f(x)\circ f(y)=0\). Necessity: if \(i+j\ge N_R\), choose \(x_i\in I_i(R)\) and \(x_j\in I_j(R)\) attaining \(a_i,a_j\) when these are finite. Then \(v_R(x_i)+v_R(x_j)\ge i+j\ge N_R\), so \(x_i\circ x_j=0\), and preservation gives \(a_i+a_j\ge N_S\) (the case \(a_i=\infty\) or \(a_j=\infty\) is trivial). \(\square\)

### 3.1 The explicit column criterion on \(F_p[t]/(t^n)\)

Let \(R=F_p[t]/(t^n)\), \(S=F_p[t]/(t^m)\), \(p\) prime (so additive maps are \(F_p\)-linear). Write \(\alpha(t^j)=w_j\in S\) for \(j=0,\ldots,n-1\), and let \(w_j=v_S(\alpha(t^j))\) (with \(w_j=\infty\) for \(\alpha(t^j)=0\)). Since \(I_i(R)=\operatorname{span}_{F_p}\{t^i,\ldots,t^{n-1}\}\), one has
\[
a_i=\min_{j\ge i} w_j. \tag{3.3}
\]
Thus (3.2) becomes the following exact criterion:
\[
\boxed{\ \alpha\text{ preserves zero Jordan }\iff
\min_{r\ge i}w_r+\min_{s\ge j}w_s\ge N_S
\quad\text{whenever }i+j\ge N_R.\ } \tag{3.4}
\]
Here \(N_R=n,N_S=m\) if \(p\) is odd, and \(N_R=N_S=0\) if \(p=2\).

Condition (3.4) also yields an exact finite enumeration formula: the number of vectors in \(S\) of valuation \(w<m\) is \(p^{m-w}-p^{m-w-1}\), and there is one zero vector of valuation \(\infty\); hence the number of additive preservers is
\[
\sum_{\substack{w_0,\ldots,w_{n-1}\in\{0,\ldots,m-1,\infty\}\\
\min_{r\ge i}w_r+\min_{s\ge j}w_s\ge N_S\ \forall i+j\ge N_R}}
\prod_{j=0}^{n-1}\left(\begin{cases}
p^{m-w_j}-p^{m-w_j-1},&w_j<\infty,\\
1,&w_j=\infty.
\end{cases}\right) \tag{3.5}
\]
For \(p\) odd and \(n=m\), exhaustive enumeration gives:

| \(p,n\) | all \(F_p\)-linear maps | preserving | bijective maps | bijective preserving |
|---|---:|---:|---:|---:|
| \(3,2\) | \(81\) | \(27\) | \(48\) | \(12\) |
| \(5,2\) | \(625\) | \(125\) | \(480\) | \(80\) |
| \(3,3\) | \(19{,}683\) | \(1{,}215\) | \(11{,}232\) | \(216\) |

The formula (3.5) additionally gives \(1{,}215\) for \(p=3,n=3\), \(28{,}125\) for \(p=5,n=3\), and \(137{,}781\) for \(p=3,n=4\); for \(p=2\) it gives all \(2^{nm}\) maps, in agreement with \(N_R=N_S=0\).

### 3.2 Additive bijections in odd residue characteristic

**Theorem 3 (additive bijections).** Let \(R\) be a finite chain ring with \(2\in R^\times\) (equivalently its residue field has odd characteristic, so \(N_R=n\)). Let \(\alpha:R\to R\) be a bijective additive map. Then
\[
\alpha\text{ preserves zero Jordan products}
\iff
\alpha(I_i(R))=I_i(R)\quad\text{for every }i=0,\ldots,n, \tag{3.6}
\]
equivalently \(v(\alpha(x))=v(x)\) for all \(x\in R\). In particular, every such \(\alpha\) is a filtered (upper-triangular) additive automorphism.

*Proof.* Sufficiency is immediate: preserving valuations preserves the condition \(v(x)+v(y)\ge n\) of Lemma 1. Conversely, assume \(\alpha\) is a bijective additive preserver. Since \(\alpha(R)=R\), \(a_0=\min_{x\in R}v(\alpha(x))=0\). For \(0\le i<n\), the image \(\alpha(I_i(R))\) is an additive subgroup of size \(|I_i(R)|=q^{n-i}\). If \(a_i<\infty\), it is contained in \(I_{a_i}(R)\), which has size \(q^{n-a_i}\); hence \(q^{n-i}\le q^{n-a_i}\), so
\[
a_i\le i. \tag{3.7}
\]
For \(1\le i\le n-1\), Theorem 2 with \(j=n-i\) (so \(i+j=n\)) gives \(a_i+a_{n-i}\ge n\). Together with \(a_i\le i\) and \(a_{n-i}\le n-i\), this forces \(a_i=i\) for every \(i\). Hence \(|\alpha(I_i(R))|=|I_i(R)|\) and \(\alpha(I_i(R))\subseteq I_i(R)\), so equality holds. \(\square\)

#### 3.2.1 \(R=F_q[t]/(t^n)\), \(q=p^r\), \(p\) odd

All additive maps are \(F_p\)-linear. By Theorem 3, additive bijections preserving zero Jordan products are exactly the \(F_p\)-linear automorphisms of \(R\) preserving the full flag
\[
0\subset (t^{n-1})\subset\cdots\subset(t)\subset R.
\]
In an \(F_p\)-basis adapted to this flag, they are precisely block upper-triangular matrices with \(n\) invertible \(r\times r\) diagonal blocks and arbitrary strictly upper blocks. Therefore:
\[
\#\{\text{additive bijective preservers}\}
=|\mathrm{GL}_r(p)|^n\,p^{\,r^2n(n-1)/2}. \tag{3.8}
\]
If one restricts further to \(F_q\)-linear maps, then (in the basis \(1,t,\ldots,t^{n-1}\)) they are exactly the ordinary upper-triangular matrices over \(F_q\) with nonzero diagonal entries, so
\[
\#\{F_q\text{-linear bijective preservers}\}
=(q-1)^n q^{\,n(n-1)/2}. \tag{3.9}
\]
For \(q=p\), (3.8) and (3.9) coincide and equal \((p-1)^np^{n(n-1)/2}\).

#### 3.2.2 Standard-form maps and explicit nonstandard preservers

In a commutative ring with \(2\) invertible, an additive Jordan homomorphism \(\sigma\) is a ring homomorphism: \(\sigma(x\circ y)=\sigma(x)\circ\sigma(y)\) gives \(2\sigma(xy)=2\sigma(x)\sigma(y)\), hence \(\sigma(xy)=\sigma(x)\sigma(y)\). Thus the "standard form" of the matrix theorem reads \(\alpha=\lambda\sigma\) with \(\lambda\in R\) and \(\sigma\) a ring endomorphism.

For \(R=F_q[t]/(t^n)\), \(q=p^r\) odd, \(n\ge2\):
* \(R^\times\) has \(q^{n-1}(q-1)\) elements.
* Ring automorphisms are \(\tau\in\operatorname{Gal}(F_q/F_p)\) (there are \(r\) choices) composed with \(t\mapsto g(t)\), where \(g(t)=a_1t+\cdots+a_{n-1}t^{n-1}\) and \(a_1\ne0\); there are \(r(q-1)q^{n-2}\) such automorphisms.
* If a bijective additive preserver is written \(\alpha=\lambda\sigma\) with \(\lambda\in R\) and \(\sigma\) a (not necessarily unital) Jordan homomorphism, then \(\alpha(1)\) is a unit by Theorem 3. Since \(\sigma(1)\) is an idempotent (\(\sigma(1)^2=\sigma(1)\)) and \(\lambda\sigma(1)=\alpha(1)\) is a unit in the local ring, both \(\lambda\) and \(\sigma(1)\) are units; a unit idempotent is \(1\), so \(\sigma(1)=1\), \(\lambda=\alpha(1)\), and \(\sigma=\lambda^{-1}\alpha\) is a unital ring automorphism. Thus the number of bijective standard maps \(\lambda\sigma\) is exactly
\[
r(q-1)^2 q^{\,2n-3}\qquad(n\ge2), \tag{3.10}
\]
and \(r(q-1)\) for \(n=1\).

For \(q=p\) (prime field, \(r=1\)), comparison of (3.9) and (3.10) gives for \(n\ge2\):
\[
\frac{\#\{\text{all additive bijective preservers}\}}{\#\{\text{standard maps}\}}
=(p-1)^{n-2}p^{\,(n-2)(n-3)/2}. \tag{3.11}
\]
This ratio is \(1\) for \(n=2\), and is \(>1\) for every \(n\ge3\) (already equal to \(p-1\) for \(n=3\)). Thus, for prime-field coefficient rings \(F_p\), nonstandard additive bijective preservers exist exactly from \(n=3\) onward. (For proper finite fields \(F_q\), nonstandard additive bijections already occur at \(n=1\), because every invertible \(F_p\)-linear map of \(F_q\) preserves the trivial zero-product relation of a field, whereas standard maps are only scalar multiples of field automorphisms.)

**Explicit smallest example.** Let \(R=F_3[t]/(t^3)\) and define the \(F_3\)-linear bijection
\[
\alpha(a+bt+ct^2)=a+bt+2ct^2\qquad(a,b,c\in F_3). \tag{3.12}
\]
It is upper triangular with diagonal \((1,1,2)\) in the basis \(1,t,t^2\), so it preserves valuations and hence zero Jordan products. It is surjective and additive. It is not of the form \(\lambda\sigma\) with \(\lambda\in R\) and \(\sigma\) a Jordan homomorphism: if \(\alpha=\lambda\sigma\), then \(\alpha(1)=1=\lambda\sigma(1)\). Since \(\sigma(1)\) is an idempotent in the local ring \(R\), \(\sigma(1)\in\{0,1\}\); \(\sigma(1)=0\) would give \(\alpha(1)=0\), so \(\sigma(1)=1\) and \(\lambda=1\). Hence \(\sigma=\alpha\) would have to be a ring homomorphism, but
\[
\alpha(t^2)=2t^2\ne t^2=\alpha(t)^2.
\]
So \(\alpha\) is an explicit additive, bijective, non-standard zero-Jordan-product preserver on a finite commutative local algebra with \(1/2\). (For \(p=3,n=3\), (3.9) gives \(216\) bijective additive preservers and (3.10) gives \(108\) standard maps; \(\alpha\) is one of the \(108\) nonstandard ones.)

#### 3.2.3 \(R=\mathbb Z/p^n\), \(p\) odd

Every additive self-map of \(\mathbb Z/p^n\) is multiplication by some \(c\in\mathbb Z/p^n\); it is bijective iff \(c\) is a unit. Multiplication by a unit preserves valuations, so by Theorem 3 every additive bijection preserves zero Jordan products. There are \(\varphi(p^n)=p^{n-1}(p-1)\) of them, and all are standard maps \(\lambda\cdot\mathrm{id}\) with \(\lambda=c\). In contrast to truncated polynomial rings, all additive self-homs are preservers; see Proposition 1 below.

For \(R=\mathbb Z/2^n\) with \(n\ge2\), one has \(v(2)=1\) and hence \(N=n-1\). The threshold theorem and Theorems 1–2 still apply. For instance, all additive maps \(\mathbb Z/2^n\to\mathbb Z/2^n\) are multiplication by \(c\), and all of them preserve the relation \(v(x)+v(y)\ge n-1\), as Proposition 1 shows. (For a general mixed-characteristic chain ring with residue characteristic \(2\), \(N=n-v(2)\) need not equal \(n-1\); e.g. the ramified example \(\mathbb Z[x]/(x^2-2,x^{2k})\) above has \(v(2)=2\) and \(N=n-2=2k-2\).)

### 3.3 Additive homomorphisms between cyclic \(p\)-power rings

**Proposition 1.** Let \(p\) be prime and \(n,m\ge1\). Every additive group homomorphism
\[
f:\mathbb Z/p^n\longrightarrow\mathbb Z/p^m
\]
preserves zero Jordan products.

*Proof.* Such a homomorphism has the form \(f(x)=cx\pmod{p^m}\), where \(c\in\mathbb Z/p^m\) satisfies \(p^nc\equiv0\pmod{p^m}\). The zero map is trivial. Otherwise let \(t=v_p(c)<m\); the condition \(p^n c\equiv0\pmod{p^m}\) is equivalent to \(t+n\ge m\), hence \(t\ge\max(0,m-n)\) when \(m>n\). Let \(N_n:=0\) if \(2\equiv0\pmod{p^n}\) (this occurs only for \(p=2,n=1\)), and \(N_n:=n-v_p(2)\) otherwise; define \(N_m\) similarly. If \(v_p(x)+v_p(y)\ge N_n\), then either one of \(f(x),f(y)\) is zero, or
\[
v_p(f(x))+v_p(f(y))\ge 2t+v_p(x)+v_p(y)\ge 2t+N_n.
\]
For \(p\) odd, \(e_n=e_m=0\), \(N_n=n,N_m=m\): if \(m\le n\) then \(2t+n\ge n\ge m\), and if \(m>n\) then \(2t+n\ge2(m-n)+n=2m-n\ge m\). For \(p=2\) and \(n,m\ge2\), \(N_n=n-1,N_m=m-1\): similarly \(2t+n-1\ge m-1\). The boundary cases are also immediate: if \(m=1\), the target is a field (or \(\mathbb Z/2\)); for odd \(p\) its only zero-Jordan pairs have one entry zero, and for \(p=2\) all pairs are zero, while additive maps send \(0\) to \(0\); if \(n=1\), the source is a field (or \(\mathbb Z/2\)); for odd \(p\) zero-Jordan pairs have one entry zero, and for \(p=2\) an additive map into \(\mathbb Z/2^m\) is either zero or has image \(\{0,2^{m-1}\}\), whose two elements have valuation sum \(2(m-1)\ge m-1\). Thus \(v_p(f(x))+v_p(f(y))\ge N_m\), which is the zero-Jordan condition in \(\mathbb Z/p^m\). \(\square\)

---

## 4. Applications and contrast with the matrix theorem

1. **Exact classification in a non-matrix family.** Theorems 1–3 give complete necessary and sufficient descriptions of all arbitrary maps, all additive maps, and all bijective additive maps on finite chain rings in terms of the valuation filtration. In particular, for \(F_p[t]/(t^n)\) (\(p\) odd, \(n\ge3\)) the naïve "scalar times Jordan homomorphism" normal form fails, and the correct normal form is a filtered/upper-triangular additive automorphism.

2. **Characteristic \(2\).** If \(2=0\) in a commutative target \(S\), then \(N_S=0\) and every map into \(S\) is a zero-Jordan-product preserver. If \(2=0\) in the source \(R\) but \(N_S>0\), the source relation is universal, so a map is a preserver exactly when its image is totally zero-Jordan in \(S\), i.e. (2.2). Thus the problem becomes trivial for commutative char-2 source and target, and becomes an image-clique problem for char-2 source and odd target. Rings with \(2\ne0\) but \(2\) not invertible have \(N=n-v(2)\in\{1,\ldots,n-1\}\); e.g. \(N=n-1\) when \(v(2)=1\) (such as \(\mathbb Z/4\) and \(\mathbb Z/2^n\)), while the ramified example \(\mathbb Z[x]/(x^2-2,x^{2k})\) has \(v(2)=2\) and \(N=n-2\). The threshold theorems are not vacuous in these cases (e.g. \(64\) arbitrary preservers \(\mathbb Z/4\to\mathbb Z/4\), and all additive maps \(\mathbb Z/2^n\to\mathbb Z/2^m\) preserve).

3. **Modular cyclic \(p\)-group algebras.** For an odd prime \(p\) and \(\ell\ge1\),
   \[
   F_p[C_{p^\ell}]\cong F_p[x]/(x^{p^\ell}),
   \]
   so all the results above apply verbatim to group algebras of cyclic \(p\)-groups in odd characteristic. In characteristic \(2\), \(F_2[C_{2^\ell}]\cong F_2[x]/(x^{2^\ell})\) is commutative of characteristic \(2\), so every map into it is a preserver.

4. **Failure of standard form is not a small-list accident.** For \(F_p[t]/(t^3)\), \(p\) odd, there are \((p-1)^3p^3\) additive bijective preservers but only \((p-1)^2p^3\) standard ones; the explicit map (3.12) is the case \(p=3\). This shows that the hypotheses "full matrix ring / 4-free image / simple-like structure" in Theorem 7.20 cannot simply be dropped for arbitrary local algebras with \(1/2\).

5. **Relation to the known theorem.** The present results neither contradict nor prove Corollary 7.21: they concern a different algebra family (commutative local principal ideal rings). They show precisely why a broad classification of all associative algebras must include filtered additive maps and wild arbitrary maps, not just \(\lambda\sigma\).

---

## 5. What is not covered / limits

* Non-principal local Artinian rings, e.g. \(F[x,y]/(x,y)^3\), are not covered: their zero-product relation is not a single valuation threshold, and classification is left open here.
* Infinite chain rings \(\mathcal O/\varpi^n\) with infinite residue field are covered by Theorem 1 (minima still exist since valuations lie in a finite set of layers) and by the additive criterion Theorem 2, but the cardinality-based bijection theorem Theorem 3 is stated for finite chain rings; for an \(F\)-linear bijective map on \(F[t]/(t^n)\) over any field \(F\) of characteristic \(\ne2\), the upper-triangular normal form follows by the same dimension argument.
* For mixed characteristic/ramified chain rings with \(N<n\), Theorems 1 and 2 still give necessary and sufficient criteria (in terms of layer/image minima), and Proposition 1 settles all \(Z/p^n\); a finer structural classification of all additive bijections in the general \(N<n\) case is not pursued here.
* We do not claim literature novelty of the elementary threshold observation; the theorems and explicit counts were derived and checked here. The local supplied sources contain no treatment of truncated polynomial or chain rings in this zero-Jordan setting.

---

## 6. Exact verification

All exact checks are in `verify.py`; the captured output is in `verify_output.txt`. No floating point or randomized computation is used. The script verifies, among other things:

1. The threshold identity \(x\circ y=0\iff v(x)+v(y)\ge N\) exhaustively for \(\mathbb Z/2,\mathbb Z/4,\mathbb Z/8,\mathbb Z/9,\mathbb Z/25,\mathbb Z/27,\mathbb Z/125\), \(F_2[t]/(t^2),F_2[t]/(t^3),F_3[t]/(t^2),F_3[t]/(t^3),F_5[t]/(t^2),F_5[t]/(t^3)\).
2. The arbitrary-map criterion Theorem 1 against brute force over all functions on the tested \(4\)-element rings \(\mathbb Z/4\) and \(F_2[t]/(t^2)\) (for \(\mathbb Z/4\to\mathbb Z/4\), \(64\) of \(256\) functions preserve; for \(F_2[t]/(t^2)\) all \(256\) do), plus mixed pairs \(\mathbb Z/2\leftrightarrow\mathbb Z/4\) and \(F_2[t]/(t^2)\leftrightarrow F_2\).
3. The additive criterion Theorem 2 against exhaustive enumeration of all \(F_p\)-linear maps for \(F_3[t]/(t^2),F_3[t]/(t^3),F_5[t]/(t^2)\) and maps between different \(n,m\); counts include \(27,1215,125\) and bijective counts \(12,216,80\), matching (3.8)–(3.9).
4. Exhaustive graph-automorphism counts from Corollary 1 via degree classes: \(\mathbb Z/4\) gives \(4\), \(F_3[t]/(t^2)\) gives \(1440\), char-2 rings give all bijections. In addition, the C program `verify_aut_f3t2.c` (fixed next-permutation bound; also compiled and run under AddressSanitizer/UBSan without diagnostics) checks all \(9!=362{,}880\) permutations of \(F_3[t]/(t^2)\) directly and finds exactly \(1440\) preserving bijections (`aut_f3t2_output.txt`).
5. The explicit nonstandard map (3.12) on \(F_3[t]/(t^3)\): checked on all \(27^2=729\) pairs, checked bijective and nonmultiplicative at \((t,t)\); its class is shown to be outside the \(108\) standard maps, while the total number of bijective additive preservers is \(216\).
6. The enumeration formulas (2.7) and (3.5) against the exhaustive and computed counts.
