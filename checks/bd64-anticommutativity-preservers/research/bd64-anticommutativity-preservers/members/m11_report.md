# BD-64: zero-Jordan-product preservers on $T_2$

## Main results

1. **Odd characteristic, complete surjective classification.** Let $F$ be a field with $\operatorname{char}F\ne2$, and let $T:T_2(F)\to T_2(F)$ be an $F$-linear surjective zero-Jordan-product preserver. Then $T=t\sigma_{P,s}$ for a nonzero scalar $t$, a nonzero scalar $s$, and a nontrivial idempotent $P$, with the explicit maps $\sigma_{P,s}$ below. Conversely, every such map is a surjective zero-Jordan-product preserver. For $F=\mathbb F_q$, $q$ odd, there are exactly $2q(q-1)^2$ such maps.
2. **Characteristic 2, a general nonstandard bijection.** For every nonzero unital commutative ring $R$ with $2R=0$, the $R$-linear bijection
   $$
   \alpha(a,b,c)=(c,b,a+b)\qquad\text{on }T_2(R)
   $$
   preserves zero Jordan products, but is not $\lambda\sigma$ for any central $\lambda$ and Jordan homomorphism $\sigma$. In fact, $\alpha(x)\circ\alpha(y)=x\circ y$ for all $x,y$.
3. **Exhaustive finite certificates.** Independent exact enumerations over $\mathbb F_2$ and $\mathbb F_3$ confirm the proofs and give all counts below. Over $\mathbb F_3$, all 24 surjective additive preservers are standard. Over $\mathbb F_2$, 20 of the 24 surjective additive preservers are nonstandard.

No novelty claim is made. The odd-characteristic argument uses the zpd theorem in the local 2021 book; the characteristic-2 example is proved directly here.

## 1. Definitions and the known theorem

For associative rings $A,B$, write $x\circ y=xy+yx$. A map $\alpha:A\to B$ is **zero Jordan product preserving** when
$$
x\circ y=0\implies \alpha(x)\circ\alpha(y)=0.
$$
This is one-way preservation; reflection of zero Jordan products is not assumed. **Additive** means $\alpha(x+y)=\alpha(x)+\alpha(y)$. An additive map $\sigma:A\to B$ is a **Jordan homomorphism** when
$$
\sigma(x\circ y)=\sigma(x)\circ\sigma(y)\qquad(x,y\in A).
$$
In characteristic different from 2 this is equivalent, for additive $\sigma$, to $\sigma(x^2)=\sigma(x)^2$. In characteristic 2 the two conditions are not equivalent, so the finite enumeration records them separately. The **standard form** means $\alpha(x)=\lambda\sigma(x)$, where $\lambda$ is central in the codomain and $\sigma$ is a Jordan homomorphism.

The local sources state:

- **Lemma 7.19** (functional-identities book, Section 7.3): if $R,Q$ are unital rings with $1/2$, $B=M_n(R)$, $n\ge3$, and $\alpha:B\to Q$ is additive and zero-Jordan-product preserving, then $\sum_i x_i\circ y_i=0$ implies $\sum_i\alpha(x_i)\circ\alpha(y_i)=0$. In particular, $\alpha$ preserves equal Jordan products.
- **Theorem 7.20:** under the same $1/2$ hypotheses, with $n\ge3$ and $B^\alpha$ a **4-free subset** of $Q$, there are central $\lambda\in Z(Q)$ and a Jordan homomorphism $\sigma:B\to Q$ such that $\alpha=\lambda\sigma$. Here 4-freeness is the functional-identity condition in Definition 3.5 of Brešar's 2023 survey: every fundamental functional identity (3.1), with at most four functions on either side, and every identity (3.2), with at most three on either side, has only the standard solution (3.3).
- **Corollary 7.21:** if $R$ is unital with $1/2$, $n\ge4$, and $\alpha:M_n(R)\to M_n(R)$ is surjective, additive, and zero-Jordan-product preserving, then $\alpha=\lambda\sigma$ with $\lambda\in Z(M_n(R))$ and $\sigma$ a Jordan endomorphism.

These results do not apply to the triangular examples below. Moreover, Example 3.33 of Brešar's 2023 survey observes that $T_n(S)$ is not even 2-free: $e_{1n}[x_1,x_2]=0$ for all $x_1,x_2$.

If a surjective map into a unital ring has the form $\lambda\sigma$ with central $\lambda$, then $\lambda$ is invertible. Indeed, choose $z$ with $\lambda\sigma(z)=1$; centrality gives $\sigma(z)\lambda=1$ as well.

## 2. Coordinates and a general zpd identity

Write $(a,b,c)\in T_2(R)$ for $\begin{pmatrix}a&b\\0&c\end{pmatrix}$. Then
$$
(a,b,c)(d,h,f)=(ad,ah+bf,cf).
$$
Put $e=(1,0,0)$, $f=(0,0,1)$, and $u=(0,1,0)$. Their Jordan products are
$$
e\circ e=2e,\quad f\circ f=2f,\quad u\circ u=0,\quad
 e\circ f=0,\quad e\circ u=f\circ u=u.
$$
For commutative unital $R$, commuting with $e$ and $u$ shows
$$
Z(T_2(R))=\{(r,0,r):r\in R\}=R\cdot1.
$$

A unital $F$-algebra $A$ is **zpd** (zero product determined) if every $F$-bilinear functional $\phi:A\times A\to F$ satisfying $xy=0\Rightarrow\phi(x,y)=0$ has the form $\phi(x,y)=\tau(xy)$ for a linear functional $\tau$. The 2021 zpd book proves in Corollary 2.17(b) and Example 2.19 that $T_n(F)$ is zpd.

I use **Theorem 3.23 together with Remark 3.24** of that book: for a unital zpd $A$, a symmetric bilinear map $\Psi:A\times A\to X$ into a vector space $X$ satisfying $\Psi(x,y)=0$ whenever $xy=yx=0$ obeys
$$
2\Psi(x,y)=\Psi(x\circ y,1).
$$
This yields the following useful identity.

**Lemma 2.1.** Let $A$ be unital zpd over $F$, let $T:A\to B$ be $F$-linear and zero-Jordan-product preserving, and put $L=T(1)$. Then
$$
\boxed{\;2T(x)\circ T(y)=T(x\circ y)\circ L\;}\qquad(x,y\in A).
$$

**Proof.** $\Psi(x,y)=T(x)\circ T(y)$ is symmetric and $F$-bilinear. If $xy=yx=0$, then $x\circ y=0$, so $\Psi(x,y)=0$. Theorem 3.23/Remark 3.24 gives $2\Psi(x,y)=\Psi(x\circ y,1)$, which is the displayed identity. $\square$

The identity itself has no characteristic restriction; characteristic $\ne2$ is used to cancel factors of 2 below.

## 3. Complete odd-characteristic classification on $T_2(F)$

Assume $\operatorname{char}F\ne2$. The nontrivial idempotents of $T_2(F)$ are exactly
$$
E_r=(1,r,0),\qquad F_r=(0,r,1)\qquad(r\in F).
$$
Indeed, idempotence forces the diagonal entries to be 0 or 1; the off-diagonal equation is $r(a+c)=r$, and the cases $a=c=0$ and $a=c=1$ give respectively 0 and 1 because $2\ne0$.

For either kind of nontrivial idempotent $P$, and $s\in F$, define a linear map by
$$
\sigma_{P,s}(e)=P,\qquad \sigma_{P,s}(f)=1-P,\qquad \sigma_{P,s}(u)=su.
$$
Explicitly:
$$
\sigma_{E_r,s}(a,b,c)=(a,(a-c)r+sb,c),
$$
$$
\sigma_{F_r,s}(a,b,c)=(c,(a-c)r+sb,a).
$$

**Theorem 3.1.** Let $\operatorname{char}F\ne2$. An $F$-linear map $T:T_2(F)\to T_2(F)$ is a surjective zero-Jordan-product preserver if and only if
$$
T=t\,\sigma_{P,s}
$$
for some $t,s\in F^\times$ and some nontrivial idempotent $P$. These parameters are unique. Consequently, for odd prime power $q$, the number of such maps on $T_2(\mathbb F_q)$ is $2q(q-1)^2$.

**Proof.** First, every $\sigma_{P,s}$ is a Jordan homomorphism. Both sides of the Jordan-homomorphism identity are bilinear, so it suffices to check basis pairs. This follows from $P^2=P$, $(1-P)^2=1-P$, $P\circ(1-P)=0$, $u^2=0$, and $P\circ u=(1-P)\circ u=u$; the last two identities use that $P$ and $1-P$ have diagonal entries $(1,0)$ or $(0,1)$. If $s\ne0$, then $\sigma_{P,s}$ is bijective, and multiplication by $t\ne0$ preserves bijectivity. A scalar multiple of a Jordan homomorphism preserves zero Jordan products.

Conversely, let $T$ be surjective. Since the space is finite-dimensional, $T$ is bijective. Put
$$
E=T(e)=(a,b,c),\qquad F=T(f)=(d,r,s),\qquad U=T(u),\qquad L=T(1)=E+F.
$$
Applying Lemma 2.1 to the basis pairs gives
$$
E\circ F=0,\qquad U^2=0,\qquad
2E\circ U=U\circ L,\qquad 2F\circ U=U\circ L.
$$
(The $(e,e)$ and $(f,f)$ identities add only $E\circ F=0$ and $F\circ E=0$.)

Because $U^2=0$ over a field, $U=(0,v,0)$. Bijectivity gives $v\ne0$. For $X=(a_1,b_1,c_1)$ and $Y=(d_1,h_1,f_1)$,
$$
X\circ Y=(2a_1d_1,(a_1+c_1)h_1+(d_1+f_1)b_1,2c_1f_1).
$$
Thus $E\circ F=0$ says
$$
ad=0,\qquad cs=0,\qquad (a+c)r+(d+s)b=0.
$$
Also $E\circ U=(0,(a+c)v,0)$, $F\circ U=(0,(d+s)v,0)$, and $U\circ L=(0,(a+c+d+s)v,0)$. Since $v\ne0$ and $2\ne0$, the two cross identities imply
$$
a+c=d+s=\tau,\qquad \tau(b+r)=0.
$$
The matrix of $T$ in the basis $(e,u,f)$ has determinant $v(as-cd)$, so
$$
as-cd\ne0.
$$
Now $ad=cs=0$ leaves four alternatives. The alternatives $a=c=0$ and $d=s=0$ force $as-cd=0$. Only two remain:

- $a=s=0$. Then $as-cd=-cd\ne0$, and $a+c=d+s$ gives $c=d=\tau\ne0$. Hence $b+r=0$, $E=(0,b,\tau)$, $F=(\tau,-b,0)$, and $L=\tau1$. With $P=\tau^{-1}E=F_{b/\tau}$, one gets $T=\tau\sigma_{P,v/\tau}$.
- $c=d=0$. Then $as-cd=as\ne0$, and $a=s=\tau\ne0$. Hence $b+r=0$, $E=(\tau,b,0)$, $F=(0,-b,\tau)$, and $L=\tau1$. With $P=\tau^{-1}E=E_{b/\tau}$, again $T=\tau\sigma_{P,v/\tau}$.

Uniqueness follows because $T(1)=t1$ recovers $t$, then $P=t^{-1}T(e)$ and $s$ from $T(u)=tsu$. The finite-field count is $2$ choices for the idempotent family, $q$ choices for $r$, and $q-1$ choices for each of $t,s$. $\square$

For $F=\mathbb F_p$ with $p$ odd, or $F=\mathbb Q$, additivity already implies $F$-linearity. Thus the theorem also classifies **surjective additive** preservers in those cases. For a nonprime field, an additive map need not be $F$-linear; that more general additive problem is not settled here.

## 4. Characteristic 2: an explicit nonstandard bijection

**Theorem 4.1.** Let $R$ be a nonzero unital commutative ring with $2R=0$. Define
$$
\alpha:T_2(R)\to T_2(R),\qquad \alpha(a,b,c)=(c,b,a+b).
$$
Then $\alpha$ is $R$-linear and bijective, with
$$
\alpha^{-1}(a,b,c)=(b+c,b,a).
$$
On the basis its images are $\alpha(e)=f$, $\alpha(u)=u+f$, and $\alpha(f)=e$. Over $\mathbb F_2$, its row-major matrix in the coordinate basis $(e,u,f)$ is
$$
\begin{pmatrix}0&0&1\\0&1&0\\1&1&0\end{pmatrix}.
$$
It satisfies $\alpha(x)\circ\alpha(y)=x\circ y$ for all $x,y$, hence preserves zero Jordan products. Nevertheless, $\alpha\ne\lambda\sigma$ for every central $\lambda$ and every Jordan homomorphism $\sigma$. It is also not a central scalar multiple of a square-preserving additive map.

**Proof.** Linearity and the inverse formula are immediate. Let $x=(a,b,c)$ and $y=(d,h,f)$. Since $R$ is commutative and $2R=0$,
$$
x\circ y=(0,(a+c)h+(d+f)b,0).
$$
Write $s(x)=a+c$. The diagonal sum and off-diagonal coordinate of $\alpha(x)$ are respectively $s(x)+b$ and $b$; similarly for $y$ they are $s(y)+h$ and $h$. Therefore the off-diagonal coordinate of $\alpha(x)\circ\alpha(y)$ is
$$
(s(x)+b)h+(s(y)+h)b=s(x)h+s(y)b+2bh=s(x)h+s(y)b.
$$
Both diagonal coordinates are zero in characteristic 2, proving $\alpha(x)\circ\alpha(y)=x\circ y$.

Suppose $\alpha=\lambda\sigma$ with $\lambda$ central and $\sigma$ a Jordan homomorphism. Surjectivity makes $\lambda$ invertible. By Section 2, $\lambda=\ell1$; write $\mu=\lambda^{-1}=m1$, so $\sigma=\mu\alpha$. Take $x=f$ and $y=u$. Then
$$
f\circ u=u,\qquad \alpha(f)=e,\qquad \alpha(u)=u+f,\qquad
\alpha(f)\circ\alpha(u)=u.
$$
Jordan preservation by $\sigma$ would give
$$
\mu(u+f)=\sigma(f\circ u)=\sigma(f)\circ\sigma(u)=\mu^2u.
$$
In coordinates this is $(0,m,m)=(0,m^2,0)$, so $m=0$, contradicting invertibility of $\mu$.

Finally, $u^2=0$ but $\alpha(u)=u+f$ is idempotent. If $\sigma=\mu\alpha$ were square-preserving with invertible central $\mu$, then $0=\sigma(u^2)=\sigma(u)^2=\mu^2(u+f)\ne0$, a contradiction. $\square$

This applies in particular to $R=\mathbb F_{2^k}$. It does not assert anything about $R=\mathbb Z/4\mathbb Z$, where $2R\ne0$.

## 5. Exhaustive finite checks

Additive endomorphisms of $T_2(\mathbb F_p)$ for prime $p$ are exactly $\mathbb F_p$-linear maps, so the enumeration covers all additive maps, not only a sample. There are $p^9$ such maps. The programs use integer arithmetic modulo $p$, with no floating point or randomness.

`verify_t2.py` is independent of `enumerate_t2.py`: it uses full row-major $2\times2$ matrix multiplication and row-major $3\times3$ matrices for linear maps. It checks every ordered pair, every linear map, surjectivity by the actual image set, every Jordan-product identity, every square identity, and every central-scalar/Jordan-map combination. It also checks that the parameterized odd normal forms are exactly the surjective preservers over $\mathbb F_3$, and checks the characteristic-2 map's Jordan-isometry and inverse identities over $\mathbb F_2$.

| quantity | $\mathbb F_2$ | $\mathbb F_3$ |
|---|---:|---:|
| elements of $T_2$ | 8 | 27 |
| ordered zero-Jordan pairs | 40 | 105 |
| additive/linear maps | 512 | 19,683 |
| zero-Jordan preservers | 224 | 219 |
| surjective preservers | 24 | 24 |
| Jordan-product-preserving linear maps | 48 | 33 |
| square-preserving linear maps | 36 | 33 |
| distinct standard maps $\lambda\sigma$ | 48 | 65 |
| nonstandard preservers | 176 | 154 |
| surjective standard maps | 4 | 24 |
| nonstandard surjective preservers | 20 | 0 |

Here “standard” uses the full Jordan-product-preserving definition of Jordan homomorphism and allows every scalar $\lambda\in\mathbb F_p$, with no surjectivity assumption on $\sigma$. All standard maps were verified to be preservers. The $\mathbb F_3$ parameterization in Theorem 3.1 gives exactly 24 distinct maps, equal to the exhaustive surjective-preserver set.

Run from this directory:
```bash
python3 verify_t2.py
```
The resulting machine-readable output is `verification_summary.json`; the console output of the successful run is `verification_run.txt`.

## 6. Scope and unresolved points

- The odd theorem is for $F$-linear surjective endomorphisms of $T_2(F)$. Additive maps over nonprime fields, nonsurjective infinite-family classifications, $T_n$ for $n\ge3$, and general incidence algebras remain open here.
- Surjectivity cannot simply be omitted from the odd normal-form conclusion: over $\mathbb F_3$, 154 of the 219 linear preservers are nonstandard.
- The characteristic-2 counterexample is proved for $T_2(R)$, not claimed for all $T_n(R)$. Arbitrary nonadditive maps and rings such as $\mathbb Z/4\mathbb Z$ were not enumerated.
- No Lean formalization was proposed or checked.

## Local sources used

- `books/functional-identities-2007.txt`, Section 7.3, Lemma 7.19, Theorem 7.20, Corollary 7.21.
- `sources/BresarFiApp2023.txt`, Definition 3.5 and Example 3.33.
- `books/zero-product-determined-algebras-2021.txt`, Corollary 2.17, Example 2.19, Theorem 3.23, Remark 3.24, and Definition 7.10.
