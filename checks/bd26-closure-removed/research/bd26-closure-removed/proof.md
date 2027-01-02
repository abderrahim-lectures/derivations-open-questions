# BD-26 proof: the closure in Theorem 4.2 is necessary

Status: **REFUTED** (counterexample).  The answer to BD-26 is **no**: there is a complex Banach algebra $A$ that is zero Jordan product determined in the Banach sense (as defined in Alaminos--Bresar--Extremera--Villena, arXiv:1902.04846, Section 1) and elements $X,Y\in A$ such that
$$
[X,Y]\notin S(A):=\operatorname{span}\{UV: U,V\in A,\ U\circ V=0\},
$$
where $U\circ V=UV+VU$ and the span is algebraic (finite linear span).  Hence the norm closure in Theorem 4.2 of the source cannot be omitted in general.

## 0. The source question

Alaminos--Bresar--Extremera--Villena, *Zero Jordan product determined Banach algebras*, J. Aust. Math. Soc. 111 (2021) 145--158 (arXiv:1902.04846v1), Theorem 4.2 (p. 10 of the preprint) states that if $A$ is a zero Jordan product determined Banach algebra, then every commutator lies in
$$
\overline{\operatorname{span}}\{ab:a,b\in A,\ a\circ b=0\}.
$$
Immediately after Corollary 4.4 the paper asks: *"Is the closure unnecessary in Theorem 4.2? A rather obvious way to attack this question is to consider the purely algebraic version of the zero Jordan product determination."*  The algebraic version is Theorem 4.8, with the unclosed span.

Over $\mathbb C$, $S(A)\subseteq[A,A]$ always: if $a\circ b=0$, then $ab=-ba$, so $2ab=ab-ba=[a,b]$ and $ab=\tfrac12[a,b]$.  Thus BD-26 asks whether every zJpd Banach algebra satisfies $[A,A]=S(A)$.

## 1. The counterexample

Let $H=\ell^2(\mathbb N)$ with orthonormal basis $(e_n)_{n\ge1}$, and let $K=\mathcal K(H)$ be the compact operators with the operator norm.  Let
$$
U=c_0(\mathbb N)
$$
with coordinatewise multiplication $(xy)_n=x_ny_n$ and sup norm.  Put $\alpha_n=2^{-n}$ and let $T\in K$ be the compact operator with matrix
$$
T_{ij}=\alpha_i\alpha_j\quad(i\ne j),\qquad T_{ii}=0.
$$
Indeed, the matrix $(\alpha_i\alpha_j)$ is the rank-one operator $\alpha\otimes\alpha$ (where $\alpha=(\alpha_n)\in\ell^2$), and subtracting the compact diagonal operator $\operatorname{diag}(\alpha_n^2)$ gives $T$.  In particular,
$$
T_{ij}\ne0\qquad(i\ne j),\qquad \|T\|\le\|\alpha\|_2^2+\max_n\alpha_n^2=\frac13+\frac14=\frac7{12}.
\tag{1}
$$
For $x\in U$, let $D_x\in K$ be the diagonal operator with diagonal $(x_n)$.  Define the alternating continuous bilinear map
$$
a:U\times U\to K,\qquad a(x,y)=D_xTD_y-D_yTD_x.
\tag{2}
$$
Its matrix entries are
$$
a(x,y)_{ij}=T_{ij}\,(x_i y_j-y_i x_j).
\tag{3}
$$
Let $A=U\oplus U\oplus K$ as a vector space and define
$$
(x,p,S)\cdot(y,q,R):=(0,\,xy,\,a(x,y)).
\tag{4}
$$
This product is associative: both $((x,p,S)(y,q,R))(z,r,V)$ and $(x,p,S)((y,q,R)(z,r,V))$ are $0$, because the first coordinate of every product is $0$ and $a(0,\cdot)=a(\cdot,0)=0$; in particular $A^3=0$.  Equip $A$ with
$$
\|(x,p,S)\|_A:=\lambda\|x\|_U+\|p\|_U+\|S\|_K,\qquad \lambda=2.
\tag{5}
$$
Then
$$
\|(x,p,S)\cdot(y,q,R)\|_A
=\|xy\|_U+\|a(x,y)\|_K
\le (1+2\|T\|)\,\|x\|_U\|y\|_U
\le \frac{13}{6}\|x\|_U\|y\|_U
\le \|(x,p,S)\|_A\|(y,q,R)\|_A
$$
by (1) and $\lambda^2=4\ge 13/6$.  Since the norm (5) is equivalent to the product norm on the three-term direct sum, $A$ is a complex Banach algebra.

For $X=(x,p,S)$ and $Y=(y,q,R)$, commutativity of $U$ and alternation of $a$ give
$$
X\cdot Y=(0,xy,a(x,y)),\qquad Y\cdot X=(0,xy,-a(x,y)),
$$
and hence
$$
X\circ Y=(0,2xy,0),\qquad [X,Y]=(0,0,2a(x,y)).
\tag{6}
$$
In particular,
$$
X\circ Y=0\iff xy=0\quad\text{coordinatewise}.
\tag{7}
$$

## 2. $A$ is a zero Jordan product determined Banach algebra

We use Proposition 2.1 of Alaminos--Bresar--Extremera--Villena (arXiv:1902.04846): a Banach algebra is zJpd in the Banach sense if and only if every continuous bilinear functional $\varphi:A\times A\to\mathbb C$ with $\varphi(X,Y)=0$ whenever $X\circ Y=0$ has the form $\varphi(X,Y)=\sigma(X\circ Y)$ for some continuous linear functional $\sigma$ on $A\circ A$.

Let $\varphi:A\times A\to\mathbb C$ be continuous bilinear and suppose
$$
X\circ Y=0\implies \varphi(X,Y)=0.
\tag{8}
$$
Put $I=\{0\}\oplus U\oplus K$.  For $J\in I$ and arbitrary $Y\in A$, (4) gives $J\cdot Y=Y\cdot J=0$; hence $J\circ Y=Y\circ J=0$ and (8) yields
$$
\varphi(J,Y)=\varphi(Y,J)=0\qquad(J\in I,\ Y\in A).
\tag{9}
$$
By bilinearity, if $X=(x,p,S)$ and $Y=(y,q,R)$, then
$$
\varphi(X,Y)=\psi(x,y),\qquad \psi(x,y):=\varphi((x,0,0),(y,0,0)).
\tag{10}
$$
If $x,y\in U$ satisfy $xy=0$, then $(x,0,0)\circ(y,0,0)=(0,2xy,0)=0$ by (6), so (8) gives $\psi(x,y)=0$.

We now factor every such continuous bilinear form on $U=c_0(\mathbb N)$.  Let $p_n=\delta_n\in U$ be the standard coordinate idempotent and set $a_n=\psi(p_n,p_n)$.  For $n\ne m$, $p_np_m=0$, so $\psi(p_n,p_m)=\psi(p_m,p_n)=0$.  Since finite-support sequences are dense in $c_0$ and $\psi$ is continuous,
$$
\psi(x,y)=\lim_{N\to\infty}\sum_{n,m\le N}\psi(x_np_n,y_mp_m)
=\lim_{N\to\infty}\sum_{n\le N}a_nx_ny_n
\qquad(x,y\in U).
\tag{11}
$$
For every finite $F\subset\mathbb N$, choose $\lambda_n\in\mathbb C$ with $|\lambda_n|=1$ and $\lambda_na_n=|a_n|$ (and $\lambda_n=1$ if $a_n=0$).  Set $x_F=\sum_{n\in F}\lambda_np_n$ and $y_F=\sum_{n\in F}p_n$; both have sup norm $1$ (or $0$ if $F=\emptyset$), so by (11)
$$
\sum_{n\in F}|a_n|=\psi(x_F,y_F)\le\|\psi\|.
$$
Taking the supremum over finite $F$ yields $\sum_n|a_n|\le\|\psi\|<\infty$.  Therefore
$$
\sigma(z):=\sum_{n\ge1}a_nz_n
$$
is a continuous linear functional on $c_0$, and (11) becomes
$$
\psi(x,y)=\sigma(xy)\qquad(x,y\in U).
\tag{12}
$$
Next, $A\circ A=\{0\}\oplus U\oplus\{0\}$: by (6) every Jordan product lies there, and conversely for $z\in U$ choose $u_n=\sqrt{|z_n|/2}$, $v_n=e^{i\arg z_n}\sqrt{|z_n|/2}$ (with $0$ when $z_n=0$); then $u,v\in c_0$ and $2uv=z$, so $(0,z,0)=(u,0,0)\circ(v,0,0)$.  Define
$$
\tau(0,z,0):=\sigma(z/2).
$$
It is linear and continuous on $A\circ A$ because $| \tau(0,z,0)|\le\tfrac12\|\sigma\|\,\|(0,z,0)\|_A$.  By (10) and (12),
$$
\varphi(X,Y)=\psi(x,y)=\sigma(xy)=\tau(0,2xy,0)=\tau(X\circ Y)
$$
for all $X,Y\in A$ with first coordinates $x,y$.  Thus every continuous scalar bilinear form satisfying (8) factors through the Jordan product, and Proposition 2.1 shows that $A$ is a zero Jordan product determined Banach algebra.

## 3. A commutator outside $S(A)$

By (7), $X\circ Y=0$ implies $xy=0$, and then (4) gives $X\cdot Y=(0,0,a(x,y))$.  Therefore
$$
S(A)=\left\{(0,0,\sum_{r=1}^L a(u_r,v_r)):\ L<\infty,\ u_r,v_r\in c_0,\ (u_r)_n(v_r)_n=0\ \forall n,r\right\}.
\tag{13}
$$
Choose
$$
x=(1/n)_{n\ge1},\qquad y=(1/n^2)_{n\ge1}\in c_0,
\qquad X=(x,0,0),\ Y=(y,0,0)\in A.
$$
Then by (6), $[X,Y]=(0,0,2a(x,y))$.  We prove $a(x,y)$ is not a finite sum as in (13); equivalently $[X,Y]\notin S(A)$ (if $2a(x,y)$ were such a sum, dividing each pair by $2$ would put $a(x,y)$ in it).

Assume for contradiction that
$$
a(x,y)=\sum_{r=1}^L a(u_r,v_r)
\tag{14}
$$
with $L<\infty$, $u_r,v_r\in c_0$, and $(u_r)_n(v_r)_n=0$ for all $n,r$.  Compare the $(i,j)$-entry using (3) and $T_{ij}\ne0$ for $i\ne j$:
$$
x_i y_j-y_i x_j=\sum_{r=1}^L\bigl((u_r)_i(v_r)_j-(v_r)_i(u_r)_j\bigr)
\qquad(i\ne j).
\tag{15}
$$
For each $n\in\mathbb N$ and $r\in\{1,\dots,L\}$, define a bit $\varepsilon_r(n)\in\{0,1\}$ by
$$
\varepsilon_r(n)=0\ \text{if }(u_r)_n=0,\qquad
\varepsilon_r(n)=1\ \text{if }(u_r)_n\ne0.
$$
Since $(u_r)_n(v_r)_n=0$, this gives
$$
\varepsilon_r(n)=0\Rightarrow (u_r)_n=0,\qquad
\varepsilon_r(n)=1\Rightarrow (v_r)_n=0.
$$
There are only $2^L$ possible bit patterns $(\varepsilon_1(n),\dots,\varepsilon_L(n))$, so there is an infinite subset $\Lambda\subset\mathbb N$ on which the pattern is constant.  For each fixed $r$, either $(u_r)_n=0$ for all $n\in\Lambda$ or $(v_r)_n=0$ for all $n\in\Lambda$; in either case
$$
(u_r)_i(v_r)_j-(v_r)_i(u_r)_j=0\qquad(i,j\in\Lambda).
\tag{16}
$$
Taking distinct $i,j\in\Lambda$ in (15) yields
$$
0=x_i y_j-y_i x_j=\frac1{i\,j^2}-\frac1{i^2\,j}=\frac{i-j}{i^2j^2},
$$
which is impossible for $i\ne j$.  Hence $[X,Y]\notin S(A)$.

## 4. What the counterexample does and does not contradict

* The algebra $A$ is not a $C^*$-algebra: it has $A^3=0$ and a non-self-adjoint weighted norm.  For many $C^*$-algebras the equality $[A,A]=S(A)$ does hold (Section 5 below), so there is no contradiction.
* All finite-dimensional complex Banach algebras that are Banach-zJpd satisfy $[A,A]=S(A)$ (Section 5), so the example is necessarily infinite-dimensional.
* The counterexample is separable.  A complementary descriptive-set-theoretic observation of swarm member m7 (`ultramath:smycsvisl/m7`) says that a separable zJpd Banach algebra with countable algebraic codimension $\dim_{\mathbb C}(\overline{S(A)}/S(A))$ satisfies $S(A)=[A,A]=\overline{S(A)}$; thus any separable counterexample necessarily has uncountable codimension.  The example above is consistent with that result.

## 5. Positive boundary (where the closure is unnecessary)

All spans are algebraic.  For every complex algebra $A$, $S(A)\subseteq[A,A]$.

1. **Finite-dimensional algebras.**  If $A$ is finite-dimensional and Banach-zJpd, then $A$ is algebraically zJpd: any linear functional on the finite-dimensional tensor space $A\otimes A$ separating the span of zero-Jordan tensors from $\ker\mu_J$ gives a continuous scalar bilinear form, contradicting Proposition 2.1 of the source.  Theorem 4.8 of the source then gives $[A,A]\subseteq S(A)$, hence equality.

2. **$C^*$-algebras: the square-zero sandwich.**  Let $N(A)=\operatorname{span}\{z\in A:z^2=0\}$.  For $x^2=y^2=0$ one has $(x-y)\circ(x+y)=2(x^2-y^2)=0$ and $(x-y)(x+y)=xy-yx=[x,y]$, so every commutator of square-zero elements lies in $S(A)$.  Gardella--Thiel prove $N(A)=[N(A),N(A)]$ for every $C^*$-algebra (Theorem 4.2 of arXiv:2306.16510), hence
   $$
   N(A)\subseteq S(A)\subseteq[A,A].
   \tag{17}
   $$
   Consequently:
   * If $A$ is a unital $C^*$-algebra with no one-dimensional representations, Robert's Theorem 4.2 (arXiv:1505.04503) gives $[A,A]=N(A)$, so $[A,A]=N(A)=S(A)$.  This covers all unital projectionless $C^*$-algebras without characters and all unital simple infinite-dimensional $C^*$-algebras.
   * For every $C^*$-algebra $B$ and every $n\ge2$, $[M_n(B),M_n(B)]\subseteq N(M_n(B))$: decompose the first argument in the algebraic unitization $B^+$ by Proposition 4.2 of Alaminos--Bresar--Extremera--Spenko--Villena (Quart. J. Math. 67 (2016)), apply the algebraic identities in their Theorem 4.4 to write the commutator as 22 square-zero elements, each containing the second argument as a factor, and use that $M_n(B)$ is an ideal in $M_n(B^+)$.  Combining with (17) gives
     $$
     [M_n(B),M_n(B)]=N(M_n(B))=S(M_n(B)).
     $$
     This covers $C_0(K,M_n(B))=M_n(C_0(K,B))$, compact operators $\mathcal K(H)$ (use $M_2(\mathcal K(H))\cong\mathcal K(H)$), and every stable $C^*$-algebra.
   * Every von Neumann algebra has every commutator a sum of at most 22 elements $ab$ with $a\circ b=0$ (Theorem 4.13 of the 2016 paper); the same uniform decomposition passes to $c_0$- and $\ell^\infty$-direct sums of von Neumann algebras with norm control (via idempotent bounds in Proposition 4.5 and Theorem 4.6 of the 2016 paper).

3. **Skew $C_2$-extensions.**  If $B=A\oplus At$ is a unital algebra over a commutative unital Banach algebra $A$ with $ta=\alpha(a)t$, $\alpha^2=\mathrm{id}$, $t^2=u$ fixed by $\alpha$, then every commutator is a sum of three zero-Jordan products (explicit formulas in `ultramath:smycsvisl/m5/proof.md`).  In particular this covers $\ell^1(G)$ for every discrete group with an abelian index-two subgroup, including the infinite dihedral group, which are amenable and hence Banach-zJpd by Theorem 3.6 of the source.

## 6. Reproduction

From the repository root run
```bash
bash research/bd26-closure-removed/reproduce.sh
```
It runs `research/bd26-closure-removed/verify_counterexample.py`, which checks with exact rational and symbolic arithmetic the identities of Sections 1--3 and the constants in (1), (5), and prints `ALL BD-26 EXACT CHECKS PASSED`; the output is saved in `results/bd26-closure-removed-exact-output.txt`.
