# Characteristic $2$: central perturbations and a full linear classification for $n\ge3$

**Status.** PROVED (claims ledger `#2`): the argument was self-read, and the exact finite computations were rerun successfully. The gate records “read only by the model that wrote it”; no independent-model reading or Lean formalization was used. The full $n\ge3$ classification below is a consequence of the cited Pierce–Watkins commutativity-preserver theorem, not a new proof of that theorem. The central-perturbation calculations and the ring counterexample are self-contained.

The elementary ring counterexample was also obtained independently by m10 (accepted finding f5). The main contribution here is the exact bijectivity/Jordanness dichotomy and the resulting classification for every $n\ge3$. No priority or novelty is claimed for central perturbations, which already occur in the standard form for commutativity preservers.

## 1. Definitions and the hypothesis being tested

For an associative ring $A$, write
$$x\circ y=xy+yx.$$
A map $\alpha:A\to B$ **preserves zero Jordan products** if
$$x\circ y=0\quad\Longrightarrow\quad \alpha(x)\circ\alpha(y)=0.$$
Following Brešar's 2023 survey, Section 4.6, a **Jordan homomorphism** is an additive map satisfying
$$\sigma(x\circ y)=\sigma(x)\circ\sigma(y).$$
The square formulation is equivalent only under a $2$-torsionfree hypothesis and is not used here. The **CKLZ standard form** is $\alpha=\lambda\sigma$, where $\lambda$ is central in the codomain and $\sigma$ is a Jordan homomorphism.

Corollary 7.21 of *Functional Identities* assumes that $R$ is unital with $1/2$, $n\ge4$, and $\alpha:M_n(R)\to M_n(R)$ is additive, surjective, and zero-Jordan-product preserving. If $2=0$, then
$$x\circ y=xy+yx=xy-yx=[x,y],$$
so the preserver problem is exactly the commutativity-preserver problem.

We repeatedly use
$$[M_n(F),M_n(F)]=\mathfrak{sl}_n(F).\tag{1}$$
Indeed, every commutator has trace zero, and the reverse inclusion follows from
$$E_{ij}=[E_{ii},E_{ij}]\quad(i\ne j),\qquad E_{ii}-E_{jj}=[E_{ij},E_{ji}],$$
whose left-hand sides span the trace-zero hyperplane. Consequently, a linear functional vanishes on all commutators exactly when it has the form $f(x)=a\operatorname{tr}(x)$.

## 2. Exact classification of the central perturbations

### Theorem 1

Let $F$ be a field of characteristic $2$, let $A=M_n(F)$ with $n\ge2$, and let $f:A\to F$ be $F$-linear. Put
$$T_f(x)=x+f(x)I.$$

1. For all $x,y$,
   $$T_f(x)\circ T_f(y)=x\circ y.\tag{2}$$
   Hence every $T_f$ preserves zero Jordan products.
2. $T_f$ is bijective if and only if $f(I)\ne1$. If $c=f(I)\ne1$, its inverse is
   $$T_f^{-1}(y)=y+(1+c)^{-1}f(y)I.$$
   It is unital exactly when $f(I)=0$, and in that case $T_f^2=\operatorname{id}$.
3. If $T_f$ is bijective, there exist a central $\lambda$ and a Jordan homomorphism $\sigma$ with $T_f=\lambda\sigma$ **if and only if** $f$ vanishes on $[A,A]$. In that case $\lambda=I$ and $\sigma=T_f$. By (1), the condition is equivalently $f(x)=a\operatorname{tr}(x)$ for some $a\in F$.

### Proof

Centrality and $2=0$ give (2) immediately. Also,
$$T_f(x\circ y)=[x,y]+f([x,y])I.\tag{3}$$
Thus $T_f$ is Jordan exactly when $f$ vanishes on commutators.

Write $c=f(I)$. If $c=1$, then $T_f(I)=(1+c)I=0$, so $T_f$ is not injective. If $c\ne1$, put $d=(1+c)^{-1}$ and $S(y)=y+d f(y)I$. Since $d+1+dc=0$, direct expansion gives $S\circ T_f=T_f\circ S=\operatorname{id}$. This proves part 2.

For part 3, sufficiency follows from (2)–(3): if $f$ vanishes on commutators, $T_f$ itself is Jordan. Conversely, suppose $T_f=\lambda\sigma$ with $\lambda=\lambda_0I$. Since $T_f$ is nonzero, $\lambda_0\ne0$. Put $\mu=\lambda_0^{-1}$, so $\sigma=\mu T_f$. For every $z=[x,y]$, equations (2)–(3) and the Jordan axiom give
$$\mu(z+f(z)I)=\mu^2z,$$
hence
$$\mu(1-\mu)z+\mu f(z)I=0.\tag{4}$$
Take $z=E_{12}=[E_{11},E_{12}]$, which is noncentral. Equation (4) forces $\mu=1$, since otherwise its noncentral term could not be central. Using $\mu=1$ in (4) for an arbitrary commutator $z$ then gives $f(z)=0$. $\square$

Thus the bijective unital map
$$\boxed{T(x)=x+x_{12}I}\tag{5}$$
is a nonstandard zero-Jordan-product preserver: it is $F$-linear and involutive, but $x_{12}$ does not vanish on the commutator $E_{12}$.

## 3. The same example over a commutative characteristic-$2$ ring

The explicit example also works with zero divisors and without a field hypothesis.

### Theorem 2

Let $R$ be a nonzero **commutative unital** ring with $2R=0$, let $B=M_n(R)$ with $n\ge2$, and define $\alpha$ by (5). Then $\alpha$ is additive, unital, involutive (hence surjective), and satisfies
$$\alpha(x)\circ\alpha(y)=x\circ y.$$
Nevertheless, there do not exist $\lambda\in Z(B)$ and a Jordan homomorphism $\sigma:B\to B$ such that $\alpha=\lambda\sigma$.

### Proof

The first assertions follow exactly as above, using centrality of $x_{12}I$ in $M_n(R)$. Suppose $\alpha=\lambda\sigma$. Here $Z(B)=RI$; write $\lambda=rI$. Surjectivity of $\alpha$ gives $z\in B$ with $I=\lambda z=rz$. A diagonal entry gives $1=rz_{ii}$, so $r$ is a unit. Put $\mu=r^{-1}$, whence $\sigma=\mu\alpha$.

Let $e=E_{11}$ and $u=E_{12}$. Then $e\circ u=u$, $\alpha(e)=e$, and $\alpha(u)=u+I$. Jordanness would imply
$$\mu(u+I)=\sigma(u)=\sigma(e\circ u)=\sigma(e)\circ\sigma(u)
=\mu^2e\circ(u+I)=\mu^2u,$$
because $e\circ I=2e=0$. Comparing $(1,1)$ entries gives $\mu=0$, impossible for a unit. $\square$

In particular, additivity, surjectivity, bijectivity, unitality and $n\ge4$ do not rescue the CKLZ conclusion when $1/2$ is absent. There is no contradiction with Corollary 7.21, whose $1/2$ hypothesis fails here.

## 4. All maps $c\Phi+fI$

Let $F$ again be a characteristic-$2$ field and let $\Phi$ be an automorphism or anti-automorphism of $A=M_n(F)$. Both satisfy
$$\Phi(x)\circ\Phi(y)=\Phi(x\circ y).$$
For $c\in F$ and $f\in A^*$, consider
$$\alpha(x)=c\Phi(x)+f(x)I.\tag{6}$$
Then
$$\alpha(x)\circ\alpha(y)=c^2\Phi(x\circ y),$$
so $\alpha$ preserves zero Jordan products. If $c=0$, its range is contained in $FI$, so it is not bijective. If $c\ne0$, factor
$$\alpha=cT_h\circ\Phi,\qquad h=c^{-1}f\circ\Phi^{-1}.$$
Theorem 1 therefore gives the exact bijectivity condition
$$\boxed{c\ne0,\qquad f(I)\ne c.}\tag{7}$$

Suppose now that $\alpha$ is bijective and $\alpha=\lambda\sigma$ for a Jordan homomorphism $\sigma$. Write $\lambda=\lambda_0I$ and $\mu=\lambda_0^{-1}$. For every $z=[x,y]$, the Jordan axiom yields
$$\mu c(1-\mu c)\Phi(z)+\mu f(z)I=0.\tag{8}$$
Taking $z=E_{12}$ makes $\Phi(z)$ noncentral and forces $\mu c=1$. Equation (8) then gives $f(z)=0$ for every commutator. Conversely, if $f$ vanishes on commutators, then
$$\sigma(x)=\Phi(x)+c^{-1}f(x)I$$
is Jordan and $\alpha=c\sigma$. Hence a bijective map (6) has the CKLZ form exactly when $f(x)=a\operatorname{tr}(x)$; its central multiplier is then $cI$.

## 5. Full bijective linear classification for $n\ge3$

The Li–Pierce survey [*Linear Preserver Problems*](https://people.wm.edu/~cklixx/lpp.pdf), American Mathematical Monthly 108 (2001), p. 600, states that Pierce–Watkins extended Watkins's classification to **every field and every $n\ge3$**. The explicit standard form is also recalled in Ginsburg–Julius–Velasquez, [*On maps preserving Lie products equal to a rank-one nilpotent*](https://par.nsf.gov/servlets/purl/10166159), LAA 593 (2020), introduction.

Combining that known theorem with the calculations above gives the following.

### Theorem 3 (literature classification plus the proved dichotomy)

Let $F$ be a field of characteristic $2$ and let $n\ge3$. A map $\alpha:M_n(F)\to M_n(F)$ is a bijective $F$-linear zero-Jordan-product preserver **if and only if** it has one of the two forms
$$\boxed{\alpha(x)=cS^{-1}xS+f(x)I,\qquad
\alpha(x)=cS^{-1}x^{T}S+f(x)I,}\tag{9}$$
where
$$c\in F^\times,\qquad S\in GL_n(F),\qquad f\in M_n(F)^*,\qquad f(I)\ne c.$$
Every map (9) satisfying these conditions is bijective and preserves zero Jordan products.

Moreover, $\alpha$ has the CKLZ form $\lambda\sigma$ **if and only if**
$$f(x)=a\operatorname{tr}(x)$$
for some $a\in F$. In that case $\lambda=cI$ and $\sigma=c^{-1}\alpha$ is Jordan; the bijectivity condition is $a\,n1_F\ne c$. Every other admissible $f$ gives a nonstandard preserver.

For $F=\mathbb F_2$, additivity and $\mathbb F_2$-linearity coincide, and a surjective endomorphism is bijective. Thus Theorem 3 also classifies all surjective additive preservers on $M_n(\mathbb F_2)$ for $n\ge3$.

The choice $c=1$, $S=I$, $f(x)=x_{12}$ satisfies $f(I)=0\ne1$ but is not a scalar multiple of trace. It therefore gives a unital nonstandard example in every dimension covered by the theorem. This is the same map whose self-contained ring proof appears in Theorem 2.

**Scope.** No full $n=2$ classification is claimed here; m4 treats that case separately. For a non-prime characteristic-$2$ field, Theorem 3 assumes $F$-linearity, not merely additivity. No new proof of Pierce–Watkins and no characteristic-$4$ classification is claimed.

## 6. Exact finite certificates

Run:
```bash
python3 verify_char2.py --map-table m2_map.tsv > certificate.json
```
The script uses bit-packed matrices and only integer arithmetic, XOR and parity over $\mathbb F_2$; it uses no floating point or randomized checks.

For $M_2(\mathbb F_2)$ and $M_3(\mathbb F_2)$ respectively, it exhaustively checked:

- all $256$ and $262{,}144$ ordered pairs for additivity and for the strong identity $T(x)\circ T(y)=x\circ y$;
- unitality, bijectivity and involutivity of $T(x)=x+x_{12}I$;
- the center and the explicit Jordan-failure witness $(E_{11},E_{12})$;
- the equality of the commutator subspace with the trace-zero hyperplane;
- every central linear functional $f$, checking bijectivity and Jordanness.

The results agree with Theorem 1:

| Algebra | Bijective $T_f$ | Bijective standard | Bijective nonstandard |
|---|---:|---:|---:|
| $M_2(\mathbb F_2)$ | 8 | 2 | 6 |
| $M_3(\mathbb F_2)$ | 256 | 1 | 255 |

For $n=2$, the standard functionals are $0$ and $\operatorname{tr}$. For $n=3$ over $\mathbb F_2$, $T_{\operatorname{tr}}$ is not bijective because $\operatorname{tr}(I)=1$, leaving only $f=0$ among the bijective standard central perturbations. `certificate.json` records all assertions and witnesses, and `m2_map.tsv` gives the complete 16-row table of the $M_2(\mathbb F_2)$ example.

The general proofs, not computation, cover $n\ge4$ and arbitrary characteristic-$2$ fields/rings. No exhaustive $M_4(\mathbb F_2)$ pair enumeration was performed.

## 7. Sources checked and non-novelty statement

- Local `books/functional-identities-2007.txt`: (7.3), Lemma 7.19, Theorem 7.20, Corollary 7.21, and the literature comments on Watkins and Pierce–Watkins.
- Local `sources/BresarFiApp2023.txt`, Section 4.6: Jordan homomorphisms preserve $\circ$; the square criterion is stated only under $2$-torsionfreeness.
- [Li–Pierce, *Linear Preserver Problems*](https://people.wm.edu/~cklixx/lpp.pdf), especially p. 600.
- [Ginsburg–Julius–Velasquez](https://par.nsf.gov/servlets/purl/10166159), introduction, for the explicit standard commutativity-preserver form.

Central terms of the form $f(x)I$ are standard in the commutativity-preserver literature. The claim here is limited to their exact characteristic-$2$ behavior relative to the CKLZ $\lambda\sigma$ form and the resulting classification. No broader novelty claim is made.
