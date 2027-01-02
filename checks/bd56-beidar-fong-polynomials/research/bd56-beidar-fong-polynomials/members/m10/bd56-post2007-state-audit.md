# BD-56: post-2007 specialized results and the precise remaining wall

**Query date:** 2027-01-01 (VM UTC).  
**Scope.** This is a complementary literature/state audit. It concentrates on post-2007 work on genuinely non-multilinear or one-variable polynomial identities, on later multilinear results that are easily misread as arbitrary-polynomial theorems, and on the exact obstruction to a master Beidar–Fong theorem. It does not claim novelty for the book, Beidar–Fong 1999, or Benkovič–Eremita 2004.

**Evidence labels.** **P** means that I read the primary full text; **R** means that the mathematical statement comes from a signed zbMATH review, not from my independent proof check; **M** means metadata/abstract only. Review-based paraphrases below adapt the signed zbMATH reviews named in each entry (zbMATH Open, CC BY-SA 4.0); those adaptations are under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). Primary-text paraphrases are my own. Exact queries and access failures are in [the search log](.ultramath/smycxka29/m10/bd56-search-log.md).

## 1. The meaning of BD-56, and a necessary correction about polarization

The local primary book text, `books/functional-identities-2007.txt`, confirms three points:

1. Section 6.5 (p. 180) defines $f$-homomorphisms for an arbitrary **multilinear** $f$, with some coefficient equal to $1$. Theorem 6.30 then assumes that the center is a field and the image is $(2m)$-free.
2. The same page says that multilinearity “is not indispensable” because one could linearize. It gives no homogeneity, scalar, torsion, degree-separation, or recovery hypotheses in that sentence.
3. On p. 188, reference **[47] is Benkovič–Eremita 2004**, whose Theorem 3.3 already treats the genuinely non-multilinear monomial $X^n$. Reference [34] is Beidar–Fong 1999, and [78] is Brešar–Martindale–Miers, *Maps preserving nth powers* (1998). Thus BD-56 was never the statement that no non-multilinear example was known. Its open content is a **general method and classification for arbitrary polynomials and several map classes**.

A rigorous wall statement must distinguish three different assertions:

- **Top polarization.** For one homogeneous degree-$d$ identity, additive finite differences give the original identity $\Rightarrow$ the full degree-$d$ polarized identity. This implication is characteristic-free.
- **Degree separation.** For $f=\sum_{r=1}^d f_r$ with homogeneous components $f_r$, one needs the separate polarized identities for every $r$. Mixed-degree finite differences do not automatically separate them.
- **Diagonal recovery/equivalence.** In the one-variable degree-$r$ case, diagonal evaluation of the polarized defect gives $r!$ times the original defect; in several variables the corresponding multinomial coefficients depend on the repetition pattern. Recovering the original identity from its polarization therefore needs cancellation of these factors (or a separate argument). A necessary-form theorem can sometimes avoid this recovery step; Benkovič–Eremita’s allowance of $\operatorname{char}R=n$ in their $X^n$ theorem is an example, since their PI-case argument cancels $(n-1)(n-1)!$, not $n!$.

Consequently, it is imprecise to say simply that “polarization fails in small characteristic.” The correct wall is **separation, recovery, nonzero coefficient control, and the freeness/PI exceptions**, not the one-way top-polarization implication itself.

## 2. Genuinely non-multilinear or one-variable results after 2007

### 2.1 Liau–Liu 2011: multilinear main theorem, power-map related theorem — **R/M**

P.-K. Liau and C.-K. Liu, [“Left Derivations Characterized by Acting on Multilinear Polynomials”](https://doi.org/10.1080/00927872.2010.480960), *Comm. Algebra* **39** (2011), no. 6, 1979–1991. Zbl [1244.16034](https://zbmath.org/5964349); OpenAlex [W2029852556](https://openalex.org/W2029852556).

Charles Lanski’s zbMATH review records two different results:

- The main result concerns a nonzero **multilinear** $g$ of degree $m$. Depending on whether $B=R$, $B$ is a noncentral Lie ideal, or $B$ is the skew-symmetric set in an algebra with involution, it excludes respectively $S_{4m-2}$, $S_{4m}$, or $S_{8m+2}$ and obtains a left-derivation identity on commutators.
- The related genuinely non-multilinear result assumes a prime ring $R$ and nonzero additive $d$ with
  $$d(r^m)=m r^{m-1}d(r)\qquad(r\in R,\ m\ge2).$$
  If $\operatorname{char}R=0$ or $\operatorname{char}R=p>m$, then $R$ is commutative and $d$ is a derivation. The review also records an extension to unital semiprime algebras that are $m!$-torsion-free, with $d$ a derivation and $d(R)$ central.

This is a power-map theorem, not a classification for an arbitrary non-multilinear polynomial. The publisher full text was not accessible to me (Cloudflare), and OpenAlex marked it closed; hence the detailed statements above are **review-based**, not independently proof-checked.

### 2.2 Brešar–Špenko 2014: general one-variable functional identities — **P**

M. Brešar and Š. Špenko, [“Functional identities in one variable”](https://doi.org/10.1016/j.jalgebra.2013.11.026), *J. Algebra* **401** (2014), 234–244. Zbl [1303.16025](https://zbmath.org/6329181); [arXiv:1307.2260](https://arxiv.org/abs/1307.2260). I read the arXiv full text (`bresar-spenko-2014-one-variable.pdf/.txt`).

The paper assumes throughout a characteristic-$0$ field $k$ and a centrally closed prime $k$-algebra $A$. Its maps $q_i$ are traces of **$d$-linear** maps, so they are generally nonlinear homogeneous polynomial maps, although their polarizations are multilinear.

- **Theorem 3.3:** a commuting trace of a multilinear map has the standard form $q(x)=\sum_{i=0}^d\mu_i(x)x^i$, with $\mu_i$ traces of $(d-i)$-linear central maps.
- **Theorem 7.1:** if
  $$q(x)=q_0(x)x^m+xq_1(x)x^{m-1}+\cdots+x^mq_m(x)\in k$$
  for all $x$, then the $q_i$ have an explicit standard recursive form involving traces $p_i$ and central traces $\mu_i$. If $q$ is identically zero, the final coefficient is determined by the same standard data. If $q$ is not identically zero, then $A$ is finite-dimensional; if $\dim_kA=n^2$, then $d\ge m(n-1)$ and an additional term involving $\lambda(x)\operatorname{adj}(x^m)$ occurs.

The authors explicitly state that extension of Theorem 7.1 to prime rings and multiadditive maps **remained open in that paper**. This is a substantial arbitrary-one-variable FI theory, but it is not an arbitrary-$f$ Beidar–Fong classification of $f$-homomorphisms, $f$-derivations, and left $f$-centralizers. It also shows why finite-dimensional Cayley–Hamilton/adjugate terms must be allowed in any proposed universal standard form.

### 2.3 Ansari–Rehman 2023: claimed power identities, but the printed statements need repair — **P**

A. Z. Ansari and N. Rehman, [“Identities on additive mappings in semiprime rings”](https://doi.org/10.30970/ms.58.2.133-141), *Mat. Stud.* **58** (2023), no. 2, 133–141. Zbl [1525.16015](https://zbmath.org/7668659). I read the publisher PDF (`ansari-rehman-2023.pdf/.txt`) and inspected the printed page image.

The abstract and zbMATH review claim results of the following type on a semiprime ring with torsion-freeness at $2,m,n,(n+m-1)!$:
$$F(x^{n+m})=F(x^m)x^n+x^m d(x^n)
\quad\Longrightarrow\quad
F\text{ is a generalized derivation linked with }d,$$
and
$$f(x^{n+m})=x^n f(x^m)+x^m\delta(x^n)
\quad\Longrightarrow\quad
f\text{ is a generalized left derivation linked with }\delta.$$

I would **not** cite these as confirmed theorems without independent repair:

- Theorem 2 on p. 137 names an unused map $d$ and proves its conclusion by “substituting $D=0$” although no such substitution is defined in the displayed identity.
- Theorem 5’s numbered conclusions do not align cleanly with its proof.
- On p. 140, Example 1 uses an undefined capital $D$ and displays
  $$F(x^6)=x^2F(x^4)+x^2D(x^4),\qquad
  f(x^6)=f(x^2)x^4+x^4\delta(x^2),$$
  whose exponents do not match either general identity as printed.
- In that example $R$ consists of diagonal matrices whose entries lie in $2\mathbb Z_8$. Every entry is $2u$, so every fourth power is $16u^4=0$ in $\mathbb Z_8$. Hence $x^4=0$ for every $x\in R$, and the displayed sixth-power identities collapse to $0=0$. The ring also has nonzero nilpotents and is not $2$-torsion-free.

The paper therefore documents a **claimed specialized power-identity line requiring verification**, not a reliable master theorem for BD-56. This distinction is necessary for a rigorous state audit.

### 2.4 Lee–Lin 2024: arbitrary generalized polynomials in one variable — **P**

T.-K. Lee and J.-H. Lin, [“Certain functional identities on division rings”](https://doi.org/10.1016/j.jalgebra.2024.03.002), *J. Algebra* **647** (2024), 492–514. Zbl [1545.16023](https://zbmath.org/7828249); [arXiv:2401.03112](https://arxiv.org/abs/2401.03112). I read the arXiv full text.

**Theorem A (Theorem 2.3):** let $D$ be a division ring, $f:D\to D$ additive, and $G,H$ generalized polynomials in one noncommuting variable with coefficients in $D$. If $G\ne0$ and
$$G(x)f(x)=H(x)\qquad(x\in D),$$
then either $D$ is finite-dimensional over $Z(D)$ or $f$ is an elementary operator, $f(x)=\sum_i a_ixb_i$.

**Theorem B (Theorem 5.1):** if $D$ is noncommutative, $\operatorname{char}D\ne2$, and additive $f,g$ satisfy $f(x)=x^n g(x^{-1})$ on units for a positive integer $n\ne2$, then $f=g=0$.

These are genuine arbitrary-generalized-polynomial results, but their conclusion (elementary operator or vanishing) and their one-variable/rational setting are different from the Beidar–Fong standard-form problem.

### 2.5 Latest power/Engel and generalized-polynomial work found — **R/M**

- Hung-Yang Hsu, Tzu-Ying Kao, and Cheng-Kai Liu, [“On additive maps of semiprime rings satisfying Engel conditions”](https://doi.org/10.1016/j.exmath.2026.125779), *Expo. Math.* **44** (2026), no. 4, Article 125779. zbMATH [8236831](https://zbmath.org/8236831). **R:** Giovanni Scudo’s review states that a generalized Engel condition
  $$[\cdots[[f(x),x^{n_1}],x^{n_2}],\ldots,x^{n_k}]=0$$
  gives $f(x)=\lambda x+\mu(x)$ on a prime ring, except for $R\cong M_2(\mathbb F_2)$; on a semiprime ring there is a central idempotent decomposition, with the alternative $(1-e)Q\cong M_2(E)$ for a complete Boolean ring $E$. The review says characteristic restrictions are removed. This is a significant arbitrary-power-identity theorem, but not an arbitrary-$f$ homomorphism classification; I did not read the closed full text.
- Lovepreet Singh and S. K. Tiwari, [“Identities Involving Additive Maps on Division Rings”](https://arxiv.org/abs/2412.19223), arXiv:2412.19223 (2026 record). **M:** the abstract studies $G_1(y)g(y)G_2(y)=H(y)$ for nonzero generalized polynomials $G_1,G_2$, and applies it to rational power identities on noncommutative division rings of characteristic not $2$. Again, this is a specialized one-variable theory.
- Kaijia Luo and Jiankui Li, [“Certain functional identities on matrix rings”](https://arxiv.org/abs/2607.27225), arXiv:2607.27225 (submitted 9 July 2026). **M:** the abstract classifies additive solutions of $f(X)=X^n g(X^{-1})$ on invertible matrices over a noncommutative division ring. It is another rational power-identity result, not BD-56 in general.

## 3. Later results that still assume multilinear $f$

### 3.1 The zero-coefficient-sum wall on triangular algebras — **P**

D. Benkovič, [“A note on $f$-derivations of triangular algebras”](https://doi.org/10.1007/s00010-014-0298-y), *Aequationes Math.* **89** (2015), 1207–1211. Zbl [1325.47080](https://zbmath.org/6460354). The local primary text is `sources/Benkovic2014.txt`.

For **multilinear** $f$ of degree $n$, with coefficient sum $\alpha$, Theorem 1.3 assumes that $M$ is $(n-1)$-torsion-free and $\alpha$ is $M$-regular, and concludes that an $f$-derivation is a Jordan derivation. Theorem 1.1 obtains an ordinary derivation on a triangular algebra. **Problem 1.2 explicitly leaves open** the case $\alpha=0$ and asks when $d=\delta+\gamma$ is standard, with $\gamma(f(A,\ldots,A))=0$.

Youngsoo Kim and Byunghoon Lee, [“Zero-Sum Coefficient Derivations in Three Variables of Triangular Algebras”](https://doi.org/10.5539/jmr.v8n5p37), *J. Math. Res.* **8** (2016), no. 5, 37–47. I read the publisher PDF (`kim-lee-2016.pdf/.txt`). For
$$f(x,y,z)=rxyz+sxzy+tyxz+uyzx+vzxy+wzyx,\qquad r+s+t+u+v+w=0,$$
they resolve specified coefficient cases under regularity, faithfulness, $2$-torsion-freeness, and center hypotheses. But they explicitly leave **Case 3** unsolved:
$$r+t+u=u+v+w=r+s+v\ne0.$$
Their stated difficulty is that $L(1_T)$ need not be central. Thus even a degree-$3$ **multilinear** zero-sum problem on triangular algebras was only partially solved in this paper. A universal BD-56 theorem cannot ignore coefficient-sum degeneracies or non-$d$-free ring classes.

### 3.2 Zero-preserving maps: the abstract’s “general” is qualified by the theorem — **P**

J. Alaminos, M. Brešar, Š. Špenko, and A. R. Villena, [“Maps preserving zeros of a polynomial”](https://doi.org/10.1016/j.laa.2011.10.005), *Linear Algebra Appl.* **436** (2012), 2504–2512. Zbl [1236.15057](https://zbmath.org/6025874); [arXiv:1204.5215](https://arxiv.org/abs/1204.5215). I read the full text.

Although the abstract says “general polynomials $f$,” the introduction and Theorem 2.2 explicitly restrict to **multilinear** $f$. Theorem 2.2 assumes $\operatorname{char}F=0$, a bijective linear zero-preserving $\phi$ on $M_n(F)$ with $\phi(1)\in F\cdot1$, $n\ne2,4$, and $d<2n$. The introduction states that the general problem was not completely solved. Zero preservation is also only the one-way condition
$$f(a_1,\ldots,a_d)=0\Longrightarrow f(\phi a_1,\ldots,\phi a_d)=0,$$
not an $f$-homomorphism identity. The paper must not be cited as an arbitrary-non-multilinear solution.

### 3.3 $f$-biderivations and the 2023 survey — **P**

M. A. Bahmani, D. Bennis, H. R. Ebrahimi Vishki, and B. Fahid, [“$f$-Biderivations and Jordan biderivations of unital algebras with idempotents”](https://doi.org/10.1142/S0219498821500821), *J. Algebra Appl.* **20** (2021), no. 5, Article 2150082. Zbl [1502.16043](https://zbmath.org/7421190); [arXiv:2001.09361](https://arxiv.org/abs/2001.09361). The preprint was submitted in 2020; the journal article is 2021. I read the PDF.

The paper fixes a nonzero **multilinear** $f$. Theorem 2.1 assumes $\alpha=\sum_\pi\alpha_\pi\ne0$, $(n-1)$-torsion-freeness of $M$, and $M$-regularity of $\alpha$, and concludes only that an $f$-biderivation is a Jordan biderivation. Later decomposition theorems concern Jordan biderivations on algebras with idempotents. There is no arbitrary-polynomial or general $d$-free classification.

M. Brešar, [“Functional identities and their applications”](https://doi.org/10.1142/S1664360723300025), *Bull. Math. Sci.* **13** (2023), Article 2330002. Zbl [1545.16022](https://zbmath.org/7787069); [arXiv:2302.10451](https://arxiv.org/abs/2302.10451). Section 4.7, Theorem 4.14 of the full text still states the $f$-homomorphism classification for **multilinear** $f$ with a coefficient $1$, field center, and $(2m)$-free image. The survey supplies no later arbitrary-non-multilinear master theorem.

As a current-family cross-check, the 2025 paper reviewed at zbMATH [1565.16035](https://zbmath.org/7985092) still concerns evaluations of a noncentral **multilinear** polynomial (**R**).

## 4. Exact remaining wall

The strongest statement not established by the audited sources is:

> **Master arbitrary-$f$ problem.** Let $f$ be an arbitrary finite noncommutative polynomial, possibly nonhomogeneous and with repeated variables, over a stated commutative coefficient ring. For additive $f$-homomorphisms, occurrence-wise $f$-derivations, left $f$-centralizers, and $f$-biderivations on an $f$-closed subset, find necessary and sufficient hypotheses on $f$, the coefficient ring, characteristic/torsion, available central scalars, and freeness of the relevant image under which the maps have explicitly stated standard forms. Include the converse (which standard data actually satisfy the original identity), degenerate/PI/central-valued $f$, and exact exceptional rings.

The audited arguments do not settle that statement for four precise reasons:

1. **Mixed degrees do not reduce to one multilinear polynomial of the same degree.** A nonhomogeneous $f$ produces polarized defects in several degrees. One needs a degree-separation theorem with explicit factorial/scalar hypotheses. Top polarization alone is insufficient, and diagonal recovery introduces factorial or multinomial factors.
2. **The Beidar–Fong commutator computation is not form-invariant under arbitrary substitution.** Identity (6.30) and the double computation of $[f(x^m),f(y^m)]$ use one occurrence in each multilinear slot. Repeated variables require occurrence-wise derivatives and a new polarization; nonhomogeneous terms produce products of defects of different degrees. Left centralizers, derivations, and biderivations polarize differently, so one core identity does not automatically classify all of them.
3. **Freeness and PI exceptions change the available standard forms.** The book’s $(2m)$-free image hypothesis excludes low-degree matrix algebras. Brešar–Špenko’s Theorem 7.1 exhibits additional adjugate/Cayley–Hamilton terms in finite dimension. Benkovič–Eremita’s Example 3.4 gives, for $n=p^s=|\mathbb F_{p^s}|$ with $s\ge2$, a finite field on which every additive map satisfies the $X^n$ left-centralizer identity although most are not left centralizers. These are mathematical obstructions, not merely missing proof techniques.
4. **Coefficient degeneracy remains even for multilinear $f$.** Benkovič’s Problem 1.2 and Kim–Lee’s unresolved Case 3 show that $\alpha=0$ and noncentral $L(1)$ obstruct the triangular-algebra argument. A master theorem must state whether such rings are excluded or supply a different method.

This is a precise statement of what remains outside the audited theorems. It is **not** a claim that no scattered paper can exist: the search had the access limitations recorded in the log, and no exhaustive citation database was available.

## 5. Audited novelty/state conclusions

- Do not describe Beidar–Fong 1999, the 2015 $f$-derivation paper, the 2020/2021 $f$-biderivation paper, or the 2012 zero-preserving paper as theorems for arbitrary non-multilinear $f$; their actual setups are multilinear.
- Do not claim the $X^n$ left-centralizer theorem or its finite-field counterexample as new: they are Benkovič–Eremita Theorem 3.3 and Example 3.4 (2004), explicitly cited by the book as [47].
- Do not infer a general arbitrary-polynomial classification from the specialized power, Engel, rational, or one-variable trace theorems in Section 2. Their map identities and conclusions are different.
- The 2023 Ansari–Rehman statements should be labeled **claimed and internally inconsistent as printed**, not used as confirmed evidence for a general theorem.
- The defensible current statement is: **substantial specialized arbitrary-polynomial FI theories exist through 2026, but the audited core Beidar–Fong literature still does not contain the master arbitrary-$f$, multi-map-class classification formulated above.**
