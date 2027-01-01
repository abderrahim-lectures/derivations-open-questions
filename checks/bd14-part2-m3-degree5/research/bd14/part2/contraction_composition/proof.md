# BD-14 part 2 (m5, direction d10): all five-element supports of M_3 degree 5

**Statement proved.** Let $F$ be **any** field, and let
$f,g\in P_5(F)$ be multilinear noncommutative polynomials with
$|\operatorname{supp}(f)|\le 5$.  If
$Z_{M_3(F)}(f)\subseteq Z_{M_3(F)}(g)$, then $g=\lambda f$ for some
$\lambda\in F$.  Together with part 1 (which settles $|S|\le4$), this settles
**all supports of size at most 5 over every field and every characteristic**.

All arithmetic in the certificates is integer/rational; the reproduction
command is `bash reproduce.sh` (7 seconds, exit 0, output `exact-output.txt`,
ending `ALL BD-14 PART2 M5 CHECKS PASSED`).

## 0. Inputs taken from part 1 (checked again by the reproduction)

Write $w_s=x_{s(0)}\cdots x_{s(4)}$ for $s\in S_5$.  We use:

* **(P1 support)** $Z(f)\subseteq Z(g)\Rightarrow
  \operatorname{supp}(g)\subseteq\operatorname{supp}(f)$; and
  $PI_{3,m}=0$ for $m=3,4,5$.  In particular, if a degree-$m$ evaluation
  polynomial ($m=3,4,5$) vanishes identically, all its coefficients vanish.
* **(P1 templates)** The 38 strong pair templates of
  `research/bd14/templates_m3_d5.tsv` (copied locally and rechecked by
  `verify_m3_d5_templates.py`) give a symmetric delta set $A\subset S_5$,
  $|A|=42$: if $s,t\in\operatorname{supp}(f)$ and $s^{-1}t\in A$, then
  $$\alpha_s\beta_t=\alpha_t\beta_s,\qquad
    f=\sum_s\alpha_s w_s,\quad g=\sum_s\beta_s w_s. \tag{1}$$
  Their Cayley graph on $S_5$ has degree 42.  Consequently, if the induced
  graph on an $A$-connected subset $C\subseteq\operatorname{supp}(f)$ is
  connected, then $\beta_s/\alpha_s$ is a common scalar on $C$ (with
  $\beta|_C=0$ if one coefficient vanishes).
* **(P1 degree 3,4)** Over every field, $Z(f_m)\subseteq Z(g_m)$ in degree
  $m=3$ or $m=4$ implies $g_m=\lambda_m f_m$.

For $j\in\{0,\dots,4\}$ let $D_j$ substitute $x_j=I$.  It lowers degree by one:
$D_j:P_5\to P_4$ and, iterated, $D_{jk}:P_5\to P_3$; the operators $D_j$
commute.  Set
$$K:=\bigcap_{j=0}^4\ker D_j\subseteq P_5(F). \tag{2}$$

## 1. Contraction-composition lemma

For $f\in P_5(F)$ define the **contraction graph** $\Gamma_f$ on the five
vertices $\{0,\dots,4\}$, with an edge $jk$ ($j\ne k$) iff
$D_{jk}f\ne0$ in $P_3(F)$.

**Lemma 1.** Let $Z(f)\subseteq Z(g)$ and $S=\operatorname{supp}(f)$.  Assume
$\Gamma_f$ is connected and $K\cap P[S]=0$ (where $P[S]$ is the span of words
with support contained in $S$).  Then $g=\lambda f$ for some $\lambda\in F$.

*Proof.*  Connectedness of $\Gamma_f$ implies $D_jf\ne0$ for every $j$ (if
$D_jf=0$, then $D_{jk}f=D_k(D_jf)=0$ for every $k$, so $j$ is isolated).
Setting $x_j=I$ gives $Z(D_jf)\subseteq Z(D_jg)$ in degree 4, hence by (P1
degree 4)
$$D_jg=\lambda_j D_jf\qquad(\lambda_j\in F,\ j=0,\dots,4). \tag{3}$$
Applying $D_k$ and using $D_kD_j=D_{jk}$ gives
$D_{jk}g=\lambda_j D_{jk}f$.  If $D_{jk}f\ne0$, applying (P1 degree 3) to
$Z(D_{jk}f)\subseteq Z(D_{jk}g)$ gives $D_{jk}g=\lambda_{jk}D_{jk}f$, so
$\lambda_j=\lambda_k$.  Since $\Gamma_f$ is connected, all $\lambda_j$ equal
a common $\lambda$.  Put $h=g-\lambda f$.  Then $D_jh=D_jg-\lambda D_jf=0$
for every $j$, i.e. $h\in K$.  Since supports are contained in $S$ by (P1
support), $h\in K\cap P[S]=0$.  Thus $g=\lambda f$. ∎

## 2. The kernel $K$ has minimum support 8

**Lemma 2.** Over any field, every nonzero $h\in K$ has
$|\operatorname{supp}(h)|\ge 8$.  Consequently
$K\cap P[S]=0$ whenever $|S|\le7$.

*Proof.*  Write $D_jh=\sum_{\tau\in S_4} c_{j,\tau}w_\tau$; the $w_\tau$ are
linearly independent (P1, $PI_{3,4}=0$).  For $s\in S:=\operatorname{supp}(h)$
and fixed $j$, the coefficient of $w_{\delta_j(s)}$ in $D_jh$ contains the
nonzero term $\gamma_s$ ($\gamma_s$ the coefficient of $w_s$ in $h$).  Since
$D_jh=0$, there must be another $t\in S$, $t\ne s$, with
$\delta_j(t)=\delta_j(s)$ (delete the symbol $j$ from the one-line notation).
Thus a nonempty support $S$ of a nonzero element of $K$ must satisfy
$$\forall s\in S,\ \forall j\in\{0,\dots,4\}\ \exists t\in S\setminus\{s\}:
\quad \delta_j(t)=\delta_j(s). \tag{P}$$
Left relabelling of variables preserves (P), and any chosen element of $S$
can be mapped to `01234`; hence it suffices to search for subsets of
$S_5$ containing `01234` and satisfying (P).

The exact DFS in `verify_part2.py` branches on the first unsatisfied pair
$(s,j)$ over the four $j$-partners of $s$.  For size bounds $k=2,\dots,7$ the
numbers of search nodes are $5,21,85,341,1365,5461$, and no solution is found.
(The independent all-120-starts run for $k=7$ explores 655,320 nodes and also
finds none; `minsupport.cpp` gives the same `found=0` in 5461 nodes.)  A
size-8 solution exists and a nonzero kernel vector on it is verified:
`['01234','01324','01423','01432','10234','10324','10423','10432']` with
coefficients `[-1,1,1,-1,1,-1,-1,1]`.  Hence the minimum support is exactly 8,
proving the lemma over every field (the argument used only nonzero
coefficients, not characteristic). ∎

## 3. Classification of 5-supports by forced edges

Fix a 5-element support $S$.  For a pair $j<k$, the deletion
$\delta_{jk}:S_5\to S_3$ has six fibres of size 20.  Call $jk$ a **forced
edge** of $S$ if some $\delta_{jk}$-fibre meets $S$ in exactly one element.
Then for every polynomial $f$ of support exactly $S$ and every field,
$D_{jk}f\ne0$ (the coefficient of the corresponding 3-word is that single
nonzero $\alpha_s$).  Let $G_{\rm forced}(S)$ be the graph on
$\{0,\dots,4\}$ of forced edges.  Clearly
$G_{\rm forced}(S)\subseteq\Gamma_f$ for every coefficients $\alpha$ with
support $S$.

`scan5.cpp` enumerates all $\binom{120}{5}=190\,578\,024$ subsets $S$ and all
$38/42$ deltas exactly.  Its output is:

* `190578024` total 5-subsets;
* `241800` uncovered by the part-1 criteria ($A$-graph disconnected and no
  injective $D_j$);
* `1440` of those have $G_{\rm forced}(S)$ disconnected.

Let $\mathcal B$ be these 1440 sets (`bad1440.txt`).

### 3a. Uncovered supports with connected forced graph

For every uncovered $S\notin\mathcal B$, $G_{\rm forced}(S)$ is connected,
hence $\Gamma_f$ is connected for **every** coefficient vector with support
$S$.  Since $|S|=5<8$, Lemma 2 gives $K\cap P[S]=0$.  Lemma 1 yields
$g=\lambda f$ over every field.

### 3b. The 1440 exceptional supports

Under variable relabelling $S_5$, $\mathcal B$ splits into **12 orbits of
size 120** (checked exactly in `verify_part2.py`).  Every representative has
the following structure: its $A$-graph has component partition
$$S=C\sqcup\{s_*\},\qquad |C|=4,\quad C\text{ is }A\text{-connected},\quad
s_*\text{ is isolated in }G_A[S]. \tag{4}$$
The 12 representatives (from the exact output) are:

| # | $C$ | $s_*$ |
|---|-----|-------|
|0| 01234, 01243, 01324, 10234 | 41032 |
|1| 01234, 01243, 01324, 10243 | 14032 |
|2| 01234, 01243, 01324, 10243 | 41032 |
|3| 01234, 01243, 01342, 10243 | 14032 |
|4| 01234, 01243, 01342, 10342 | 14023 |
|5| 01234, 01243, 02134, 10234 | 21430 |
|6| 01234, 01243, 02134, 10243 | 21430 |
|7| 01234, 01243, 10234, 10324 | 40132 |
|8| 01234, 01243, 10234, 12034 | 20413 |
|9| 01234, 01243, 10234, 12034 | 20431 |
|10| 01234, 01243, 10234, 21034 | 20413 |
|11| 01234, 01243, 12034, 21034 | 20413 |

For a representative write $S=C\cup\{s_*\}$ and let all $\alpha_s$ ($s\in S$)
be nonzero.  By (1) and $A$-connectivity of $C$, there is $\lambda_C\in F$
with
$$\beta_s=\lambda_C\alpha_s\quad(s\in C),\qquad
  \beta_{s_*}=\mu\alpha_{s_*}\quad(\mu\in F). \tag{5}$$
Define $h:=g-\lambda_Cf=(\mu-\lambda_C)\alpha_{s_*}w_{s_*}$; it is a single
word.  For each $j$, $D_jh$ is supported only on the single 4-word
$\tau_j=\delta_j(s_*)$.

For each of the 12 representatives, form the linear condition matrix $M$
whose rows impose, for every $j$ and every 4-word $q\ne\tau_j$, that the
coefficient of $w_q$ in $D_jf$ vanish (i.e., all $D_jf$ are supported only on
$\tau_j$).  The exact check gives, in every case:
* $M$ has rank 4 over $\mathbb Q$;
* $M$ has an explicit $4\times4$ minor equal to $1$ (printed in
  `exact-output.txt`), so $\operatorname{rank}_F M=4$ in **every**
  characteristic;
* $\ker M=\operatorname{span}(e_{s_*})$.

Therefore the full-support vector $\alpha$ (all coordinates nonzero) cannot
lie in $\ker M$.  Hence for some $j$ and some $q\ne\tau_j$ the coefficient of
$w_q$ in $D_jf$ is nonzero; in particular $D_jf\ne0$.  By (P1 degree 4),
$D_jg=\lambda_jD_jf$ for some $\lambda_j\in F$.  Then
$$D_jh=D_jg-\lambda_CD_jf=(\lambda_j-\lambda_C)D_jf. \tag{6}$$
The left side is supported on $\tau_j$, while $D_jf$ has a nonzero term at
$q\ne\tau_j$; comparing the coefficient of $w_q$ forces
$\lambda_j=\lambda_C$.  Then (6) gives $D_jh=0$.  Since
$D_jh=(\mu-\lambda_C)\alpha_{s_*}w_{\tau_j}$ with $\alpha_{s_*}\ne0$ and
$w_{\tau_j}\ne0$, we get $\mu=\lambda_C$, hence $g=\lambda_Cf$.

Variable relabelling transports the result to all 120 elements of each orbit,
covering all 1440 exceptional supports over every field.  Together with 3a
(and part-1 coverage of the remaining 5-supports), this proves the theorem
for **all** supports of size at most 5 over every field.

## 4. Why this does not settle supports of size $\ge6$; exact wall

The all-5-support theorem does not by monotonicity settle larger supports.
Exact checks show:
* `S0={01234,01243,01324,03412,10234}` (the first part-1 uncovered support)
  has 89 of its 115 one-vertex extensions still uncovered by the part-1
  criteria; e.g. `{01234,01243,01324,02134,03412,10234}` is uncovered.
* For any support $S$, Lemma 1 still reduces the problem, whenever
  $\Gamma_f$ is connected, to $K\cap P[S]$ (a nonzero $K$-vector can exist
  once $|S|\ge8$; the explicit minimal one is above and is $A$-connected).
* The remaining larger-support obstruction is therefore exactly the
  interaction of disconnected contraction graphs and $K\cap P[S]\ne0$ for
  $|S|\ge6$ (forced-disconnected supports occur at every size sampled; 0.1--
  0.5% of random subsets of sizes 5--10).  This is left as the documented wall.

## 5. Files and reproduction

* `proof.md` — this proof.
* `reproduce.sh` — one-command exact reproduction (exit 0).
* `exact-output.txt` — captured exact output.
* `scan5.cpp` — exhaustive 5-subset scan and forced-edge classification.
* `verify_part2.py` — kernel support bound, 12-orbit classification, rank/unit
  minor/nullspace checks, larger-support wall examples.
* `minsupport.cpp` — independent C++ kernel-support search (k=7 none, k=8 found).
* `templates_m3_d5.tsv`, `verify_m3_d5_templates.py` — copied part-1 template
  data/checker so the reproduction is self-contained.
* `bad1440.txt` — exact list of the 1440 exceptional supports written by `scan5`.
