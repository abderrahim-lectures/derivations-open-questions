# BD-14 member m11: exact $c=1,2$ certificates at sizes 35--39

## Theorem proved here

Let $V$ be the 120 degree-5 multilinear words and let $G_{46}$ be the accepted
46-regular strong-pair graph.  For a disconnected support
$S=\operatorname{supp}(f)$, write $Z(f)\subseteq Z(g)$ for centralizer
inclusion on $M_3(F)$.

**Over every field $F$, in every characteristic:**

1. If $35\le |S|\le39$ and the smallest connected component of $G_{46}[S]$
   has size $1$ or $2$, then $Z(f)\subseteq Z(g)$ implies $g=\lambda f$ for
   some $\lambda\in F$.
2. The same conclusion holds at $|S|=33$ whenever $G_{46}[S]$ has an isolated
   vertex.

This uses the accepted component-ratio, contraction, sibling, and singleton
linkage lemmas from `results/bd14-part9.md`.  No finite-field sampling,
floating point, randomness, or network access is used.  All certificates below
are exact integer arithmetic, exact symbolic algebra, or exact Boolean SAT.

No claim is made here for smallest-component sizes $c\ge3$, for size 34, or
for $c=2$ below size 35.  In particular, this is not a claim that every
support of sizes 35--39 is settled.

## 1. Isolated-component branch ($c=1$)

Left-$S_5$ transport puts the isolated word at $0=01234$.  Its common
non-neighbour set $Q_0$ has 73 vertices, and $T=S\setminus\{0\}\subseteq Q_0$
has size $s-1$.  Iterated singleton closure over all five contractions gives
a 58-word core $C_0$, with deletion rounds $13,2$.  All 120 transported cores
are distinct and are rebuilt by the checker.

If a proper component $D$ of $T$ has no singleton contraction fibre, then $D$
is partner-closed and $D\subseteq C_0$.  Writing $N=|N_{Q_0}(D)|$, the other
$s-1-|D|$ words of $T$ are common non-neighbours of $D$, hence

$$|D|\le s-2,\qquad N\le74-s.$$

The exact CaDiCaL encoding of a nonempty partner-closed $D\subseteq C_0$
with these two bounds is **UNSAT** for $s=33,35,36,37,38,39$.  Thus, when $T$
is disconnected, every component has a singleton fibre and links to the
isolated word.  The size-34 control is SAT; this is a limitation of the
certificate, not a counterexample.

If $T$ is connected and has no singleton fibre, then $T\subseteq C_0$.  It
omits $59-s$ core words.  There are 27 exact common-line bridge words, so at
least

$$27-(59-s)=s-32$$

bridge words remain.  This is $1,3,4,5,6,7$ at $s=33,35,36,37,38,39$
respectively.  Every one of the 27 records is directly verified on every one
of the 120 transported full cores.  Deleting all 27 words closes $C_0$ to
empty in rounds $15,9,5,2$.  A retained record forces the two component
ratios to agree over every field.

The exact component-rooted count at size 33 is
$120\binom{73}{32}=60,939,560,121,767,588,756,880$.

## 2. Pair-component branch ($c=2$)

### 2.1 Complete edge census and disconnected remainders

The 2,760 edges of $G_{46}$ are rebuilt as exactly 31 left-$S_5$ orbits.  For
an edge component $C$, put

$$U=V\setminus N[C],\qquad T=S\setminus C\subseteq U,\qquad |T|=s-2.$$

If $|N(C)|>120-s$, then $U$ is too small and the orbit is ineligible.  There
are 31 eligible orbits at sizes 35 and 36, and 30 at sizes 37--39 (the edge
$(0,95)$ is the only ineligible one in the latter three sizes).

If $T$ has an isolated graph vertex, the support belongs to the $c=1$
branch.  Otherwise, a disconnected $T$ has a component $X$ with $|X|\ge2$ and
$|T\setminus X|\ge2$.  The checker encodes selection variables $q_i$ and a
two-side partition $x_i,y_i$, forbids every cross edge, and imposes
$|T|=s-2$, $|X|,|Y|\ge2$.  It enumerates **all** SAT models, not merely one.
For every model it recomputes the full support's connected components and the
graph linking components that share a singleton $D_j$-fibre.  Every model's
linkage graph is connected, so all component ratios agree.

The exact numbers of these exceptional base models are:

| $s$ | base models | orbit-weighted models |
|---:|---:|---:|
| 35 | 4,436 | 266,160 |
| 36 | 270 | 16,200 |
| 37 | 8 | 480 |
| 38,39 | 0 | 0 |

### 2.2 Closure and the connected residual census

For a connected $T$, let $J$ be the contractions in which a word of $C$ has
a singleton fibre inside $C$.  The sibling lemma makes that fibre singleton
in the full support as well.  If $T$ has such a singleton, singleton linkage
finishes.  Otherwise $T$ lies in the terminal $J$-closure core of $U$.

The six accepted edge-endpoint families are re-verified on their full cores.
If fewer words are deleted than there are endpoints, an endpoint simple-cross
record survives.  Otherwise exact SAT model enumeration lists every
partner-closed $T$ of size $s-2$ with all endpoint words deleted.  Connected
models form the residual census; disconnected models were already handled by
Section 2.1.  Every deletion tuple is stored in `residuals<S>.json` and is
recomputed independently by `verify_certificates.py`.

### 2.3 The two exact bridge criteria

The first criterion is the accepted **simple-cross** record: on two slices
differing in one flex variable, one $C$-word and one $T$-word are the unique
nonzero support evaluations, with the same matrix unit $E$.  Every submitted
record is checked by direct integer matrix-unit multiplication.

The second, new **common-$E$ monomial-determinant** criterion closes all
remaining cases.  On slices $u,v$ differing only in variable $j$, suppose
every nonzero support evaluation on both slices is the same $E$.  Define
$h^0_w,h^1_w\in\{0,1\}$ by evaluation on $u,v$, and let $H_0,H_1$ be the
corresponding $f$-coefficient sums.  Replace the flex matrix by

$$Z=H_1U-H_0V.$$

Multilinearity gives $f(Z)=0$.  If $C$ and the connected remainder $T$ have
ratios $\lambda_C,\lambda_T$, direct expansion gives

$$g(Z)=(\lambda_T-\lambda_C)D E,$$

where

$$D=\sum_{c\in C,\ t\in T}
 (h^1_c h^0_t-h^0_c h^1_t)\alpha_c\alpha_t.$$

The checker symbolically verifies this identity and recomputes the complete
coefficient table for every record.  Each submitted record has
$D=\pm\alpha_c\alpha_t$ for one $c\in C$ and one $t\in T$.  Since support
coefficients are nonzero and the coefficient is $\pm1$, $D\ne0$ over every
field.  Centralizer inclusion therefore forces $\lambda_C=\lambda_T$.

Left-$S_5$ transport preserves adjacency, fibres, and evaluation: if
$ug[g[k]]=u[k]$, then the transformed word evaluates with exactly the same
matrix products.  `rebuild_graph.py` checks the underlying finite permutation
identity for all $120^2$ word/action pairs, so base records and censuses
transport to complete exact orbits.

## 3. Exact counts

Rooted counts below count pairs $(C,T)$ and are **not** claimed as distinct
support counts when a support has several possible chosen components.
Residual counts are base censuses followed by their exact orbit-weighted
totals.

| $s$ | $c=1$ rooted | $c=2$ rooted | residual base | residual weighted |
|---:|---:|---:|---:|---:|
| 35 | 89,073,866,844,651,377,505,600 | 64,140,490,040,879,051,640 | 30,588 | 1,914,720 |
| 36 | 99,253,737,341,182,963,506,240 | 53,511,289,179,885,975,780 | 12,463 | 795,540 |
| 37 | 104,767,833,860,137,572,589,920 | 41,929,684,584,040,061,880 | 4,766 | 308,400 |
| 38 | 104,767,833,860,137,572,589,920 | 30,841,099,610,976,876,120 | 3,201 | 199,500 |
| 39 | 99,253,737,341,182,963,506,240 | 21,280,430,032,914,425,760 | 2,718 | 164,520 |

Every residual has exactly one independently checked record:

| $s$ | simple-cross base | simple-cross weighted | common-$E$ base | common-$E$ weighted |
|---:|---:|---:|---:|---:|
| 35 | 28,064 | 1,763,280 | 2,524 | 151,440 |
| 36 | 10,717 | 690,780 | 1,746 | 104,760 |
| 37 | 3,978 | 261,120 | 788 | 47,280 |
| 38 | 2,977 | 186,060 | 224 | 13,440 |
| 39 | 2,678 | 162,120 | 40 | 2,400 |

Totals: **53,736** connected base residuals and **4,714** disconnected
exceptional base models.  There are zero uncovered residuals in the claimed
classes.

## 4. Exact remaining wall and reproduction

The present method stops at size 35 for the combined $c=1,2$ theorem.  Size
34 has a SAT $c=1$ proper-component control; size 32 is SAT and also has no
pigeonhole-guaranteed line bridge.  The separate UNSAT at size 33 is why that
isolated-component case is included.  No size-34 $c=2$ census or sizes below
33 $c=2$ census is claimed here.

From this directory run:

```bash
bash reproduce.sh
```

This rebuilds $G_{46}$ from the 38 old and four new determinant-$\pm1$
templates, checks all transport and sibling identities, verifies SHA-256
pins, reruns every SAT model census, compares every residual deletion set,
and directly re-verifies every bridge and all exact counts.  It takes about
75 seconds and ends with:

```text
=== ALL BD-14 m11 EXACT CHECKS PASSED: c=1 size 33 and c=1/c=2 sizes 35--39 ===
```

`regenerate.sh` is the optional, much longer discovery path that repeats the
exhaustive slice searches.  The submitted reproducer does not need to repeat
record discovery: it checks the explicit finite certificates and reruns the
complete censuses.  `summary.json` contains the machine-readable counts and
`verification.log` contains a successful run.
