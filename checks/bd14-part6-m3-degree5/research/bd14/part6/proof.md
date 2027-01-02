# BD-14 part 6 — degree-5 rigidity on $M_3(F)$ for every support of size at least $60$

**Status: PROVED over every field for all supports $|S|\ge 60$.** The remaining frontier is $17\le |S|\le 59$.

## 1. Statement and scope

Let $F$ be any field, with no characteristic or cardinality hypothesis. Let
$P_5(F)$ be the space of degree-5 multilinear noncommutative polynomials in
$x_0,\dots,x_4$, with word basis $w_\sigma$ indexed by $\sigma\in S_5$
($120$ words). For $f,g\in P_5(F)$ write
$Z_{M_3(F)}(f)\subseteq Z_{M_3(F)}(g)$ for
$f(A_0,\dots,A_4)=0\Rightarrow g(A_0,\dots,A_4)=0$ on $M_3(F)^5$, and put
$S=\operatorname{supp}(f)$.

**Theorem.** For every field $F$ and every $f,g\in P_5(F)$,
$$
|S|\ge 60,\qquad Z_{M_3(F)}(f)\subseteq Z_{M_3(F)}(g)
\quad\Longrightarrow\quad g=\lambda f\ \text{for some }\lambda\in F.
$$

In particular, for the scoped supports of sizes $17$ through $78$ whose induced
$42$-delta pair graph is disconnected, every support of size $60,\dots,78$
is rigid over every field. No claim is made for sizes $17,\dots,59$; Section 8
records the exact wall reached by this method. All arithmetic in the
certificates is exact integer/rational arithmetic.

## 2. Inputs from parts 1–3 (used, not reproved)

Over every field:

1. **Support inclusion and $\mathrm{PI}_{3,5}=0$:** if $f\ne0$ and
   $Z(f)\subseteq Z(g)$, then $\operatorname{supp}(g)\subseteq S$. Write
   $f=\sum_{s\in S}\alpha_s w_s$ and $g=\sum_{s\in S}\beta_s w_s$, with every
   $\alpha_s\ne0$.
2. **Strong pair relation:** if $\mathcal A\subseteq S_5$ is a symmetric
   determinant-$\pm1$ pair-delta set, and $\sigma,\tau\in S$ satisfy
   $\sigma^{-1}\tau\in\mathcal A$, then
   $\alpha_\sigma\beta_\tau=\alpha_\tau\beta_\sigma$. Hence on every
   connected component $C$ of the corresponding Cayley graph $G_{\mathcal A}$
   induced on $S$, there is $\lambda_C\in F$ with
   $\beta_s=\lambda_C\alpha_s$ for all $s\in C$. A connected induced graph
   immediately gives $g=\lambda f$.
3. **Contractions:** let $D_j$ delete symbol $j$ from each word
   (equivalently substitute $x_j=I$). By the degree-4 theorem on $M_3(F)$,
   if $D_jf\ne0$, then $D_jg=\mu_jD_jf$ for some $\mu_j\in F$; if $D_jf=0$,
   then $D_jg=0$.
4. **Singleton-fibre linkage:** if at one $j$ two distinct pair components
   $C,C'$ of $G_{\mathcal A}[S]$ each contain a word whose $D_j$-fibre in $S$
   is a singleton, then comparing that coefficient in
   $D_jg=\mu_jD_jf$ gives $\lambda_C=\mu_j=\lambda_{C'}$. More generally, if
   the component-link graph formed by all singleton fibres is connected,
   all $\lambda_C$ coincide and $g=\lambda f$.

## 3. The enlarged 46-delta pair graph

The accepted $38$ part-1 templates give an inverse-closed delta set
$D_{42}\subseteq S_5$ of size $42$ (verified against
`research/bd14/part3/ge79/adjacency.txt`). Four additional exact templates are
stored in `data/new_templates.json`; their deltas are
$$
20314,\quad 02413,\quad 13024,\quad 03142
$$
(and they are inverse-closed: $20314^{-1}=13024$,
$02413^{-1}=03142$). They are disjoint from $D_{42}$.

For each record the checker evaluates all $120$ words on two integer
$5$-tuples $T_X,T_Y$ differing in exactly one variable. It verifies:

1. only the two claimed words $a,b$ can have nonzero evaluation on either
   slice;
2. every nonzero evaluation is an integer multiple of one primitive
   $3\times3$ integer matrix $V$;
3. the $2\times2$ integer matrix $M$ of scalar multipliers has
   $\det M=\pm1$;
4. $a^{-1}b$ equals the stated delta.

Replacing the flexible variable by $uT_X+vT_Y$ makes every word value affine
in $(u,v)$ because every word contains that variable once. On the line, words
outside $\{a,b\}$ vanish identically and
$$
w_a=\text{scalar}\cdot V,\qquad w_b=\text{scalar}\cdot V.
$$
If the $2\times2$ scalar matrix is $M$ with $\det M=\pm1$, then vanishing of
$f$ on that two-parameter line forces vanishing of $g$ for all $(u,v)\in F^2$.
Over any field, inclusion of zero sets of two scalar linear forms in two
variables implies proportionality. Since $M$ is invertible over every field
and $V$ is primitive (hence nonzero mod every prime), this yields
$\alpha_a\beta_b=\alpha_b\beta_a$, valid in every characteristic.

Adjoining these four deltas gives a symmetric $46$-element set $D_{46}$ and a
$46$-regular graph $G_{46}=(G_{\mathcal A_{46}})$ on $S_5$.

### Spectra

Exact integer characteristic polynomials were recomputed from the adjacency
matrices for both graphs. For $G_{42}$:
$$
\begin{aligned}
\chi_{42}(x)={}&(x-42)(x-4)x^{10}(x+6)^{10}(x+2)^{17}\\
&\cdot(x^2-21x+55)^4(x^2-5x-29)^4(x^2-x-3)^4(x^2+3x-3)^4\\
&\cdot(x^2+6x-8)^5(x^3-6x^2-24x+32)^5
 (x^4+8x^3-2x^2-72x+40)^6,
\end{aligned}
$$
with all nontrivial roots of absolute value $<18$. The original $G_{42}$
connected-pair census has $2,520$ pairs and minimum external neighbourhood
$54$; its connected-triple census has $71,320$ triples and minimum external
neighbourhood $61$. For $G_{46}$:
$$
\begin{aligned}
\chi_{46}(x)={}&x^9(x-46)(x-1)^4(x+1)^6(x+3)^{10}\\
&\cdot(x^2-21x+18)^4(x^2-5x-26)^4(x^2+2x-9)^5(x^2+6x-9)^5\\
&\cdot(x^3-2x^2-29x+12)^5(x^3+8x^2-9x-114)^5\\
&\cdot(x^4+8x^3+9x^2-28x-10)^6.
\end{aligned}
$$
Exact rational real-root isolation verifies that every root other than $46$
satisfies $r^2<405$. Thus the spectral norm of $G_{46}$ on
$\mathbf 1^\perp$ is $<\sqrt{405}$.

## 4. Mixing inequality and external-neighbourhood minima

For disjoint $C,D\subseteq S_5$ of sizes $c,d$ with no edge between them,
expander mixing for the $46$-regular graph gives
$$
\frac{46cd}{120}\le \sqrt{405}\sqrt{cd(1-c/120)(1-d/120)},
$$
or, clearing denominators,
$$
46^2cd<405(120-c)(120-d). \tag{4.1}
$$

For a connected set $C$, let $N(C)$ be its external neighbourhood and define
$$
e_k=\min_{\substack{|C|=k\\ C\text{ connected}}}|N(C)|.
$$
Exact integer censuses give:
$$
\begin{array}{c|rrrrrrrrr}
k&1&2&3&4&5&6&7&8&9\\ \hline
e_k&46&56&63&64&71&74&78&80&82 .
\end{array}
$$

- $k=1,\dots,5$ are checked by exhaustive enumeration of all
  $\sum_{k=1}^5\binom{120}{k}$ subsets.
- $k=6$ is checked by enumerating all connected 6-subsets containing the
  identity. This suffices by left-transitivity of the left $S_5$ action on
  $G_{46}$ (left multiplication preserves $p^{-1}q$).
- For $k=7,8,9$ a bounded leaf-removal recursion is used. If $v$ is a
  spanning-tree leaf of a connected set $C$, then $C-v$ is connected and
  $|N(C-v)|\le |N(C)|+1$ (adding a vertex removes only that vertex from the
  old external neighbourhood and may add new vertices). Thus every connected
  $k$-set with boundary at most $B$ leaf-reduces to a connected $(k-1)$-set
  containing the identity with boundary at most $B+1$. The checker collects
  every such low-boundary level:
  $$
  \begin{array}{c|rrrrrr}
  \text{level}&6(\le81)&6(\le84)&7(\le80)&7(\le83)&8(\le82)&\text{extensions to next level}\\ \hline
  \#\text{sets}&1071&6001&224&1736&392&--
  \end{array}
  $$
  and obtains extension minima $78$ for size $7$, $80$ for size $8$, and
  $82$ for size $9$. Hence $e_7=78$, $e_8=80$, $e_9=82$, with no smaller
  boundary possible; witnesses exist in the output.

For any connected $C$ of size $c\ge k$, choosing a connected $k$-subset and
adding the remaining vertices one at a time gives
$$
|N(C)|\ge e_k-(c-k). \tag{4.2}
$$
We use the strongest available $k\le \min(c,9)$.

Now let $S$ induce a disconnected $G_{46}$-subgraph, let $C$ be a smallest
component of size $c$, and put $b=|S|-c$. Then $c\le b$, and every vertex of
$C$ has all $46$ neighbours either in $C$ or outside $S$, so
$$
46\le (c-1)+(120-|S|)=119-b,
\qquad\text{hence }b\le73. \tag{4.3}
$$
Also $N(C)\cap S=\varnothing$, so
$$
|N(C)|\le 120-|S|. \tag{4.4}
$$
The checker enumerates all integer pairs $(c,b)$ with
$1\le c\le b\le73$, $|S|=c+b\ge60$, satisfying (4.1), and discards a pair
when its lower bound from (4.2) exceeds (4.4). The exact surviving smallest
component sizes are:
$$
\begin{array}{c|ccccc}
|S|&60&61&62&63&64\\ \hline
\text{possible }c&1,2&1,2&1,2&1,2&1,2
\end{array}
$$
$$
|S|=65,\dots,74:\quad c=1\text{ only};\qquad
|S|\ge75:\quad\text{no disconnected support}.
$$
For $c\ge9$ the lower bound is $82-(c-9)=91-c$, which excludes all
non-singleton components for sizes $65$ and above and, together with
$e_3=63,\dots,e_8=80$, leaves only $c=1,2$ at sizes $60,\dots,64$.

## 5. Case $c=1$: isolated vertex

Normalize the isolated vertex $v$ to the identity word $01234$ by left
multiplication. Let
$$
Q=N_{\overline{G_{46}}}(01234)=V(G_{46})\setminus(\{01234\}\cup N(01234)),
$$
which has $73$ vertices. Write $S=\{v\}\sqcup T$ with $T\subseteq Q$ and
$|T|=|S|-1\ge59$, so at most $14$ vertices of $Q$ are omitted.

### 5.1 $T$ is connected

Exact integer max-flow on every nonadjacent pair of $Q$ gives local
vertex-connectivity at least $23$; a minimum-degree vertex supplies a cut of
size $23$, so
$$
\kappa(Q)=23.
$$
Deleting at most $14$ vertices therefore leaves $T$ connected.

Also, every nonidentity word sharing a $D_j$-deletion signature with $01234$
is a $G_{42}$-neighbour (hence a $G_{46}$-neighbour) of $01234$ (verified for
all five $j$). Therefore the $D_j$-fibre of $v$ in $S$ is a singleton for
every $j$.

### 5.2 $T$ necessarily has a singleton $D_j$-fibre

Call a subset of $Q$ **partner-closed** if no word has a singleton $D_j$-fibre
for any $j$. Starting from $Q$, iteratively delete every word that currently
has a singleton fibre at some $j$. For $Q$ the deletion rounds have sizes
$13$ and $2$, for a total of $15$ forced words; the remaining core has $58$
words. By induction, every partner-closed subset of $Q$ must omit every
iteratively forced word. (At the round in which $w$ is forced, $w$ is the
unique remaining word in one $D_j$-fibre; any partner-closed subset still
containing $w$ would need another word in that same fibre, impossible.)
Hence every partner-closed subset of $Q$ has size at most $58$.

Since $|T|\ge59$, $T$ is not partner-closed: there is some $j$ for which $T$
has a singleton $D_j$-fibre. As observed above, the $D_j$-fibre of $v$ is
also a singleton, in a different deletion signature. Singleton-fibre linkage
at that $j$ gives $\lambda_T=\mu_j=\lambda_{\{v\}}$, so $g=\lambda f$.

### 5.3 Independent dual-anchor certificate

There is also an independent linear-algebra certificate for the same branch.
In the old 77-vertex common non-neighbour set $C_{77}$ of $G_{42}$, exact
integer row elimination gives $15$ anchor vertices
$$
Z=\{10,22,36,37,39,52,53,57,62,75,79,81,97,98,99\}
$$
(with word indices in lexicographic order) and $15$ integer vectors $y_z$
satisfying
$$
y_z^{T} M=e_z\quad\text{on the }77\text{ columns of }C_{77},
$$
where $M$ is the $120\times120$ contraction matrix whose rows are all
$D_j$-deletion signatures. Thus for any $h\in K=\bigcap_j\ker D_j$
supported in $C_{77}$, $h_z=y_z^TMh=0$ for every anchor $z$. All entries of
$y_z$ are $0,\pm1$, so the identity holds over every field. Of these $15$
anchors, $13$ remain in the $73$-vertex set $Q$; at sizes $62,\dots,74$ at
most $12$ of them can be omitted. Writing $h=g-\lambda_vf$ (using
$\lambda_v=\mu_j$ for all $j$ from the singleton fibres of $v$) gives
$h\in K$ supported in $T$. If $h\ne0$, its support is all of $T$, so it cannot
vanish at any retained anchor; hence $h=0$. The forced-singleton argument of
§5.2 handles all sizes $60,\dots,74$, including the remaining $60,61$ cases,
without needing an anchor.

## 6. Case $c=2$: exhaustive singleton-fibre certificates

For $60\le |S|\le64$, when the smallest component $C$ has size $2$, it is an
edge of $G_{46}$. Put $C=\{a,b\}$. No other vertex of $S$ can be adjacent to
$a$ or $b$, so
$$
C\subseteq S\subseteq V(G_{46})\setminus N(C)=C\cup U,
$$
where $U$ has size $120-2-|N(C)|$, and $S$ is obtained by choosing
$|S|-2$ vertices of $U$. The checker enumerates every edge with
$|N(C)|\le120-|S|$ and every such choice. For each resulting support it
builds the pair components (always exactly two, of sizes $|S|-2$ and $2$),
computes all singleton $D_j$-fibres, and verifies that the component-link
graph is connected. The exact counts are:
$$
\begin{array}{c|r|r|r}
|S|&\text{edges used}&\text{supports certified}&\text{link failures}\\ \hline
64&120&120&0\\
63&120&7\,440&0\\
62&240&227\,040&0\\
61&240&4\,545\,600&0\\
60&420&67\,153\,980&0\\ \hline
\text{total}&&71\,934\,180&0
\end{array}
$$
Thus in every $c=2$ case all component ratios coincide and
$g=\lambda f$ over every field.

Combining Sections 4–6 proves the theorem for every $|S|\ge60$.

## 7. Independent corroboration from the swarm

- Member m10 produced the four templates and proved rigidity for
  $|S|\ge75$ using $G_{46}$; independently verified by the coordinator.
- Member m12 produced an independent $G_{42}$-only proof for sizes
  $64,\dots,78$ (`sizes 64–78` package, reproduced in ~44 s), with all $c=2$
  supports exhaustively singleton-linked. It does not use the four extra
  templates.
- The present package extends to all sizes $60,\dots,63$ by combining
  $G_{46}$, the exact $e_9=82$ bound, the 15-element forced singleton closure
  and exhaustive $c=2$ linkage.

## 8. Exact remaining wall

The theorem settles all supports of size at least $60$; previous parts settle
all supports of size at most $9$ (and parts 3–4 additionally settle the
$2\,785\,950$-support class $\mathcal C_{9,16}$ and the $2\,193\,360$-support
class $\mathcal E_{10,16}$ of sizes $9$–$16$). No counterexample to the
degree-5 statement was found.

The exact frontier left by this package is:
- disconnected supports of sizes $17,\dots,59$ not covered by the earlier
  classes;
- at size $59$, the integer mixing/boundary census leaves only $c=1$ or
  $c=2$. For $c=1$, the $15$-element forced closure can be deleted exactly:
  for each vertex $v$ there is one support $\{v\}\sqcup(Q_v\setminus R_*)$ of
  size $1+58=59$ whose remaining part is partner-closed, so singleton-fibre
  linkage does not settle these $120$ supports. The $c=2$ branch at size $59$
  was not enumerated here.
- Sizes $17,\dots,58$ are outside the proved tail bound.

## 9. Reproduction

From the project root, run:
```bash
bash research/bd14/part6/reproduce.sh
```
It rebuilds both graphs from templates, verifies all four new templates,
computes both characteristic polynomials and exact root bounds, checks all
external-neighbourhood minima and bounded recursions, verifies the vertex
connectivity flow certificate and the 15 dual-anchor vectors, and exhausts
the $c=2$ supports of sizes $60,\dots,64$. It exits $0$ in about 40 s and
ends with
```text
=== ALL BD-14 PART-6 EXACT CHECKS PASSED ===
```
