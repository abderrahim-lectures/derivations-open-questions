# BD-14 part 2: degree-5 multilinear Nullstellensatz on M_3(F) for supports of size at most five

Exact checkers, certificates and proof for the second part of the answer to
BD-14 (Ž. Bajuk, M. Brešar, P. Fagundes and A. Ioppolo, *f-zpd algebras and
a multilinear Nullstellensatz*, Journal of Algebra 647 (2024) 584--618,
p. 618). Let $F$ be any field, including $\mathbb F_2$, $\mathbb F_3$ and
every positive characteristic. Let $P_5(F)$ be the space of multilinear
noncommutative polynomials of degree $5$ in $x_0,\dots,x_4$, with word basis
$w_\sigma=x_{\sigma(0)}\cdots x_{\sigma(4)}$, $\sigma\in S_5$. For
$f,g\in P_5(F)$ write $Z_{M_3(F)}(f)\subseteq Z_{M_3(F)}(g)$ when
$f(A_0,\dots,A_4)=0$ implies $g(A_0,\dots,A_4)=0$ for all $A_i\in M_3(F)$.

## Theorem

For every field $F$ and every $f,g\in P_5(F)$ with
$\lvert\operatorname{supp}(f)\rvert\le5$,
$$Z_{M_3(F)}(f)\subseteq Z_{M_3(F)}(g)\quad\Longrightarrow\quad g=\lambda f
\quad\text{for some }\lambda\in F.$$

No characteristic or field-size condition occurs in the proof. Combined with
part 1 (`../bd14-multilinear-nullstellensatz/`), this settles every degree-5
support of size at most five over every field. The full degree-5 statement
for supports of size at least six remains open (see the wall below).

## Proof

Write $f=\sum_{\sigma\in S_5}\alpha_\sigma w_\sigma$,
$g=\sum_\sigma\beta_\sigma w_\sigma$, and $S=\operatorname{supp}(f)$.

1. **Inputs from part 1.** Support inclusion and $\mathrm{PI}_{3,5}=0$ hold;
   the 38 strong integer pair templates in `templates_m3_d5.tsv` give a
   symmetric delta set $A\subseteq S_5$ of size 42 such that
   $\sigma,\tau\in S$ and $\sigma^{-1}\tau\in A$ imply
   $\alpha_\sigma\beta_\tau=\alpha_\tau\beta_\sigma$. If the induced pair
   graph $G_A[S]$ is connected, these relations propagate
   $\beta_\sigma/\alpha_\sigma$ and give $g=\lambda f$. Also the degree-4
   theorem gives $D_jg=\lambda_jD_jf$ whenever $D_jf\ne0$, where $D_j$
   substitutes $x_j=I$. Part 1 covers every $S$ with size at most 4 and every
   connected pair graph.
2. **Components.** Suppose $|S|=5$ and $G_A[S]$ is disconnected. Each
   component $C_c$ has its own scalar $\lambda_c$ with
   $\beta_s=\lambda_c\alpha_s$ for $s\in C_c$; choose a root and propagate
   along a spanning tree, cancelling nonzero $\alpha$'s.
3. **Component-wise contraction lemma.** Call a deletion fibre of $D_j$ on
   $S$ singleton when it contains exactly one word of $S$. Suppose some $j$
   has a singleton $D_j$-fibre in every component $C_c$. The coefficient of
   $w_{D_js_c}$ in $D_jf$ receives only the term $\alpha_{s_c}$ and is
   nonzero, so $D_jf\ne0$ and $D_jg=\mu D_jf$. Comparing the coefficient at
   $s_c$ gives $\beta_{s_c}=\mu\alpha_{s_c}$, hence $\lambda_c=\mu$ for
   every component. Thus $g=\mu f$; outside $S$ both sides vanish by support
   inclusion.
4. **Exhaustive census.** `component_contraction_census.cpp` enumerates all
   $\binom{120}{5}=190\,578\,024$ five-element supports. Of these, 241,800
   are uncovered by the part-1 criteria, and every one is covered by the
   component-wise contraction lemma: 241,800 certificates are written.
   `verify_certificates.py` independently rebuilds the 38 templates, the
   pair graph and the deletion keys, and verifies all 241,800 certificates;
   zero remain.

The proof uses only integer arithmetic and divisions by coefficients
explicitly nonzero in the support. The first former wall support is
$S_0=\{01234,01243,01324,03412,10234\}$ with components
$\{01234,01243,01324,10234\}$ and $\{03412\}$; for $D_0$ each component has
a singleton fibre, so it is covered over every field, including
characteristic 2.

## Wall: supports of size at least 6

The theorem does not settle all degree-5 supports. An exact size-6 census is
recorded in `research/bd14/part2/wall/`: 3,652,745,460 six-supports contain
26,382,180 supports uncovered by the part-1 criteria and 6,240 remaining
after the component-wise criterion; under relabelling and reversal these
form 28 orbits, with representative
$\{01234,01243,01342,01432,23014,23104\}$. The complementary kernel
argument in `research/bd14/part2/contraction_composition/` shows that
$K=\bigcap_j\ker D_j$ has minimum support 8 and provides a contraction
composition lemma for connected contraction graphs. The interaction of
disconnected component structure and nonzero kernel elements $K\cap P[S]$
is the remaining obstruction. No counterexample was found.

## Reproduction

Dependencies: Python 3 (standard library only), `g++` (C++17) and
`sha256sum`. From this directory:

```bash
bash run_checks.sh
```

It verifies `SHA256SUMS`, copies `research/bd14/part2/` to a scratch root,
runs `research/bd14/part2/reproduce.sh`, compares the regenerated
`bd14-part2-exact-output.txt` byte for byte with
`outputs/bd14-part2-exact-output.txt`, verifies `SHA256SUMS` again, and
prints `ALL BD14 PART2 CHECKS PASSED`. The reproduction runs the exact
C++ census over all 190,578,024 five-element supports and the independent
Python certificate verifier; it uses no floating point or randomness.

## Files

- `research/bd14/part2/reproduce.sh` — reproduction command.
- `research/bd14/part2/component_contraction_census.cpp` — exhaustive
  five-support census and certificate generator.
- `research/bd14/part2/verify_certificates.py` — independent integer checker.
- `research/bd14/part2/templates_m3_d5.tsv` — the 38 strong pair templates.
- `research/bd14/part2/contraction_composition/` — complementary kernel and
  contraction-composition proof, checkers and output.
- `research/bd14/part2/wall/` — size-6 census, residual support list, orbit
  representatives and exploratory wall data.
- `outputs/bd14-part2-exact-output.txt` — exact captured output.
