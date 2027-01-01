# BD-14: the maximal N(d) in the multilinear Nullstellensatz on M_d(F)

Exact checkers, certificates and proofs for the open question of
Ž. Bajuk, M. Brešar, P. Fagundes and A. Ioppolo, *f-zpd algebras and a
multilinear Nullstellensatz*, Journal of Algebra 647 (2024) 584--618, p. 618
(register row **BD-14**). Let $F$ be a field, $d\ge2$, and let $f,g$ be
multilinear polynomials of degree $m$ such that every zero of $f$ in
$M_d(F)^m$ is also a zero of $g$. The paper proves in Theorem 4.5 (p. 610)
that $m<2d-3$ forces $f$ and $g$ to be linearly dependent. The question on
p. 618 asks for the maximal $N(d)$ such that $m<N(d)$ forces $g=\lambda f+h$
with $\lambda\in F$ and $h$ a polynomial identity of $M_d(F)$.

The printed sentence on p. 618 says "$f$ is a linear combination of $g$",
which reverses the roles; Proposition 4.1 (p. 609) and the discussion on
p. 586 use $g=\lambda f+h$. This directory uses the form $g=\lambda f+h$.

## Results

Write $N_F(d)$ for the largest integer such that $Z(f)\subseteq Z(g)$ implies
$g=\lambda f+h$ for all $f,g$ in degree $m<N_F(d)$ over $F$.

1. **$N_F(2)=4$ for every field $F$.** Degrees 1, 2 and 3 force
   $g=\lambda f$. In degree 4, $f_4=[x_1,x_2][x_3,x_4]$ and
   $g_4=[x_3,x_4][x_1,x_2]$ have equal zero sets, and
   $g_4\notin Ff_4+\mathrm{PI}_{2,4}$, where $\mathrm{PI}_{2,4}=Fs_4$ over
   every field.
2. **$N_F(d)\ge4$ for every $d\ge2$ and every field $F$.** This follows from
   the degree-2 and degree-3 results on $M_2(F)$ by the injective
   multiplicative block embedding $M_2(F)\hookrightarrow M_d(F)$.
3. **$N_F(3)\ge5$ for every field $F$.** Degree 3 and degree 4 are proved over
   every field. Degree 4 uses 17 exact integer pair templates, the complete
   $S_4$ support-graph census (48 maximal disconnected supports in three
   orbits, maximum size 7) and contractions of the exceptional supports to
   degree 3.
4. **$5\le N_F(3)\le9$ for every field with $|F|>3$.** An explicit 360-term
   3-weak identity gives, by a Razmyslov transform, an explicit 1440-term
   multilinear central polynomial $c$ of degree 8 for $M_3(F)$ over every
   field. For $|F|>3$, the construction of Proposition 2.2 with $c$ gives a
   degree-9 pair $f,g$ with $Z(f)=Z(g)$ and $g\notin Ff+\mathrm{PI}_{3,9}$.
5. **Degree 5 on $M_3(F)$ holds over every field when
   $|\operatorname{supp}(f)|\le4$.** The 38 exact strong pair templates give
   proportionality when the support graph is connected; an exhaustive C++
   census shows every support of size 3 or 4 is either graph-connected or
   has an injective contraction $D_j$ ($x_j=I$), reducing to degree 4.
   There are 241,800 five-element supports not covered by these two
   criteria. The smallest example is
   $\{01234,01243,01324,03412,10234\}$.
6. **Support isolation for all $m\le2d-1$.** The matrix-unit prefix
   $E_{00},E_{01},E_{11},E_{12},\dots,E_{d-1,d-1}$ isolates every word over
   every field. Hence $\operatorname{supp}(g)\subseteq\operatorname{supp}(f)$
   and $\mathrm{PI}_{d,m}=0$ for all $m\le2d-1$.

## Proofs

### $N_F(2)=4$ and the degree-4 pair

For degree 2, write $f=\alpha x_1x_2+\beta x_2x_1$ and
$g=ax_1x_2+bx_2x_1$. If $f\ne0$, put $D=\operatorname{diag}(\alpha,-\beta)$.
Then $f(E_{12},D)=0$, so $g(E_{12},D)=(-\beta a+\alpha b)E_{12}=0$ and
$\alpha b=\beta a$, hence $g=\lambda f$. The cases $\alpha=0$ and $\beta=0$
are immediate. No division by 2 or by $|F|$ occurs.

For degree 3, matrix-unit tuples isolate the six words, so
$\operatorname{supp}(g)\subseteq\operatorname{supp}(f)$ and
$\mathrm{PI}_{2,3}=0$. On the six-cycle $123,132,312,321,231,213$, the
templates
$(E_{11}+E_{12},vE_{11}+uE_{12},E_{22})$ and
$(E_{11},E_{12}+vE_{22},E_{12}+uE_{22})$, and their relabellings, give
$f=(u\alpha_\sigma+v\alpha_\tau)E_{12}$ and
$g=(u\beta_\sigma+v\beta_\tau)E_{12}$. The elementary linear-form lemma
gives $\beta_\sigma/\alpha_\sigma=\beta_\tau/\alpha_\tau$ on adjacent
supported words. The distance-two templates and the opposite-pair templates
complete the six-cycle, so $g=\lambda f$.

For degree 4 on $M_2$, let $f_4=[x_1,x_2][x_3,x_4]$ and
$g_4=[x_3,x_4][x_1,x_2]$. Commutators in $M_2$ are traceless, and for
traceless $U,V\in M_2(F)$ one has $UV+VU=\operatorname{tr}(UV)I$ over
$\mathbb Z$. Hence $UV=0$ implies $VU=0$, and conversely. Thus
$Z(f_4)=Z(g_4)$. The matrix-unit evaluation matrix has 222 nonzero rows of
24 columns, and a $23\times23$ integer minor has determinant $-1$, so its
rank is 23 over every field and $\mathrm{PI}_{2,4}=Fs_4$. At
$(E_{11},E_{12},E_{22},-E_{21})$, one gets $f_4=-E_{11}$, $g_4=-E_{22}$ and
$s_4=0$; hence $g_4\notin Ff_4+\mathrm{PI}_{2,4}$. Degrees 1--3 give
$N_F(2)\ge4$ and this pair gives $N_F(2)\le4$.

### General $d$ and degree 4 on $M_3$

The block embedding $M_2(F)\to M_d(F)$ is injective, linear and
multiplicative (not unital for $d\ge3$), so it restricts zero-set inclusions
to $M_2(F)$ and gives $N_F(d)\ge4$ over every field.

For $M_3$ degree 3, two all-field proofs are verified in
`verify_m3_deg3.py`. For $M_3$ degree 4, support isolation gives support
inclusion. The 17 permutations in `templates.tsv` carry integer matrices
$Q_\delta,P_\delta,V_\delta$ such that replacing one variable by $Q_\delta$
leaves only $w_{\rm id}=V_\delta$ nonzero, while replacing it by $P_\delta$
leaves only $w_\delta=-V_\delta$ nonzero. Every coordinate of $V_\delta$ has
gcd 1, so this works in every characteristic. The support graph on $S_4$ is
17-regular and symmetric; its 48 maximal disconnected supports have maximum
size 7 and lie in three relabelling orbits. Connected supports follow by
path propagation; the two 4-word exceptional supports reduce by setting one
variable to $I$ and applying degree 3; the 7-word support reduces by two
contractions and the pair relations. Hence $N_F(3)\ge5$.

### $M_3$ degree 5 and the exact wall

`templates_m3_d5.tsv` has 38 exact integer templates with $2\times2$
coefficient determinant $\pm1$; their relative permutations and inverses
give 42 symmetric deltas and a connected Cayley graph on $S_5$. If the
support graph of $f$ is connected, the pair relations propagate the ratios
and give $g=\lambda f$. A support of size at most 4 has an injective
contraction $D_j$ unless it is connected. The C++ checker verifies all
280,840 size-3 and 8,214,570 size-4 supports. The 190,578,024 size-5 supports
have 241,800 uncovered by these criteria; the first is
$\{01234,01243,01324,03412,10234\}$. The full degree-5 statement remains
open.

### Degree-8 central polynomial and degree-9 pair

`w_terms.tsv` is the 360-term integer polynomial
$w(x_0,x_1,x_2,y_1,y_2,y_3)$, alternating in $y_1,y_2,y_3$ and cyclic in
$x_0,x_1,x_2$. The checker evaluates it on all $8^3\binom93=43,008$ tuples
of the traceless basis of $\mathfrak{sl}_3$ and matrix units, and on the
$9^3\binom93=61,236$ tuples including $I_3$ in characteristic 3; all values
are zero (or divisible by 3 for $I_3$). Thus $w$ vanishes on
$\mathfrak{sl}_3(F)$ in every characteristic. Substituting commutators for
$x_1,x_2$ and applying the Razmyslov transform around $x_0$ gives the
1440-term polynomial `c_terms.tsv`. The transform identity is proved in
`README`-level argument by nondegeneracy of the trace pairing: if
$\sum_j G_jyH_j=0$ for all $y$, then reversing gives
$\sum_j H_jyG_j=0$. Hence $c$ is scalar for every field, and the witness
tuples give $c(\dots,E_{33})=I$ and $c(\dots,E_{22})=-I$. The degree-9 pair
for $\alpha=1,\beta=2$ is recorded in `f9_Q_a1_b2.tsv` and
`g9_Q_a1_b2.tsv`; at the witness tuple it gives $f=E_{22}-E_{33}$ and
$g=E_{22}-2E_{33}$, so $g\notin Ff+\mathrm{PI}_{3,9}$.

## Reproduction

Dependencies: Python 3 with `sympy` and `numpy`; `g++` (C++17); `sha256sum`.
From this directory:

```bash
bash run_checks.sh
```

It verifies `SHA256SUMS`, copies `research/bd14/` to a scratch root, runs
`research/bd14/reproduce.sh`, compares the regenerated
`bd14-exact-output.txt` byte for byte with `outputs/bd14-exact-output.txt`,
verifies `SHA256SUMS` again, and prints
`ALL BD14 CHECKS PASSED`. The output ends with
`=== ALL BD-14 REPRODUCTION CHECKS PASSED ===`.

## Files

- `research/bd14/reproduce.sh` — reproduction chain.
- `research/bd14/verify_all_fields.py`, `templates.tsv` — $M_2$ degrees 1--3,
  $M_2$ degree 4, $\mathrm{PI}_{2,4}$, $M_3$ degree 4 and support checks.
- `research/bd14/verify_m3_deg3.py`, `f2_exhaustive_m3_deg3.py` — $M_3$
  degree 3.
- `research/bd14/templates_m3_d5.tsv`, `verify_m3_d5_templates.py`,
  `check_m3_d5_small_supports.cpp` — degree-5 templates and supports.
- `research/bd14/verify_m3_central.py`, `w_terms.tsv`, `c_terms.tsv`,
  `f9_Q_a1_b2.tsv`, `g9_Q_a1_b2.tsv` — degree-8 central polynomial and the
  degree-9 pair.
- `outputs/bd14-exact-output.txt` — exact captured output.

## Limits

- Full $M_3$ degree 5 remains open for supports of size at least 5; 241,800
  five-element supports are uncovered.
- The exact value of $N_F(3)$ is in $[5,9]$ for $|F|>3$; degrees 5--8 remain
  open, and for $\mathbb F_2,\mathbb F_3$ the upper bound 9 is not supplied.
- The endpoint $m=2d-3$ in Theorem 4.5 and the general $N(d)$ remain open.
- The 17 degree-4 templates and the degree-5 template data come from the
  programme's existing public preprint repository
  `abderrahim-lectures/zero-product-determined`; every matrix product and
  every claimed evaluation is rebuilt by the checkers in this directory.
