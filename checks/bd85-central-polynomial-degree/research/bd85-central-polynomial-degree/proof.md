# BD-85 — minimal degree of a central polynomial of $M_d(F)$

**Date:** 2027-01-01. **Source item:** BD-85, from Bajuk--Brešar--Fagundes--Ioppolo,
*J. Algebra* 647 (2024) 584--618, p. 587 (`sources/BresarBajukFagundesIoppolo2024FZPD.txt`,
lines 180--184); register row `reports/conjectures.md` line 99.

**Outcome.** The exact value of $m_d(F)$ remains open in general (in particular for
$d\ge 4$), but this report settles the small cases and the all-field lower bound,
exposes a genuine field dependence in positive characteristic, and records the
precise remaining wall.  Main exact results:

| Class | Exact statement | Status |
|---|---|---|
| all fields, all $d\ge2$ | $m_d(F)\ge 2d$ (arbitrary zero-constant polynomials) | proved here, Theorem 1 |
| all fields, $d=2$ | $m_2(F)=4$ | proved here, Theorem 2 |
| char $0$, $d=3$ | $m_3=8$ | classical (Drensky--Kasparian), upper bound independently certified here |
| all fields, $d=3$ | $m_3(F)\le 8$ | proved here, Theorem 3 |
| $F=\mathbb F_2$, $d=3$ | $m_3(\mathbb F_2)=7$ | proved here, Theorem 4 |
| char $0$, $d=4$ | $8\le m_4\le 13$ in the literature; $m_4\ge 13$ in two variables | Drensky--Piacentini Cattaneo 1994; Drensky--Kostadinov 2026 |
| char $0$, $d\ge3$ | $2d\le m_d\le \min(d^2,(d-1)^2+4)=(d-1)^2+4$ | Drensky 1995 (upper) and Theorem 1 |
| positive char., general $d$ | $2d\le m_d(F)\le d^2$ | Theorem 1 and Formanek/Drensky survey |

In addition, an external 2026 computational database and a Lean formalization
claim a degree-12 central polynomial for $M_4$ over characteristic $0$, which
would refute Formanek's conjectured value $13$ at $n=4$ and give $m_4=12$ if the
database's certified zeros through degree 11 are accepted.  Those are unreviewed
external claims; they are reported in Section 6 with their exact status and are
not used in the proofs of Theorems 1--4.

One command reproduces every exact check in this report:
```bash
bash research/bd85-central-polynomial-degree/reproduce.sh
```
The saved exact output is `results/bd85-central-polynomial-degree-exact-output.txt`.
Checkers and data are in `research/bd85-central-polynomial-degree/`.

## 1. Source, definitions, and the field-dependence issue

Let $F$ be a field and $d\ge2$.  A noncommutative polynomial
$c(x_1,\ldots,x_n)\in F\langle X\rangle$ with zero constant term is a
*central polynomial* of $M_d(F)$ if:
1. $c(a_1,\ldots,a_n)\in Z(M_d(F))=F I_d$ for all $a_1,\ldots,a_n\in M_d(F)$, and
2. $c$ is not a polynomial identity of $M_d(F)$ (it does not vanish on all
   tuples of matrices).

The total degree is the maximum word length; neither homogeneity nor
multilinearity is assumed in the source definition.  Let $m_d(F)$ be the
minimum degree of such a polynomial.  The source (p. 587) states that central
polynomials exist for every $d\ge2$, that what it calls $m_d$ is open, and that
$$2d\le m_d\le d^2 .$$
The source does not assume $F$ infinite or of characteristic $0$ in this
sentence.  We keep the dependence on $F$ explicit: over finite fields, central
polynomials are polynomial *functions* on a finite set, and a polynomial can
be central on $M_d(\mathbb F_q)$ without remaining central in an extension
field.  For example, over $\mathbb F_2$,
$$c(x)=x^2+x^4$$
takes only scalar values on all 16 matrices of $M_2(\mathbb F_2)$ (it is
nonzero with value $I_2$ at two matrices), but at $A=uE_{22}$ with
$u^2+u+1=0$ in $\mathbb F_4$ one has $c(A)=E_{22}$, which is not scalar.
Thus scalar extension and algebraic-closure multilinearization are invalid for
arbitrary finite-field central polynomials.  This is why Sections 2 and 3 use
matrix finite differences and direct finite-field certificates instead.

## 2. All-field lower bound: $m_d(F)\ge 2d$ (Theorem 1)

The argument works over every field and for arbitrary nonhomogeneous
polynomials.  It is a finite-difference polarization of a top multidegree
component.

### 2.1 Matrix finite differences and polarization

Let $f$ be multihomogeneous of total degree $m$ and multidegree
$a=(a_1,\ldots,a_n)$, $\sum_i a_i=m$.  For a word $w$, let $P(w)$ be the sum
of all words obtained by assigning fresh labels $x_{i,1},\ldots,x_{i,a_i}$ to
the $a_i$ occurrences of $x_i$ in $w$ and permuting within each group, and
extend $P$ linearly.  Every word of $P(f)$ uses each of the $m$ fresh variables
exactly once.

**Lemma 1 (nonvanishing).** If $f\ne0$ is multihomogeneous, then $P(f)\ne0$ in
every characteristic.  Indeed, collapsing all fresh labels $x_{i,r}$ back to
$x_i$ recovers the unique original word; supports of $P(w)$ and $P(w')$ are
disjoint for $w\ne w'$, so no cancellation is possible.

**Lemma 2 (finite-difference evaluation).** For multihomogeneous $f$ of
multidegree $a$,
$$P(f)(A_{i,r})=\sum_{S_1\subseteq[a_1]}\cdots\sum_{S_n\subseteq[a_n]}
(-1)^{m-\sum_i|S_i|}
f\!\left(\sum_{r\in S_1}A_{1,r},\ldots,\sum_{r\in S_n}A_{n,r}\right).$$
More generally, applying these order-$m$ finite differences to any polynomial
$c$ of total degree at most $m$ kills all components of degree $<m$ and every
top-degree component whose multidegree is not $a$, leaving $P(c_a)$.  Every
term on the right is an integer linear combination of evaluations of $c$ on
matrices over the same field $F$; hence if $c$ is scalar-valued (or a
polynomial identity), then $P(c_a)$ is scalar-valued (or a polynomial identity)
over the same field $F$.

Consequently, if $c$ has total degree $m$ and $c_a\ne0$ is a top multidegree
component, $P(c_a)$ is a nonzero multilinear polynomial in exactly $m$ fresh
variables, scalar-valued over $F$.  This avoids all interpolation and scalar
extension assumptions.

### 2.2 Minimal identities

**Minimal degree.**  Over every field $F$ and every $d\ge2$, $M_d(F)$ has no
nonzero multilinear polynomial identity of degree $r<2d$.  For the staircase
matrix units
$$E_{11},E_{12},E_{22},E_{23},E_{33},\ldots,E_{d-1,d},E_{dd},$$
the product in the displayed order is nonzero and the product in every other
order is zero, so a multilinear polynomial of degree $r\le2d-1$ with a
nonzero word cannot vanish on the corresponding prefix tuple.  For an
arbitrary nonhomogeneous identity of degree $r<2d$, Lemmas 1--2 applied to a
nonzero top multidegree component produce a nonzero multilinear identity of
degree $r$, a contradiction.  Hence the same minimal degree $2d$ holds for
arbitrary polynomial identities over every field.

**Multilinear Amitsur--Levitzki uniqueness.**  For every field $F$,
$$\operatorname{PI}^{\mathrm{ML}}_{d,2d}(F)=F\,s_{2d},\qquad
s_{2d}=\sum_{\sigma\in S_{2d}}\operatorname{sgn}(\sigma)x_{\sigma(1)}\cdots x_{\sigma(2d)}.$$
This standard minimal-identity statement is recorded in
Blachar--Matzri--Rowen--Vishne, Section 3.2 (and originates in
Amitsur--Levitzki, *Minimal identities for algebras*, 1950); over
$\mathbb Q,\mathbb F_2,\mathbb F_3,\mathbb F_5,\mathbb F_7$ the $d=2$ case is
independently certified by `supplement/verify_al_d2.py` (rank $23$ of the
$1024\times24$ matrix-unit constraint matrix, nullity $1$).

### 2.3 Proof of Theorem 1

Suppose $c$ is a central non-PI polynomial on $M_d(F)$ of degree
$m\le2d-1$.  Choose a nonzero top multidegree component $c_a$.  By Lemmas 1--2,
$C=P(c_a)$ is a nonzero multilinear polynomial of degree $m$ that is
scalar-valued over $F$.  Since $m<2d$, $C$ is not a polynomial identity by
minimal PI degree; hence $C$ is a multilinear central polynomial of degree $m$.

Let $y$ be a fresh variable and set $G=[C,y]=Cy-yC$, a multilinear identity of
degree $m+1\le2d$.  If $G=0$ as a formal polynomial, then $C=0$: the words of
$Cy$ end in $y$ and those of $yC$ begin in $y$, and $y$ does not occur in $C$,
so the two supports are disjoint.  Thus $G\ne0$; minimal PI degree forces
$m+1=2d$ and $m=2d-1$.  Multilinear uniqueness gives $G=\lambda s_{2d}$ with
$\lambda\ne0$.  But $C$ has at most $m!$ monomials, so $G=[C,y]$ has at most
$2m!$ monomials, while $\lambda s_{2d}$ has exactly $(2d)!$ distinct
nonzero monomials.  This would require
$$(2d)!\le 2(2d-1)!,$$
i.e. $d\le1$, impossible for $d\ge2$.  Therefore no central polynomial of
degree $<2d$ exists and $m_d(F)\ge2d$ for every field $F$.  $\square$

**Obstruction to the next step.**  At degree $m=2d$, the top polarization can
be a polynomial identity even when $c$ is a non-PI central polynomial; the
example is $c(x)=x^2+x^4$ on $M_2(\mathbb F_2)$, whose top polarization is the
degree-4 standard polynomial $s_4$ (a PI), while $c$ itself is central and
non-PI.  For $m=2d+1$ the commutator $[C,y]$ has degree $2d+2$ or higher and
falls outside the degree-$2d$ uniqueness theorem.  Hence this proof does not
give $m_d(F)\ge2d+1$ for general $d$.

## 3. The case $d=2$: $m_2(F)=4$ over every field (Theorem 2)

**Upper bound.**  The polynomial
$$c(x_1,x_2)=[x_1,x_2]^2=(x_1x_2-x_2x_1)^2$$
has degree $4$ and zero constant term.  For $2\times2$ matrices, every
commutator $U=[A,B]$ has trace zero, and for
$U=\begin{pmatrix}a&b\\ c&-a\end{pmatrix}$ direct expansion gives
$U^2=(a^2+bc)I_2$.  Thus $c(A,B)$ is scalar in every characteristic.  At
$(A,B)=(E_{12},E_{21})$, $[A,B]=E_{11}-E_{22}$ and $[A,B]^2=I_2\ne0$ in every
characteristic.  Hence $m_2(F)\le4$.

**Lower bound.**  We show directly that no nonzero central polynomial of total
degree at most $3$ exists over any field.  Order the $39$ nonconstant words in
three variables of lengths $1,2,3$.  Use the eleven integer matrices
$Z,I,E_{11},E_{12},E_{21},E_{22},D_{12}=\operatorname{diag}(1,2),
U=\begin{pmatrix}1&1\\0&1\end{pmatrix},
L=\begin{pmatrix}1&0\\1&1\end{pmatrix},
G=\begin{pmatrix}1&2\\3&4\end{pmatrix},
D_{23}=\operatorname{diag}(2,3)$.
Evaluating all $39$ words on all $11^3$ triples and imposing the three
centrality conditions (off-diagonal entries $01,10$ and diagonal difference
$00-11$) gives $2849$ nonzero integer rows.  Two explicit $39\times39$ minors
$A,B$ have exact determinants
$$\det A=-729=-3^6,\qquad \det B=-512=-2^9,\qquad \gcd(729,512)=1.$$
Thus for every characteristic $p$ at least one of the two minors is nonzero
modulo $p$ (in characteristic $0$ both are), so the constraint matrix has full
column rank $39$ over every field.  Hence a central polynomial of degree at
most $3$ in three variables has all coefficients zero.

For a central polynomial $c$ of degree at most $3$ in arbitrarily many
variables, choose any monomial $w$ occurring in $c$ and set all variables
outside the support of $w$ to zero.  The resulting polynomial $c_S$ in at most
three variables is still central (a specialization of a scalar-valued
polynomial), and the coefficient of $w$ survives.  By the full-rank result
$c_S=0$, so the coefficient of $w$ is zero.  As $w$ was arbitrary, $c=0$.
Therefore $m_2(F)\ge4$ and hence $m_2(F)=4$ for every field $F$.

The exact integer certificate and its verification are in
`m2_all_fields/verify_m2.py`; the checker recomputes the $2849$ rows, both
determinants by Bareiss elimination and by SymPy, and the upper-bound
identities.  This proof does not use multilinearization, field size, or
algebraic closure.

## 4. The case $d=3$

### 4.1 All-field upper bound $m_3(F)\le8$ (Theorem 3)

Let $w=w(x_0,x_1,x_2,y_1,y_2,y_3)$ be the $360$-term integer polynomial
generated by the $20$ signed seed words in `m3_degree8_upper/proof.md`, with
weak $3$-cycle symmetry in $x_0,x_1,x_2$ and alternating strong symmetry in
$y_1,y_2,y_3$.  The checker verifies that $w$ vanishes on all
$8^3\binom93=43008$ tuples from the $\mathbb F$-basis
$\{E_{11}-E_{22},E_{22}-E_{33}\}\cup\{E_{ij}:i\ne j\}$ of $\mathfrak{sl}_3(F)$
and matrix units in the strong slots, over $\mathbb Z$; hence $w$ is a weak
identity for every field $F$.

Put
$$f=w\bigl(x_0,[u,v],[s,t],y_1,y_2,y_3\bigr),$$
which is multilinear of degree $8$ and vanishes whenever the first argument is
traceless.  Write $f=\sum_i A_i x_0 B_i$ and let
$c=\sum_i B_i x_0 A_i$ be its Razmyslov reversal (a $1440$-term multilinear
polynomial, coefficients $\pm1$, listed in `m3_degree8_upper/c_terms.tsv`).
The reversal lemma: if $p(x,\mathbf u)$ vanishes for every traceless $x\in
M_3(F)$ then $p^*(y,\mathbf u)$ is scalar for every $y$.  Proof: set
$q(y,z,\mathbf u)=p([y,z],\mathbf u)=0$.  Reversing around $y$ gives
$q^*(y,z,\mathbf u)=[z,p^*(y,\mathbf u)]$.  Reversal preserves the zero
function over every field: writing $q=\sum_j G_j y H_j$, for every $T$ the
trace pairing gives
$0=\operatorname{tr}((\sum_jG_jXH_j)T)=\operatorname{tr}((\sum_jH_jTG_j)X)$
for all $X$, so $\sum_jH_jTG_j=0$ because the trace pairing is nondegenerate
over every field; setting $T=X$ shows $q^*=0$.  Then $[z,p^*(y,\mathbf
u)]=0$ for all $z$ implies $p^*(y,\mathbf u)\in F I_3$.  No interpolation or
field-size assumption is used.

The checker verifies exact integer witnesses
$c(E_{13},E_{11},E_{21},E_{31},E_{11},E_{11},E_{12},E_{33})=I_3$ and
$c(\ldots,E_{22})=-I_3$ (all nonzero contributions are printed), so $c$ is
non-PI over every field, including characteristic $2$.  Therefore
$m_3(F)\le8$ for every field $F$.

### 4.2 Characteristic $0$: $m_3=8$

The lower bound $m_3\ge8$ in characteristic $0$ is classical:
Drensky--Kasparian constructed a degree-$8$ multilinear central polynomial
for $M_3$ over characteristic $0$ and showed no central polynomial of lower
degree exists (Comm. Algebra 13 (1985) 745--752, Zbl 0556.16007; the
lower-degree exclusion is also attributed to their 1983 paper on degree-$8$
identities and Kasparian's 1984 master thesis; see zbMATH reviews and
Drensky--Kostadinov, arXiv:2601.07750v2, Introduction).  Combined with the
independent all-field certificate above,
$$m_3(K)=8\quad\text{for every field }K\text{ of characteristic }0.$$
For positive characteristic the characteristic-$0$ lower bound does not
automatically apply, and indeed fails at $\mathbb F_2$ (Theorem 4 below).

### 4.3 Exact finite-field value $m_3(\mathbb F_2)=7$ (Theorem 4)

**Upper bound.**  Let $c=c_6+c_7$ over $\mathbb F_2$ in two variables $x,y$,
with all $28$ coefficients equal to $1$:
$$c_6=xxyxyy+xxyyyx+xyxxyy+xyyyxx+yxxyxy+yxyxxy+yyxxyx+yyxyxx,$$
$$c_7=xxyxyyy+xxyyxyy+xxyyyxy+xxyyyyx+xyxxyyy+xyyxxyy+xyyyxxy+xyyyyxx
+yxxyxyy+yxxyyxy+yxxyyyx+yxyxxyy+yxyyxxy+yxyyyxx+yyxxyxy+yyxxyyx
+yyxyxxy+yyxyyxx+yyyxxyx+yyyxyxx.$$
The last $20$ words are also listed in
`m3_f2_exact/data/f2_m3_central_deg7.txt` and
`m3_f2_degree7/coefficients-from-m11.txt`.  It has $8$ words of degree $6$
(multidegree $(3,3)$) and $20$ words of degree $7$ (multidegree $(4,3)$).
Exhaustive evaluation on all $512^2=262144$ pairs in $M_3(\mathbb F_2)^2$
gives only scalar values: $0$ or $I_3$, with $53760$ nonzero pairs.  For
example at the encoded pair $(A,B)=(10,70)$ (binary matrices
$A=\begin{pmatrix}0&1&0\\1&0&0\\0&0&0\end{pmatrix}$,
$B=\begin{pmatrix}0&1&1\\0&0&0\\1&0&0\end{pmatrix}$) one gets $c(A,B)=I_3$.
Thus $m_3(\mathbb F_2)\le7$.

**Lower bound (no degree $\le6$).**  For a polynomial $f$ and subset $T$ of
its variables, let $f_{[T]}$ set all variables outside $T$ to zero.  If $f$
is scalar-valued, so is $f_{[T]}$; the exact-support component
$$f_S=\sum_{T\subseteq S}(-1)^{|S|-|T|}f_{[T]}$$
is scalar-valued and is precisely the sum of the monomials whose variable
support is exactly $S$.  Also $f=\sum_S f_S$; if $f$ is not a PI, some $f_S$
is not a PI.  Since total degree is at most $6$, such $f_S$ has full support
in $r\le6$ variables.

For each $r=1,\ldots,6$ the checker evaluates a complete basis of full-support
words of length $\le6$ in $r$ variables on recorded tuples and computes the
rank over $\mathbb F_2$ of the $8$ scalar-matrix constraints per tuple.  Any
central polynomial on that basis must lie in the kernel; the results are:

| arity $r$ | full-support words | recorded tuples | rank over $\mathbb F_2$ | kernel |
|---:|---:|---:|---:|---|
| 1 | 6 | 3 | 6 | 0 |
| 2 | 114 | 22 | 114 | 0 |
| 3 | 732 | 95 | 732 | 0 |
| 4 | 1824 | 231 | 1824 | 0 |
| 5 | 1920 | 241 | 1920 | 0 |
| 6 | 720 | 92 | 719 | span of all-ones vector |

For $r\le5$ the kernel is zero, so no central full-support polynomial exists.
For $r=6$, the one-dimensional kernel is spanned by the all-ones vector,
which is the standard polynomial $s_6$ in characteristic $2$ (all signs are
$+1$).  The checker evaluates $s_6$ on all $9^6=531441$ matrix-unit
$6$-tuples and gets zero; since $s_6$ is multilinear, matrix units are a
basis of $M_3(\mathbb F_2)$, so $s_6$ is a polynomial identity.  Hence no
central non-PI polynomial of degree at most $6$ exists in any number of
variables, proving $m_3(\mathbb F_2)\ge7$.  Combining with the example,
$$\boxed{m_3(\mathbb F_2)=7.}$$

This disproves the statement "$m_3=8$ over every field" under the source's
arbitrary-polynomial definition and shows that $m_d$ genuinely depends on the
field.  It leaves open $m_3(\mathbb F_3)$ (we have only $6\le m_3(\mathbb F_3)
\le8$, and the one-variable spaces vanish through degree $8$) and positive
characteristic infinite fields.

### 4.4 Finite-field one-variable data (auxiliary)

Over $\mathbb F_2$, the one-variable central functions on $M_3(\mathbb F_2)$
vanish through degree $9$; at degree $10$ the space is $1$-dimensional,
spanned by
$$p(x)=x^4+x^5+x^6+x^8+x^9+x^{10},$$
which is $0$ on $464$ matrices and $I_3$ on $48$ of the $512$ matrices.  Over
$\mathbb F_3$, the one-variable PI and central spaces vanish through degree
$8$.  These are one-variable statements only (checked by
`finite_fields_m3/verify_minimal_classes.py`); they are not used in the
multivariable Theorem 4.

## 5. The cases $d\ge4$, characteristic $0$

### 5.1 Literature bounds before the 2026 external claims

- **Upper bounds.**  Formanek (1972) and Halpin (1983) give degree $d^2$ over
  every field (Drensky's survey arXiv:2007.13634v2, Theorem 3.2, and Section 3).
  In characteristic $0$, Drensky--Piacentini Cattaneo (J. Algebra 168 (1994)
  469--478, Zbl 0834.16020) construct degree $13$ for $M_4$; Drensky (Israel
  J. Math. 92 (1995) 235--248, Zbl 0841.16027) constructs degree $(d-1)^2+4$
  for $M_d$, $d\ge3$, characteristic $0$.  Thus in characteristic $0$,
  $$2d\le m_d\le(d-1)^2+4\qquad(d\ge3),$$
  which equals $8$ at $d=3$, $13$ at $d=4$, $20$ at $d=5$.
- **Two-variable exclusion for $M_4$.**  Drensky--Kostadinov,
  arXiv:2601.07750v2 (2026), prove that $M_4(K)$ over characteristic $0$ has
  no central polynomial in **two variables** of degree $\le12$ (and no
  polynomial identity in two variables of degree $\le12$).  They explicitly
  state that degree $12$ in an arbitrary number of variables is open in their
  paper.  Their Corollary 3.5 reduces the two-variable search via Specht
  modules and Bergman's theorem to finite systems (Propositions 4.2, 4.4,
  4.6).  We did not reproduce those linear-system computations.
- **Formanek's conjecture.**  The conjecture is
  $$m_d=\frac{d^2+3d-2}{2}\quad\text{in characteristic }0.$$
  It is true for $d=2,3$ ($4$ and $8$), predicts $13$ for $d=4$ and $19$ for
  $d=5$, and agrees with Drensky's bound only at $d=3,4$; for $d\ge5$ the
  difference is $(d-3)(d-4)/2>0$.  No proof for $d\ge4$ was located in
  zbMATH-indexed literature.

### 5.2 External 2026 computational claims (unreviewed)

The following sources postdate the July 2026 revision of
arXiv:2601.07750 and are recorded as external claims, not as reproved results:

1. **Schützer--Talpo database.**  W. Schützer and H. L. Talpo, *Certified
   computation of low-degree polynomial identities of matrix algebras*
   (manuscript in preparation, 2026); W. Schützer, *Matrix Algebras Identity
   Tables*, database version 2026-11-10,
   https://www.dm.ufscar.br/profs/waldeck/pi/, Zenodo DOI
   10.5281/zenodo.23807359 (dataset record 23807360, published 2026-10-30).
   We downloaded `central-records.csv`, `m3.csv`, `m4.csv`, `m5.csv` and the
   documentation; `external_schutzer/summarize_schutzer.py` checks their
   SHA-256 hashes and extracts:
   - $M_4$: for degrees $8,9,10,11$ all $p(d)=22,30,42,56$ partitions appear
     with certified interval $[0,0]$ (zero central quotient).  In degree $12$
     the following four partitions have certified exact multiplicity $1$:
     $(2^6)$, $(3,2,2,2,2,1)$, $(3,3,2,2,1,1)$, $(3,3,3,1,1,1)$.
     One further partition $(6,2,1,1,1,1)$ has interval $[0,1]$.  If the
     database's upper-bound certificates are accepted, this gives
     $m_4(K)=12$ for characteristic $0$ and refutes Formanek's prediction
     $13$ at $d=4$.  The Zenodo `certificates.zip` audit
     `results/m4-degree12-certification-audit-20261026.json` claims the
     $(2^6)$ case is exact with nonidentity value $50720 I_4$ and states
     explicitly "external mathematical review: not yet obtained".
   - $M_5$: the database records certified zero for all partitions in degrees
     $10$--$13$ (degrees $9$ mostly unrecorded but $2d=10$ already excludes
     it), open intervals in degrees $14,15$, and a certified lower bound $1$
     (interval $[1,20]$) in degree $16$ for shape $(2^8)$.  Thus its tables
     support $14\le m_5\le16$ in characteristic $0$ (if accepted), below
     Formanek's predicted $19$.
   - $M_3$, $M_2$: the database also records the known positive central
     components in degree $8$ for $M_3$ and degree $4$ for $M_2$, consistent
     with Section 4; its $M_3$ central quotient is zero in degrees $6,7$.
   - Schützer's website additionally conjectures that the shape $(2^{2r-2})$
     occurs in degree $4(r-1)$ for $M_r$ and that this is minimal; it is
     verified there only for $r=2,3,4,5$ within the stored tables, not proved
     uniformly.
2. **Left-to-Solve Lean formalization.**  The page
   https://lefttosolve.com/p/arxiv-2601.07750 (result dated 2026-12-12,
   GitHub PR https://github.com/lefttosolve2/open-math-agents/pull/264671)
   reports that Lean accepted a refutation of the universal Formanek
   statement at $n=4$ via a two-color alternating degree-twelve polynomial
   over $\mathbb Q$.  The diff (3334 lines) was inspected; we did not compile
   it because it imports `OMAStatements`, which is not in this checkout.  It
   independently corroborates the existence claim $m_4\le12$ in
   characteristic $0$ but is not peer-reviewed and not checked here.

**Conservative reading.**  Without relying on the external claims, the proven
literature bounds are $8\le m_4\le13$ in characteristic $0$ (with the
two-variable exclusion of degree $\le12$ from Drensky--Kostadinov) and
$10\le m_5\le20$.  With the external 2026 claims accepted, they become
$m_4=12$ and $14\le m_5\le16$ in characteristic $0$, and Formanek's
conjecture fails already at $d=4$.  This report keeps both readings distinct.

## 6. Positive characteristic for general $d$

For every field $F$ and $d\ge2$, Theorem 1 gives $m_d(F)\ge2d$, while
Formanek's construction (Drensky survey Theorem 3.2, valid over every field)
gives $m_d(F)\le d^2$.  Drensky's $(d-1)^2+4$ construction is stated over
characteristic $0$.  Brešar--Drensky's lifting theorem
(arXiv:1205.5053, Theorem 3/Corollary 4) takes a multihomogeneous central
polynomial over an infinite field of characteristic $p$ to a prime-field
component of the same degree, central over every field of characteristic
$p$; it does not lower the degree and does not apply to arbitrary polynomials
over finite fields.  No general construction below $d^2$ in positive
characteristic was located.  For $d=3$ the finite-field value is
$m_3(\mathbb F_2)=7$ (Theorem 4) while characteristic $0$ has $8$; over
$\mathbb F_3$ we only have $6\le m_3(\mathbb F_3)\le8$.

## 7. Exact certificates and reproduction

Everything below is deterministic exact arithmetic (integer, rational, or
finite-field); no floating point and no randomized checks are used in the
certified results.

| Check | Location | What is verified |
|---|---|---|
| $m_2=4$ all fields | `research/bd85-central-polynomial-degree/m2_all_fields/verify_m2.py` | $2849$ integer rows, fractions-minors $-729$ and $-512$ gcd $1$, all-characteristic rank $39$, degree-4 polynomial |
| $m_3\le8$ all fields | `.../m3_degree8_upper/verify_m3_degree8.cpp` + `w_terms.tsv`, `c_terms.tsv` | weak identity on $43008$ tuples, Razmyslov reversal to $1440$ terms, witnesses $\pm I_3$ |
| $m_3(\mathbb F_2)=7$ | `.../m3_f2_exact/verify_f2_m3.cpp` + `data/` | full-support ranks $1$--$5$, rank $719$ at arity $6$, $s_6$ on $531441$ tuples, degree-7 example on $262144$ pairs |
| duplicate degree-7 example | `.../m3_f2_degree7/verify_m3_f2_degree7.cpp` | independent bit-arithmetic evaluation of the $28$ terms on all $262144$ pairs |
| one-variable $M_3(\mathbb F_2)/\mathbb F_3$ | `.../finite_fields_m3/verify_minimal_classes.py` | minimal-polynomial classes $13$ and $36$, ranks through degree $10$/$8$ |
| $M_2$ degree-4 AL uniqueness, char-2 rank audit | `.../supplement/verify_al_d2.py`, `audit_degree7.py` | rank $23$ nullity $1$ over $\mathbb Q,\mathbb F_2,\mathbb F_3,\mathbb F_5,\mathbb F_7$; valid rank $42$ vs invalid $48$ in char $2$ |
| external Schützer tables | `.../external_schutzer/summarize_schutzer.py` + four CSVs | SHA-256 integrity and exact extracted table values quoted in Section 5.2 |
| literature log | `.../literature/search-log.md` | zbMATH/web queries, located sources, negative results |

The top-level reproduction script runs all seven blocks in about $27$ seconds
and ends with `=== ALL BD-85 REPRODUCTION CHECKS PASSED ===`.
The saved output is `results/bd85-central-polynomial-degree-exact-output.txt`.
Data-file SHA-256 values are checked by the scripts; key ones are also listed
in `research/bd85-central-polynomial-degree/SHA256SUMS` (created with the
deliverable).

## 8. Exact remaining wall

1. **General $d$ and $d\ge4$ in characteristic $0$.**  The exact value of
   $m_d$ is not proved beyond $d=3$ in peer-reviewed literature.  The
   literature gap for $m_4$ before the 2026 preprint was $8\le m_4\le13$;
   arXiv:2601.07750v2 rules out degree $\le12$ only in two variables and
   explicitly leaves degree $12$ in more variables open.  The external 2026
   database and Lean claim a degree-12 example (and database zeros through
   degree $11$), which would settle $m_4=12$ over characteristic $0$; they
   require independent refereed verification and explicit polynomial
   coefficients not included in the downloadable tables.  For $d\ge5$ even
   the external data leave open intervals ($m_5\in[14,16]$ externally, no
   uniform construction below $(d-1)^2+4$ or $d^2$).
2. **Formanek's formula.**  Conjectured $m_d=(d^2+3d-2)/2$ in characteristic
   $0$; true for $d\le3$, false at $d=4$ and $d=5$ if the external 2026
   claims are accepted.  No proof or uniform construction for general $d$ is
   known; Schützer's $4(d-1)$ pattern is a conjecture checked only in small
   stored degrees.
3. **Positive characteristic $d\ge3$.**  Exact values are known only for
   $d=2$ (all fields: $4$), $d=3$ characteristic $0$ ($8$), and
   $m_3(\mathbb F_2)=7$.  For $\mathbb F_3$ and larger/infinite positive
   characteristic fields only $2d\le m_d\le d^2$ (and $6\le m_3\le8$ for
   $d=3$) is proved.  The obstruction to improving the lower bound is
   structural: at degree $m=2d$ the top polarization may become a PI (as
   $x^2+x^4\mapsto s_4$ over $M_2(\mathbb F_2)$ shows), and at $2d+1$ the
   commutator argument leaves the degree-$2d$ uniqueness theorem.
4. **Finite fields vs. infinite fields.**  Because a polynomial identity on
   $M_d(\mathbb F_q)$ is only a function identity on a finite set, arbitrary
   nonhomogeneous polynomials can be central on $M_d(\mathbb F_q)$ without
   being central after scalar extension.  The source's statement
   $2d\le m_d\le d^2$ should therefore be read with its field $F$ fixed (or
   restricted to infinite fields for homogeneous/multilinear methods); the
   value can differ, as $m_3(\mathbb F_2)=7<8=m_3(\overline{\mathbb Q})$
   proves.

## 9. References located and used

Links are given as `https://` where an address was confirmed; local texts are
in `sources/` or the downloaded scratch copies recorded in
`literature/search-log.md`.

- Ž. Bajuk, M. Brešar, P. Fagundes, A. Ioppolo, *$f$-zpd algebras and a
  multilinear Nullstellensatz*, J. Algebra 647 (2024) 584--618, DOI
  [10.1016/j.jalgebra.2024.02.035](https://doi.org/10.1016/j.jalgebra.2024.02.035);
  local `sources/BresarBajukFagundesIoppolo2024FZPD.txt`, p. 587.
- E. Formanek, *Central polynomials for matrix rings*, J. Algebra 23 (1972)
  129--132, Zbl 0242.15004, DOI
  [10.1016/0021-8693(72)90050-6](https://doi.org/10.1016/0021-8693(72)90050-6).
- Yu. P. Razmyslov, *On a problem of Kaplansky*, Izv. Akad. Nauk SSSR 37
  (1973) 483--501, Zbl 0314.16016, DOI
  [10.1070/IM1973v007n03ABEH001952](https://doi.org/10.1070/IM1973v007n03ABEH001952).
- P. Halpin, *Central and weak identities for matrices*, Comm. Algebra 11
  (1983) 2237--2248, Zbl 0522.16016.
- V. Drensky, A. Kasparian, *Polynomial identities of eighth degree for
  $3\times3$ matrices*, Annuaire Univ. Sofia 77 (1983) 175--195, Zbl
  0736.16012; *A new central polynomial for $3\times3$ matrices*, Comm.
  Algebra 13 (1985) 745--752, Zbl 0556.16007, DOI
  [10.1080/00927878508823188](https://doi.org/10.1080/00927878508823188).
- V. Drensky, G. M. Piacentini Cattaneo, *A central polynomial of low degree
  for $4\times4$ matrices*, J. Algebra 168 (1994) 469--478, Zbl 0834.16020,
  DOI [10.1006/jabr.1994.1240](https://doi.org/10.1006/jabr.1994.1240).
- V. Drensky, *New central polynomials for the matrix algebra*, Israel J.
  Math. 92 (1995) 235--248, Zbl 0841.16027, DOI
  [10.1007/BF02762079](https://doi.org/10.1007/BF02762079).
- V. Drensky, *Weak polynomial identities and their applications*,
  arXiv:2007.13634v2, https://arxiv.org/abs/2007.13634.
- M. Brešar, V. Drensky, *Central polynomials for matrices over finite
  fields*, arXiv:1205.5053; Linear Multilinear Algebra 61 (2013) 939--944,
  Zbl 1282.16024, DOI
  [10.1080/03081087.2012.716434](https://doi.org/10.1080/03081087.2012.716434).
- V. Drensky, B. Kostadinov, *Central polynomials of minimal degree for
  matrices*, arXiv:2601.07750v2 (2026),
  https://arxiv.org/abs/2601.07750, zbMATH id 902929605.
- A. S. Amitsur, J. Levitzki, *Minimal identities for algebras*, Proc. Amer.
  Math. Soc. 1 (1950) 449--463, Zbl 0040.01101, DOI
  [10.2307/2032312](https://doi.org/10.2307/2032312); *Remarks on minimal
  identities for algebras*, Proc. Amer. Math. Soc. 2 (1951) 320--327, Zbl
  0043.03702.
- G. Blachar, E. Matzri, L. Rowen, U. Vishne, *$\ell$-weak identities and
  central polynomials for matrices*, Springer INdAM Ser. 44 (2021) 69--95,
  author PDF https://u.math.biu.ac.il/~vishneu/publications/WeakIdentities6.pdf
  (local copy `.ultramath/smycxd7k7/m11/WeakIdentities6.txt`), Section 3.2.
- W. Schützer, H. L. Talpo, *Certified computation of low-degree polynomial
  identities of matrix algebras* (manuscript in preparation, 2026); database
  https://www.dm.ufscar.br/profs/waldeck/pi/ (version 2026-11-10), Zenodo
  DOI [10.5281/zenodo.23807359](https://doi.org/10.5281/zenodo.23807359),
  dataset record [10.5281/zenodo.23807360](https://doi.org/10.5281/zenodo.23807360).
  External computational claim, not peer-reviewed and not independently
  reproduced here.
- Left to Solve, *Central polynomials of minimal degree for matrices*,
  https://lefttosolve.com/p/arxiv-2601.07750 and GitHub PR
  https://github.com/lefttosolve2/open-math-agents/pull/264671 (external Lean
  claim dated 2026-12-12; not compiled here).
- V. Drensky, M. Zaicev, *Weak central polynomials for algebras of
  multiplications of simple algebras*, arXiv:2609.10362 (2026) — different
  problem, scope-checked and not used.
