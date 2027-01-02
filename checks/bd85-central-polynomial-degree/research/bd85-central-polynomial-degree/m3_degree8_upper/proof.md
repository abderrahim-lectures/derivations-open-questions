# BD-85: an all-field certificate for the degree-8 upper bound on $M_3$

## Result and scope

**Theorem.** For every field $F$, of any characteristic and any cardinality, the
explicit multilinear polynomial $c$ defined below has total degree $8$, takes
only scalar values on $M_3(F)$, and is not a polynomial identity. Consequently
$$m_3(F)\le 8.$$

This note proves only the upper bound. It does not independently prove the
required lower bound $m_3(F)\ge 8$; that is the separate rank-certification
part of BD-85. The argument below is self-contained. In particular, it does not
invoke a characteristic-zero theorem, polynomial interpolation, a random
check, or a sampled centrality test.

The files are:

* `w_terms.tsv`: 360 integer terms of a degree-6 weak identity;
* `c_terms.tsv`: the resulting 1440 integer terms of $c$;
* `verify_m3_degree8.cpp`: a deterministic exact checker;
* `reproduce.sh` and `exact-output.txt`: the one-command reproduction and its
  saved output.

The two TSV files were copied as data from BD-14, but every assertion used here
is rebuilt and checked independently. Their SHA-256 digests are
`eebb14a39ed5bebf5391fb002c67d3db25d6e5a1ed83c02de47d82756aace105`
and
`46a45abd2a5357eb386b1458af1ed47920b4976a3b20ac50fb0422dbc66d06ac`,
respectively.

## 1. A compact definition of the weak polynomial

Use variables $(z_0,\ldots,z_5)=(x_0,x_1,x_2,y_1,y_2,y_3)$, and write a word
such as $032145$ for $z_0z_3z_2z_1z_4z_5$. Let $\rho$ replace $x_j$ by
$x_{j+1}$, with subscripts modulo $3$. For $\sigma\in S_3$, let $\sigma$ act by
replacing $y_j$ by $y_{\sigma(j)}$. These actions commute. Define
$$
 w=\sum_{r=1}^{20}\varepsilon_r\sum_{s=0}^{2}\sum_{\sigma\in S_3}
       \operatorname{sgn}(\sigma)\,\rho^s(\sigma v_r),
$$
where the signed seed words $(\varepsilon_r,v_r)$ are exactly:
$$
\begin{array}{rrrr}
+012345&+013425&+023145&+023451\\
-032145&+032415&-032451&+034125\\
+034251&-034521&-301245&-301452\\
-302415&+304215&-304251&-304512\\
+340125&+340251&-340521&-345012 .
\end{array}
$$
The checker expands this formula and obtains exactly the 360 entries of
`w_terms.tsv`: the 20 orbits each have $3\cdot6=18$ distinct words, and every
coefficient is $+1$ or $-1$. This 20-seed formula is a substantial compression
of the coefficient table and makes the following symmetries immediate:
$$
 w(x_0,x_1,x_2,y_1,y_2,y_3)
   =w(x_1,x_2,x_0,y_1,y_2,y_3),
$$
and $w$ is alternating in $y_1,y_2,y_3$. The checker also substitutes
$y_2:=y_1$ formally and verifies that all coefficients cancel over $\mathbb Z$.
Thus a repeated strong substitution gives zero in every characteristic,
including characteristic $2$.

## 2. The degree-6 weak identity over $\mathbb Z$

Let
$$D_1=E_{11}-E_{22},\qquad D_2=E_{22}-E_{33},$$
and consider the eight matrices
$$\mathcal B_0=\{D_1,D_2\}\cup\{E_{ij}:i\ne j\}.$$
They span $\mathfrak{sl}_3(F)$ over every field $F$. Indeed, off-diagonal
entries are immediate, and if $a_{11}+a_{22}+a_{33}=0$, then the diagonal part
is
$$a_{11}D_1+(a_{11}+a_{22})D_2.$$
There is no exceptional characteristic $3$ case: although $I_3$ is traceless
there, it too lies in this span.

**Lemma 1.** For every field $F$,
$$w(A_0,A_1,A_2,B_1,B_2,B_3)=0$$
whenever $A_0,A_1,A_2\in\mathfrak{sl}_3(F)$ and
$B_1,B_2,B_3\in M_3(F)$.

**Certified proof.** By multilinearity, use $\mathcal B_0$ in the first three
slots and matrix units in the last three. Terms with a repeated matrix-unit
index in the strong slots vanish by the preceding paragraph. Alternation then
reduces the remaining terms to increasing triples $i<j<k$, with permutations
accounted for by their signs. It therefore suffices to check
$$8^3\binom93=43008$$
integer tuples. `verify_m3_degree8.cpp` evaluates every one of all 360 words on
every one of these tuples ($15{,}482{,}880$ word evaluations) and obtains the
zero matrix each time. All these integer identities reduce to $F$, proving the
lemma. $\square$

The checker does not use dense numerical matrix arithmetic. Each basis matrix
has at most one nonzero entry, equal to $\pm1$, in each row. Hence
$$\pm E_{ab}\,M\in\{0,\pm E_{ac}:0\le c<3\}$$
for every basis matrix $M$. A word value therefore consists of at most two
signed matrix units (the first matrix can have two diagonal entries), each with
coefficient $\pm1$. The checker stores precisely these signed matrix units.
Since $w$ has 360 terms with coefficients $\pm1$, every partial sum entry has
absolute value at most $720$; its `long long` arithmetic is therefore exact and
cannot overflow. The run also computes and prints the maximum entry actually
encountered, namely $16$.

## 3. Commutator substitution and the Razmyslov transform

Introduce eight variables $(x_0,u,v,s,t,y_1,y_2,y_3)$ and put
$$
 f=w(x_0,[u,v],[s,t],y_1,y_2,y_3). \tag{1}
$$
This is multilinear of total degree $8$. Since commutators are traceless in
every characteristic, Lemma 1 gives
$$f(A,u,v,s,t,y_1,y_2,y_3)=0\qquad(\operatorname{tr}A=0). \tag{2}$$

Write $f$, linearly in $x_0$, as
$$f=\sum_i A_i\,x_0\,B_i,$$
where $A_i,B_i$ are polynomials in the other seven variables, and define
$$f^*=\sum_i B_i\,x_0\,A_i.$$
Equivalently, a word $U x_0 V$ is replaced by $V x_0 U$. The checker performs
the commutator expansion and this reversal without cancellation, obtains 1440
multilinear words with coefficients $\pm1$, and verifies equality with
`c_terms.tsv` term by term. We call this polynomial $c=f^*$.

**Lemma 2 (reversal lemma, valid over every field).** Let $F$ be arbitrary and
let $p(x,\mathbf u)=\sum_i A_i(\mathbf u)xB_i(\mathbf u)$ be linear in $x$.
If $p(A,\mathbf u)=0$ for every traceless $A\in M_3(F)$ and all matrix tuples
$\mathbf u$, then $p^*(y,\mathbf u)$ is scalar for all $y,\mathbf u$.

**Proof.** Set $q(y,z,\mathbf u)=p([y,z],\mathbf u)$, which is identically zero
as a matrix-valued function by hypothesis. Reversing each term around its
unique $y$ gives, directly from the two commutator terms,
$$q^*(y,z,\mathbf u)
 =\sum_i zB_i\,y\,A_i-\sum_i B_i\,y\,A_i z
 =[z,p^*(y,\mathbf u)]. \tag{3}$$
It remains to prove that reversal preserves the zero function, including over
a finite field. Fix all parameters except $y$ and write
$q=\sum_jG_j\,y\,H_j$. For an arbitrary fixed matrix $T$, put
$S_T=\sum_jH_jTG_j$. For every matrix $X$,
$$
 \operatorname{tr}(S_TX)
 =\operatorname{tr}\!\left(\left(\sum_jG_jXH_j\right)T\right)=0.
$$
The trace pairing is nondegenerate over every field: if $R\ne0$ and $R_{ij}\ne0$,
then $\operatorname{tr}(RE_{ji})=R_{ij}\ne0$. Thus $S_T=0$ for every $T$.
Setting $T=X$ shows that $q^*(X)=0$ for every $X$. No interpolation or lower
bound on $|F|$ is used. Equation (3) now says that $p^*(y,\mathbf u)$ commutes
with every matrix $z$, hence lies in $F I_3$. $\square$

Applying Lemma 2 with $p=f$ and (2) proves that $c=f^*$ takes scalar values on
$M_3(F)$ for every field $F$.

## 4. Integer non-identity witnesses

Use the variable order $x_0,\ldots,x_7$ in `c_terms.tsv`, and let
$$T_+=(E_{13},E_{11},E_{21},E_{31},E_{11},E_{11},E_{12},E_{33}).$$
Let $T_-$ be the same tuple with the last matrix replaced by $E_{22}$.
A separate, direct matrix-unit evaluator in the checker uses only
$$E_{ab}E_{cd}=\delta_{bc}E_{ad}.$$
It finds precisely the following nonzero contributions; every unlisted word
among the 1440 vanishes at the indicated tuple.

At $T_+$:
$$
\begin{array}{r|r|r}
\text{word}&\text{coefficient}&\text{value}\\ \hline
07346215&-1&E_{11}\\
21073456&+1&E_{22}\\
34621507&-1&E_{33}\\
50734621&+1&E_{11}\\
56210734&+1&E_{11}\\
73456210&+1&E_{33}\\
73462150&+1&E_{33}
\end{array}
$$
Thus $c(T_+)=I_3$. At $T_-$:
$$
\begin{array}{r|r|r}
\text{word}&\text{coefficient}&\text{value}\\ \hline
03456721&+1&E_{11}\\
03467215&-1&E_{11}\\
21503467&-1&E_{22}\\
34567210&-1&E_{33}\\
67215034&-1&E_{11}
\end{array}
$$
Thus $c(T_-)=-I_3$. The checker also cross-checks these values with the sparse
evaluator used in Section 2. Since $I_3\ne0$ in every field, either integer
witness shows that $c$ is not a polynomial identity over any field.

Together with Sections 2–3, this proves the theorem.

## 5. Reproduction

From this directory, run:
```bash
bash reproduce.sh
```
This compiles the checker with `g++ -O2 -std=c++17 -Wall -Wextra -pedantic`,
prints the input and source SHA-256 digests, performs every check above, and
writes `exact-output.txt`. A successful run ends with:
```text
ALL EXACT M3 DEGREE-8 UPPER-BOUND CHECKS PASSED
```
No network access, Sage, NumPy, floating-point operation, or randomness is
used.
