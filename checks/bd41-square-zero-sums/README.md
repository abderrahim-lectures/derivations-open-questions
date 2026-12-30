# BD-41: commutators as sums of square-zero elements

Exact checkers, finite data and proofs for a partial answer to the question
of M. Brešar, *Zero Product Determined Algebras*, Birkhäuser/Springer 2021,
Section 9, p. 160 (register row **BD-41**):

> "Another more subtle problem that has been considered in this line of
> research asks whether, for a given algebra $A$, there exists a positive
> integer $N$ such that every commutator in $A$ is a sum of at most $N$
> square-zero elements."

The book quotes $N=4$ for $M_n(F)$ and for $B(H)$ and $N=22$ for $M_n(B)$.
The question is whether a bound exists for a given $A$; this directory gives
the exact values on the requested small algebras, a counterexample with no
bound, and exact bounds for two families.

## Question and definitions

Let $F$ be a field and $A$ an associative $F$-algebra. Put

$$
S(A)=\{s\in A : s^2=0\},\qquad C(A)=\{xy-yx : x,y\in A\}.
$$

A sum of at most $N$ square-zero elements allows repeated summands and the
term $0$ (empty sum allowed). For a commutator $c\in C(A)$ let
$\ell(c)=\min\{k\ge 0 : c=s_1+\cdots+s_k,\ s_i\in S(A)\}$, and

$$
N(A)=\sup_{c\in C(A)}\ell(c)\in\mathbb Z_{\ge 0}\cup\{\infty\}.
$$

The span of $S(A)$ is a subspace, so over any field it equals the set of
finite sums of square-zero elements. Hence $N(A)=\infty$ exactly when some
commutator lies outside $\operatorname{span}(S(A))$.

## Results

### 1. Exact table on 64 small algebras over $\mathbb F_2$ and $\mathbb F_3$

All values are exact (modular arithmetic, no random checks). In every one of
the 64 algebras $[A,A]=\operatorname{span}(S(A))$ and every element of
$[A,A]$ is a single commutator ($|C(A)|=p^{\dim[A,A]}$).

Matrix and triangular algebras:

| algebra | dim | $N(A)$ | witness attaining $N$ |
|---|---:|---:|---|
| $M_2(\mathbb F_2)$ | 4 | **3** | $I_2$ |
| $M_2(\mathbb F_3)$ | 4 | **2** | $E_{12}+E_{21}$ |
| $M_3(\mathbb F_2)$ | 9 | **3** | $E_{11}+E_{22}$ |
| $M_3(\mathbb F_3)$ | 9 | **4** | $I_3$ |
| $T_2(\mathbb F_2)$, $T_2(\mathbb F_3)$ | 3 | **1** | $E_{12}$ |
| $T_3(\mathbb F_2)$, $T_3(\mathbb F_3)$ | 6 | **2** | $E_{12}+E_{23}$ |

$N(M_3(\mathbb F_3))=4$ is sharp for the quoted bound $N(M_n(F))\le 4$:
$I_3=[E_{13}+E_{21},\,E_{12}+2E_{31}]$ is not a sum of three square-zero
matrices (BFS layers $[1,104,2730,3724,2]$), and
$I_3=E_{12}+E_{21}+S_1+S_2$ with $S_1=2E_{11}+E_{12}+2E_{13}+E_{21}+
2E_{22}+E_{23}+2E_{31}+E_{32}+2E_{33}$ and $S_2=2E_{11}+E_{12}+E_{13}+
E_{21}+2E_{22}+2E_{23}+E_{31}+2E_{32}+2E_{33}$. Over $\mathbb F_2$,
$I_2=E_{12}+E_{21}+(E_{11}+E_{12}+E_{21}+E_{22})$ needs three summands
and $E_{11}+E_{22}$ in $M_3(\mathbb F_2)$ needs three.

Incidence algebras of all 5 unlabelled 3-point and 16 unlabelled 4-point
posets over both fields (42 algebras, in `outputs/bd41-exact-table.json`):
$N=0$ for the antichain, $N=1$ for a non-antichain of height at most 2, and
$N=2$ for a poset with a 3-chain $x<y<z$ (witness $e_{xy}+e_{yz}=[D,e_{xy}
+e_{yz}]$ for a diagonal $D$, square $e_{xz}\ne 0$).

Path algebras: $kA_2$ (same as $T_2$) and the Kronecker quiver $k\,\mathrm{Kron}$
have $N=1$ (radical square zero); $kA_3$ has $N=2$ (witness $a+b$,
$(a+b)^2=ab\ne 0$) over $\mathbb F_2$ and $\mathbb F_3$.

Trivial extensions $T(kQ,kQ)\cong kQ[\varepsilon]/(\varepsilon^2)$:
$T(k,k)$ (dual numbers) has $N=0$; $T(kA_2,kA_2)$ and
$T(k\,\mathrm{Kron},k\,\mathrm{Kron})$ have $N=1$; $T(kA_3,kA_3)$ has $N=2$
over $\mathbb F_2$ and $\mathbb F_3$.

### 2. A counterexample with $N(A)=\infty$ over every field

Let $A=F\langle x,y\rangle/I$ with monomial basis

$$
W=[\,1,\ x,\ y,\ xx,\ xy,\ yx,\ yy,\ xyx,\ yxy,\ xyxy\,],
$$

multiplication concatenation when the word is in $W$ and $0$ otherwise.
The word set is closed under contiguous subwords, so $A$ is associative; it
is unital of dimension 10.

Write $z=\lambda+\ell+q+r+s$ by degree ($\ell=ax+by$,
$q=c\,xx+d\,xy+e\,yx+f\,yy$). In $z^2$, degree 0 gives $\lambda=0$; degree 2
gives $\ell^2=a^2xx+ab\,xy+ab\,yx+b^2yy=0$, so $a=b=0$; degree 4 then gives
$q^2=d^2\,xyxy=0$, so $d=0$. Conversely $\lambda=\ell=d=0$ makes $z^2=0$.
Hence over every field

$$
S(A)=\operatorname{span}\{xx,yx,yy,xyx,yxy,xyxy\}=:V,\qquad \dim V=6.
$$

The coefficient functional $\varphi(z)=\operatorname{coeff}_{xy}(z)$
vanishes on $V$, while $\varphi([x,y])=1$ for $[x,y]=xy-yx$. So
$[x,y]\notin\operatorname{span}S(A)$ and $N(A)=\infty$. Over $\mathbb F_2$
and $\mathbb F_3$ the output confirms $|S|=|V|=64$, $729$, $\dim[A,A]=4$,
$8$ and $54$ unreachable commutators. The augmentation ideal is a nonunital
version of dimension 9 with the same obstruction.

### 3. Rank-bit bounds for incidence and path algebras

**Theorem.** (all fields)
1. For a finite poset $P$ of height $h$ (longest chain has $h$ elements),
   $N(I(P,F))\le\lceil\log_2 h\rceil$ (with $N=0$ for $h=1$).
2. For a finite acyclic quiver $Q$ whose longest directed path has $h$
   vertices, $N(FQ)\le\lceil\log_2 h\rceil$.

**Proof.** Put $r(x)$ equal to the longest chain (directed path) ending at
$x$; then $u<v$ (or an arrow $u\to v$) implies $r(u)<r(v)$. Assign a radical
basis element $e_{uv}$ to the highest binary bit $b$ where $r(u)$ and $r(v)$
differ, and write $x=\sum_b x^{(b)}$. If $e_{uv}$ and $e_{vw}$ both have
bit $b$, then bit $b$ of the middle index $r(v)$ would be both $1$ and $0$,
a contradiction. So the support of $x^{(b)}$ contains no composable pair and
$(x^{(b)})^2=0$. Since $[A,A]$ lies in the radical, the bound follows. ∎

Combining with the 3-chain witness above, $N(I(P,F))=2$ exactly for posets
of height 3 or 4 and $N(FQ)=2$ exactly when the longest path has 3 or 4
vertices. For a trivial extension $B=A[\varepsilon]/(\varepsilon^2)$ with
central $\varepsilon$, projection and lifting give
$N(A)\le N(B)\le N(A)+1$; the exact values above have $N(B)=N(A)$.

### 4. Exact finite scans and the remaining walls

- $S(T_n)+S(T_n)=J(T_n)$ by exact FWT/DFT: $\mathbb F_2$, $2\le n\le 8$
  ($|S(T_n)|=2,6,28,192,1952,28800,618496$); $\mathbb F_3$, $2\le n\le 6$
  ($|S(T_n)|=3,15,153,2673,87723$). So $N(T_n(\mathbb F_p))=2$ in these
  ranges and $N(T_2)=1$.
- All unlabelled posets: 63 five-point posets over $\mathbb F_2,\mathbb F_3$
  (126 algebras, 5-point distribution $0/1/2$ by height); all 318 six-point
  posets over $\mathbb F_2,\mathbb F_3$; all 207 seven-point posets with a
  5-chain over $\mathbb F_2$: every one has $N\le 2$.
- Parabolic block upper triangular algebra $P(3,1)(\mathbb F_3)$:
  $N=4$ (BFS layers $[1,962,75582,100548,54]$ over the 11-dimensional
  commutator span; the lower bound 4 comes from projection to
  $M_3(\mathbb F_3)$). Triangularity alone does not force $N\le2$.
- **Open walls.** Constant (or 2) bound for $N(T_n(F))$ over all $n$ and
  fields; $N(I(P,F))\le2$ for all finite posets; the minimal dimension of an
  algebra with $N=\infty$ (the example above has dimension 10; a bounded
  monomial search over $\mathbb F_2$ found none of dimension at most 9 over
  2 or 3 letters); the general classification.

## Checkers and reproduction

Run from this directory:

```bash
bash run_checks.sh
```

It verifies `SHA256SUMS`, copies `research/bd41/` to a scratch root, runs
`research/bd41/reproduce.sh` (about two minutes), compares the regenerated
outputs with `outputs/` modulo timing fields and the printed binary path,
runs `independent_check.py` (pure Python with numpy, about 1.5 minutes) and
prints `ALL BD41 CHECKS PASSED`.

Files:

- `research/bd41/reproduce.sh` — one-command reproduction: consolidated
  table (`verify_all.py`), counterexample (`counterexample.py`), exact
  FWT/DFT scans (`run_Tn_scans.sh`, `check_triangular_fwt.cpp`,
  `check_triangular_f2_mod.cpp`, `check_triangular_f3.cpp`), 5-point poset
  scan (`scan_posets5.py`), supplementary 6- and 7-point checks
  (`run_extra_posets.sh` and `extra_posets/`), then assertions on the
  generated outputs.
- `research/bd41/finite_algebra.py`, `bd41_core.py`, `quick_core.py` —
  exact algebra constructors and BFS over the span of square-zero elements.
- `research/bd41/verify_all.py` — writes `bd41-exact-table.json` and
  `bd41-exact-output.txt` with witness preimages and decompositions.
- `research/bd41/run_incidence.py`, `run_paths_triv.py`, `run_Tn.py` —
  per-family drivers that produced `outputs/bd41-incidence-*` and
  `outputs/bd41-paths-trivial-*`.
- `independent_check.py` — a separate pure-Python/numpy checker of the
  counterexample, the matrix, path and trivial-extension rows, the
  $T(kA_3,kA_3)$ counts, the 3- and 4-point incidence distributions, the
  $M_3(\mathbb F_3)$ witness, the bounded monomial search and the
  $M_3(\mathbb F_3)$ BFS layers.
- `outputs/` — exact outputs of the checks: `bd41-exact-table.json`,
  `bd41-exact-output.txt`, `bd41-counterexample-output.txt`,
  `bd41-incidence-{data.json,output.txt}`, `bd41-paths-trivial-{data.json,output.txt}`,
  `bd41-posets5-{output.txt,scan.json}`, `bd41-posets6-f2-results.json`,
  `bd41-posets6-f3-results.txt`, `bd41-posets7-height5-f2-results.txt`,
  `bd41-Tn-scans.txt`, `bd41-T8-F2-check.txt`, `bd41-parabolic-extra.txt`
  and the literature records `bd41-literature.md` and `bd41-lit-*`.

Dependencies: Python 3 with numpy, and a C++17 compiler (`g++`).

## Literature

The literature queries (zbMATH REST, arXiv API, OpenAlex, 2026-12-30) and
the located references are recorded in `outputs/bd41-literature.md`. No
located record gives the exact values of this directory or the monomial
counterexample. The abstract of Hou--Li--Zheng 2018 (Zbl 1395.15026)
claims an at-most-four result for infinite strictly upper triangular
matrices over rings; the full text was not accessible, so whether the
summands keep triangular form is unverified. De Seguins Pazzis
(arXiv:2107.04273) states that every infinite strictly upper triangular
matrix is a sum of two square-zero infinite matrices, "potentially
non-triangular".
