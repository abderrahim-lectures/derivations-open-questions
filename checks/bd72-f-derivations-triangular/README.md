# BD-72: $f$-derivations of triangular algebras with coefficient sum zero

Exact checkers, finite data and proofs for a partial answer to Problem 1.2 of
D. Benkovič, *A note on f-derivations of triangular algebras*, Aequationes
Math. 89 (2015), 1207--1211, DOI 10.1007/s00010-014-0298-y (online version
2014; Section 1, equations (1.1)--(1.2), Theorem 1.1 and Problem 1.2).

## The question

Let $R$ be a commutative unital ring and $A$ a unital $R$-algebra. For

$$
f(x_1,\ldots,x_n)=\sum_{\pi\in S_n}\alpha_\pi x_{\pi(1)}\cdots x_{\pi(n)},
\qquad \alpha_\pi\in R,\qquad \alpha=\sum_{\pi\in S_n}\alpha_\pi,
$$

an $R$-linear map $d:A\to A$ is an **$f$-derivation** when

$$
d(f(x_1,\ldots,x_n))
=\sum_{i=1}^{n}f(x_1,\ldots,x_{i-1},d(x_i),x_{i+1},\ldots,x_n)
\tag{1}
$$

for all $x_i\in A$. A **triangular algebra** is a unital algebra $A$ over $R$
with a nontrivial idempotent $e$ (put $f_0=1-e$) such that
$A=eAe\oplus eAf_0\oplus f_0Af_0$ and $eAf_0$ is faithful as a left
$eAe$-module and as a right $f_0Af_0$-module.

Theorem 1.1 of the source: if $\alpha\ne0$, $A$ is $(n-1)$-torsion free and
$\alpha$ is $A$-regular, then every $f$-derivation of a triangular algebra is
a derivation. Problem 1.2 asks, for $\alpha=0$, under what conditions on $A$
and $f$ every $f$-derivation has the standard form $d=\delta+\gamma$, where
$\delta$ is a derivation and $\gamma:A\to Z(A)$ is linear with
$\gamma(f(A,\ldots,A))=0$.

## Results proved here

### 1. The exact criterion for $\delta+\gamma$

Let $\delta$ be a derivation and $\gamma:A\to Z(A)$ linear. Put

$$
S_\gamma(x_1,\ldots,x_n)
=\sum_{i=1}^{n}f(x_1,\ldots,x_{i-1},\gamma(x_i),x_{i+1},\ldots,x_n).
$$

Since $\delta$ satisfies the Leibniz rule on every multilinear polynomial,
$\delta(f(\mathbf x))=\sum_i f(\ldots,\delta(x_i),\ldots)$. Subtracting this
from (1) gives

$$
(\delta+\gamma)\text{ is an }f\text{-derivation}
\iff
\gamma(f(\mathbf x))=S_\gamma(\mathbf x)
\quad\text{for all }x_i\in A.
\tag{2}
$$

For $n=2$ and $\alpha=0$ over a field, $f(x,y)=c[x,y]$. Then
$S_\gamma(x,y)=c([\gamma(x),y]+[x,\gamma(y)])=0$ because $\gamma(x)$ and
$\gamma(y)$ are central, so in degree $2$ the condition
$\gamma(f(A,A))=0$ is exact. In degree $3$ the condition
$\gamma(f(A,\ldots,A))=0$ is not sufficient. Take $A=T_2(R)$ and
$f(x,y,z)=[x,y]z$. Then $f(A,A,A)=RE_{12}$. Put $\gamma(E_{11})=I$ and
$\gamma(E_{12})=\gamma(E_{22})=0$. This $\gamma$ is central-valued and
vanishes on $f(A,A,A)$, but at $(E_{11},E_{12},E_{11})$ the left side of (2)
is $0$ and $S_\gamma=f(E_{11},E_{12},I)=E_{12}\ne0$. The exact check is in
`outputs/bd72-exact-output.txt`, section 4, over $\mathbb F_2$ and
$\mathbb F_3$.

### 2. Universal standard form fails on $T_2(R)$

Let $R\ne0$ be any commutative unital ring, $A=T_2(R)$ and

$$
f(x_1,x_2,x_3)=x_3[x_1,x_2]=x_3x_1x_2-x_3x_2x_1,
\qquad \alpha=1-1=0.
$$

Define the $R$-linear map $D:A\to A$ on the standard basis by

$$
D(E_{11})=-E_{11}-2E_{22},\qquad D(E_{12})=0,\qquad D(E_{22})=E_{22}. \tag{3}
$$

Equivalently, for $X=\begin{pmatrix}a&b\\0&c\end{pmatrix}$,
$D(X)=\begin{pmatrix}-a&0\\0&c-2a\end{pmatrix}$.

**$D$ is an $f$-derivation.** For $x,y$ upper triangular,
$[x,y]=qE_{12}$ with $q=y_2(x_1-x_3)+x_2(y_3-y_1)$, and
$f(x,y,z)=z[x,y]=z_1qE_{12}$, so $D(f(x,y,z))=0$. On the right side of (1),
using (3),

$$
\begin{aligned}
f(Dx,y,z)&=z_1\,y_2(x_1-x_3),\\
f(x,Dy,z)&=z_1\,x_2(y_3-y_1),\\
f(x,y,Dz)&=-z_1q .
\end{aligned}
$$

Their sum is $z_1\bigl(y_2(x_1-x_3)+x_2(y_3-y_1)-q\bigr)=0$. This holds in
every characteristic and divides by no scalar.

**$D$ is not a derivation plus any central linear map.** Write
$\delta(E_{11})=aE_{11}+bE_{12}+cE_{22}$ for a derivation $\delta$. From
$\delta(E_{11})=\delta(E_{11})E_{11}+E_{11}\delta(E_{11})=2aE_{11}+bE_{12}$
we get $a=c=0$, so $\delta(E_{11})=bE_{12}$. Also $Z(T_2(R))=RI$: commuting
with $E_{11}$ kills the $E_{12}$-coefficient and commuting with $E_{12}$
forces equal diagonal entries. If $D=\delta+\gamma$ with $\gamma(A)\subseteq
RI$, write $\gamma(E_{11})=\lambda I$. Then

$$
-E_{11}-2E_{22}=D(E_{11})=\delta(E_{11})+\lambda(E_{11}+E_{22}),
$$

so $(-1-\lambda)E_{11}+(-2-\lambda)E_{22}\in RE_{12}$. Comparing the two
diagonal coefficients gives $-1-\lambda=0$ and $-2-\lambda=0$, hence $1=0$ in
$R$, impossible for $R\ne0$. Thus
$D\notin\operatorname{Der}(T_2(R))+\operatorname{Hom}_R(T_2(R),Z(T_2(R)))$,
and in particular $D$ is not of the standard form.

The exact checks pass on all $8^3=512$ triples over $\mathbb F_2$ and all
$27^3=19683$ triples over $\mathbb F_3$, and on all basis triples over
$\mathbb F_5,\mathbb F_7$. The native Lean certificate enumerates all $p^9$
linear maps for $p=2,3$ and reports `D3_not_standard = true`.

### 3. Degree-4 collapse

**Theorem.** Let $A$ be a triangular $R$-algebra over a nonzero commutative
unital ring $R$ with $eAf_0\ne0$. Suppose a nonzero multilinear $f$ with
$\alpha=0$ vanishes identically on $A$. Then every $R$-linear map $d:A\to A$
is an $f$-derivation, while $\operatorname{id}_A$ is not of the standard
form. In particular, $\operatorname{id}_A\notin
\operatorname{Der}_R(A)+\operatorname{Hom}_R(A,Z(A))$.

*Proof.* If $f|_A=0$, both sides of (1) vanish for every linear $d$. Write
$M=eAf_0$; by hypothesis $M\ne0$. For a derivation $\delta$, write
$\delta(e)=a+m+b$ in $eAe\oplus M\oplus f_0Af_0$. From
$\delta(e)=\delta(e)e+e\delta(e)=2a+m$ one gets $a=b=0$, so $\delta(e)\in M$.
A central element $z=a+m+b$ has zero $M$-component because $ez=a+m$ and
$ze=a$. If $\operatorname{id}_A=\delta+\gamma$ with $\gamma(A)\subseteq
Z(A)$, comparing the $M$-components at $e$ gives $\delta(e)=0$, and then
$\gamma(e)=e$, so $e\in Z(A)$. But for $0\ne m\in M$, $em=m$ while $me=0$,
a contradiction. $\square$

Now let $A$ be a triangular algebra whose diagonal corners $eAe$ and $f_0Af_0$
are commutative, and put

$$
f_4(x_1,x_2,x_3,x_4)=[x_1,x_2][x_3,x_4].
$$

The coefficient sum is $1-1-1+1=0$. Write $x=a+m+b$ with
$a\in eAe,\ m\in M,\ b\in f_0Af_0$. Since the corners commute internally,
$[x,y]\in M$, and since $MM=(eAf_0)(eAf_0)=eA(f_0e)Af_0=0$, we have
$f_4|_A=0$. The theorem applies: every linear map is an $f_4$-derivation, and
$\operatorname{id}$ is not standard. For $T_2(K)$, the dimension of
$V_{f_4}=\operatorname{End}_K(A)$ is $9$, while the dimension of
$\operatorname{Der}$ plus admissible central maps is $2+3=5$. The same
collapse holds for the block-upper algebras $[[K,K^m],[0,K]]$ and for the
4-point star incidence algebra (`outputs/bd72-exact-output.txt`, section 6).

The hypothesis $eAf_0\ne0$ is needed: in a direct product $A_1\times A_2$
with $e=(1,0)$ the idempotent $e$ is central and $\operatorname{id}$ is a
central map.

### 4. Exact finite scans

All arithmetic is exact over $\mathbb F_2,\mathbb F_3,\mathbb F_5,\mathbb F_7$.
Section 3 of `outputs/bd72-exact-output.txt` records the exhaustive
projective scans. On $T_2(\mathbb F_p)$ with $\alpha=0$ there are
$(p^5-1)/(p-1)$ nonzero projective forms: $31,121,781,2801$ for
$p=2,3,5,7$. Over $\mathbb F_2$ no form has
$V_f\subseteq\operatorname{Der}+\Gamma_f$; over odd $p$ equality holds on
$p+1$ forms (the Kim--Lee Case 2 locus) and fails otherwise.

| field | forms | breakdown by $(\dim V_f,\mathrm{Std})$ |
|---|---:|---|
| $\mathbb F_2$ | 31 | 24:(3,4); 3:(4,4); 3:(5,4); 1:(6,4); none equal |
| $\mathbb F_3$ | 121 | 72:(2,4); 8:(3,4); 36:(3,4); 4:(4,4) equal; 1:(6,4) |
| $\mathbb F_5$ | 781 | 600:(2,4); 24:(3,4); 150:(3,4); 6:(4,4) equal; 1:(6,4) |
| $\mathbb F_7$ | 2801 | 2352:(2,4); 48:(3,4); 392:(3,4); 8:(4,4) equal; 1:(6,4) |

Section 5 of the output records the same exhaustive degree-3 scans for
$T_3$, two block-upper algebras, the 3-point $V$ incidence algebra, and the
five 4-point posets with a minimum (star, fork, upward-$V$, diamond,
4-chain) over $\mathbb F_2$ and $\mathbb F_3$. Over $\mathbb F_2$ every
algebra/form pair fails $V_f\subseteq\operatorname{Der}+\Gamma_f$. Over
$\mathbb F_3$ the equal forms are the same Case 2 locus, the single failing
form beyond the derivation-only cases is the alternating polynomial, and the
degree-2 tests on all these algebras give
$V_f=\operatorname{Der}+\Gamma_f$. Section 6 lists the degree-4 tests.

### 5. Literature

The direct later paper is Y. Kim and B. Lee, *Zero-Sum Coefficient Derivations
in Three Variables of Triangular Algebras*, J. Math. Res. 8(5) (2016), 37--47,
DOI 10.5539/jmr.v8n5p37. It treats degree $3$ only, under 2-torsion-freeness,
conditions (♣) and (♠), and regular coefficient sums. It proves standard
form in Case 2, proves parts of Case 1, and explicitly leaves Case 3
($r+t+u=u+v+w=r+s+v\ne0$) open. No later full answer to Problem 1.2 was
found in the bounded searches recorded in the OMM results.

## Remaining open cases

- Degree $3$ on arbitrary triangular algebras (Kim--Lee Case 3 and the
  unproved parts of Case 1).
- Degree $n\ge4$ without a collapsing $f$.
- The characteristic-$2$ classification.
- The stratification of the reduced $12\times4$ system over arbitrary
  fields (the symbolic output gives it over $\mathbb Q(c_1,\ldots,c_5)$).

## Reproduction

Dependencies: Python 3, SymPy (for `symbolic_t2.py`), Lean 4.37.0 (`lean`,
`leanc`) and `sha256sum`.

Run from this directory:

```bash
bash run_checks.sh
```

It checks `SHA256SUMS`, runs `research/bd72/run_all.py` (about 14 minutes on
the test machine), runs `research/bd72/symbolic_t2.py`, compiles and runs the
native Lean certificate `research/bd72/Lean/bd72_checks.lean`, compares every
output with the stored file, and prints `ALL BD72 CHECKS PASSED` (about 20
minutes in total).

## Files

- `research/bd72/exact_linear.py` -- exact finite-field linear algebra.
- `research/bd72/algebras.py` -- the triangular algebras: $T_n$, block-upper,
  incidence algebras of the small posets.
- `research/bd72/scan_t2_d3.py`, `scan_algebra_degree3.py` -- exhaustive
  projective degree-3 scans.
- `research/bd72/selected_polys.py`, `degree4_selected.py`,
  `check_gamma_vanishing.py` -- selected polynomials, degree-4 tests and the
  $\delta+\gamma$ criterion.
- `research/bd72/symbolic_t2.py` -- symbolic $T_2(K)$ equations.
- `research/bd72/run_all.py` -- writes `outputs/bd72-exact-output.txt`.
- `research/bd72/Lean/bd72_checks.lean` -- native Lean 4 certificate (no
  Mathlib).
- `outputs/` -- `bd72-exact-output.txt`, `bd72-symbolic-t2.txt`,
  `bd72-lean-output.txt`.
