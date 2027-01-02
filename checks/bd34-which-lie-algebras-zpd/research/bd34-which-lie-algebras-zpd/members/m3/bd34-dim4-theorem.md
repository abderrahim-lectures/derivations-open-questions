# BD-34: Which 4-dimensional Lie algebras are zpd?

Member m3 (direction d2), exact results over C and normal forms over arbitrary fields.

## 0. Conventions and a correction

Let $F$ be a field and $L$ a Lie algebra over $F$. Put
\[
M'_L=\ker\bigl(\Lambda^2L\to [L,L],\ x\wedge y\mapsto [x,y]\bigr),\qquad
K'_L=\{x\wedge y:x,y\in L,\ [x,y]=0\}.
\]
By Bresar--Guo--Liu--Lu--Zhao, Lemma 2.3, $L$ is zpd iff
$\operatorname{span}K'_L=M'_L$.

**Correction.** The formula in the problem statement,
$\dim M'_L=\binom n2-n+\dim Z(L)$, is false in general. The correct formula is
\[
\dim M'_L=\binom n2-\dim[L,L]
\]
(immediate from the rank-nullity theorem for $\Lambda^2L\to [L,L]$; this is the
wedge version of Lemma 2.2 of the 2019 paper, which gives
$\dim M_L=n^2-\dim[L,L]$). Counterexample: for age(1), $n=4$ and
$\dim[L,L]=3$, so $\dim M'_{\mathrm{age}(1)}=6-3=3$, not $6-4=2$.

## 1. Two general lemmas

### Lemma 1 (direct sums)
Let $L=L_1\oplus L_2$ be a direct sum of Lie algebras over any field. Then $L$ is
zpd iff both $L_1$ and $L_2$ are zpd. (This is the Brice--Huang theorem; the
short proof is included for completeness.)

Proof. As vector spaces
$\Lambda^2L=\Lambda^2L_1\oplus(L_1\otimes L_2)\oplus\Lambda^2L_2$, and the
bracket map is zero on $L_1\otimes L_2$. Hence
$M'_L=M'_{L_1}\oplus(L_1\otimes L_2)\oplus M'_{L_2}$. If each $L_i$ is zpd,
then $\operatorname{span}K'_{L_i}=M'_{L_i}$ and every $x_1\wedge x_2$
($x_i\in L_i$) lies in $K'_L$ because $[x_1,x_2]=0$. Hence
$\operatorname{span}K'_L=M'_L$. Conversely, if $L$ is zpd and
$f_1:L_1\times L_1\to F$ vanishes on commuting pairs in $L_1$, extend it by
$f((x_1,x_2),(y_1,y_2))=f_1(x_1,y_1)$. If two elements of $L$ commute then
their $L_1$-parts commute, so $f$ vanishes on commuting pairs of $L$; hence
$f=\Phi\circ[,]$ and restricting gives $f_1=\Phi\circ[,]$ on $L_1$. Thus $L_1$
is zpd; similarly $L_2$. $\square$

### Lemma 2 (almost abelian algebras)
Let $L=Fx\oplus V$ with $V$ an abelian ideal (a codimension-one abelian ideal).
Then $L$ is zpd over every field (and the proof is valid in infinite dimension
as well).

Proof. Write $A=\operatorname{ad}x|_V\in\operatorname{End}_F(V)$. Then
\[
\Lambda^2L=(x\wedge V)\oplus\Lambda^2V,
\]
$[x,v]=Av$ and $[V,V]=0$. Therefore the bracket map sends $x\wedge v\mapsto Av$
and $\Lambda^2V\mapsto0$, so
\[
M'_L=(x\wedge\ker A)\oplus\Lambda^2V.
\]
Both summands lie in $\operatorname{span}K'_L$: for $u,w\in V$ we have
$[u,w]=0$, so $\Lambda^2V=(V\wedge V)\subseteq\operatorname{span}K'_L$; for
$v\in\ker A$ we have $[x,v]=0$, so $x\wedge v\in K'_L$. Hence
$\operatorname{span}K'_L=M'_L$. $\square$

(Note: this lemma was also found independently by member m1 (finding f9).)

### Field extension
If $L_F$ is zpd, then $L_K$ is zpd for every field extension $K/F$: a basis of
$M'_F$ written as a linear combination of commuting wedges over $F$ remains such
over $K$, and $\dim[L,L]$ does not change under scalar extension. Consequently,
non-zpd over $K$ implies non-zpd over $F$.

## 2. The complete 4-dimensional classification over C

We use the classification of all complex 4-dimensional Lie algebras by
Burde--Steinhoff, J. Algebra 214 (1999), 729--739, Lemma 3 (Zbl 0932.17005;
DOI 10.1006/jabr.1998.7714). Every 4-dimensional complex Lie algebra is
isomorphic to exactly one algebra in the following list (structures below are
on the basis $e_1,e_2,e_3,e_4$; all unspecified brackets are zero):
\[
\begin{array}{c|c}
\text{algebra}&\text{nonzero brackets}\\ \hline
\mathbb C^4 & -\\
\mathfrak n_3(\mathbb C)\oplus\mathbb C &[e_1,e_2]=e_3\\
\mathfrak r_2(\mathbb C)\oplus\mathbb C^2 &[e_1,e_2]=e_1\\
\mathfrak r_3(\mathbb C)\oplus\mathbb C &[e_1,e_2]=e_2,\ [e_1,e_3]=e_2+e_3\\
\mathfrak r_{3,\lambda}(\mathbb C)\oplus\mathbb C &[e_1,e_2]=e_2,\ [e_1,e_3]=\lambda e_3,\ \lambda\in\mathbb C,\ 0<|\lambda|\le1\\
\mathfrak r_2(\mathbb C)\oplus\mathfrak r_2(\mathbb C)&[e_1,e_2]=e_1,\ [e_3,e_4]=e_3\\
\mathfrak{sl}_2(\mathbb C)\oplus\mathbb C&[e_1,e_2]=e_3,\ [e_1,e_3]=-2e_1,\ [e_2,e_3]=2e_2\\
\mathfrak n_4(\mathbb C)&[e_1,e_2]=e_3,\ [e_1,e_3]=e_4\\
\mathfrak g_1(\alpha)&[e_1,e_2]=e_2,\ [e_1,e_3]=e_3,\ [e_1,e_4]=\alpha e_4,\ \alpha\in\mathbb C^*\\
\mathfrak g_2(\alpha,\beta)&[e_1,e_2]=e_3,\ [e_1,e_3]=e_4,\ [e_1,e_4]=\alpha e_2-\beta e_3+e_4,\ \alpha\in\mathbb C^*,\ \beta\in\mathbb C\ \text{or}\ \alpha=\beta=0\\
\mathfrak g_3(\alpha)&[e_1,e_2]=e_3,\ [e_1,e_3]=e_4,\ [e_1,e_4]=\alpha(e_2+e_3),\ \alpha\in\mathbb C^*\\
\mathfrak g_4&[e_1,e_2]=e_3,\ [e_1,e_3]=e_4,\ [e_1,e_4]=e_2\\
\mathfrak g_5&[e_1,e_2]=\frac13e_2+e_3,\ [e_1,e_3]=\frac13e_3,\ [e_1,e_4]=\frac13e_4\\
\mathfrak g_6&[e_1,e_2]=e_2,\ [e_1,e_3]=e_3,\ [e_1,e_4]=2e_4,\ [e_2,e_3]=e_4\\
\mathfrak g_7&[e_1,e_2]=e_3,\ [e_1,e_3]=e_2,\ [e_2,e_3]=e_4\\
\mathfrak g_8(\alpha)&[e_1,e_2]=e_3,\ [e_1,e_3]=-\alpha e_2+e_3,\ [e_1,e_4]=e_4,\ [e_2,e_3]=e_4,\ \alpha\in\mathbb C.
\end{array}
\]

### Theorem (main theorem)
Over $\mathbb C$, a 4-dimensional Lie algebra $L$ is **not** zpd if and only if
$L$ is isomorphic to one of
\[
\mathfrak g_6,\qquad\text{or}\qquad \mathfrak g_8(\alpha)\ \ (\alpha\in\mathbb C^*).
\]
In particular, age(1) is **not** the only non-zpd 4-dimensional Lie algebra.
All other 4-dimensional complex Lie algebras are zpd. Explicitly, age(1) is
isomorphic to $\mathfrak g_8(-2)$ (isomorphism in §4 below).

Moreover, the same proofs give the following sharper field-dependent statement
for the normal forms themselves (over any field $F$ for which the displayed
structure constants make sense):
* all normal forms except $\mathfrak g_6$ and $\mathfrak g_8(\alpha)$
  ($\alpha\ne0$) are zpd over every field; in particular $\mathfrak g_8(0)$ is
  zpd for every field;
* $\mathfrak g_8(\alpha)$ with $\alpha\ne0$ is non-zpd over every field;
* $\mathfrak g_6$ is non-zpd over every field of characteristic $\ne2$;
  at characteristic $2$ its displayed reduction changes type and becomes zpd
  over $\mathbb F_2$ (checked exactly below).

## 3. Zpd proofs for all remaining 4-dimensional types

### 3.1 Almost abelian types
Each of the following has an explicit codimension-one abelian ideal, hence is
zpd by Lemma 2 over any field:
\[
\begin{array}{c|c|c}
L & x & V\\ \hline
\mathbb C^4 & e_4 & \langle e_1,e_2,e_3\rangle\\
\mathfrak n_3\oplus\mathbb C & e_2 & \langle e_1,e_3,e_4\rangle\\
\mathfrak r_2\oplus\mathbb C^2 & e_2 & \langle e_1,e_3,e_4\rangle\\
\mathfrak r_3\oplus\mathbb C & e_1 & \langle e_2,e_3,e_4\rangle\\
\mathfrak r_{3,\lambda}\oplus\mathbb C & e_1 & \langle e_2,e_3,e_4\rangle\\
\mathfrak n_4 & e_1 & \langle e_2,e_3,e_4\rangle\\
\mathfrak g_1(\alpha) & e_1 & \langle e_2,e_3,e_4\rangle\\
\mathfrak g_2(\alpha,\beta) & e_1 & \langle e_2,e_3,e_4\rangle\\
\mathfrak g_3(\alpha) & e_1 & \langle e_2,e_3,e_4\rangle\\
\mathfrak g_4 & e_1 & \langle e_2,e_3,e_4\rangle\\
\mathfrak g_5 & e_1 & \langle e_2,e_3,e_4\rangle.
\end{array}
\]
In each row $V$ is abelian and an ideal, and $L=Fx\oplus V$. (For
$\mathfrak g_2,\mathfrak g_3,\mathfrak g_4,\mathfrak g_5$ this is immediate:
the brackets involving $e_1$ land in $V$ and all brackets inside $V$ vanish;
the same holds for $\mathfrak n_4$ and $\mathfrak g_1$.)

### 3.2 Direct-sum types
$\mathfrak r_2(\mathbb C)\oplus\mathfrak r_2(\mathbb C)$ and
$\mathfrak{sl}_2(\mathbb C)\oplus\mathbb C$ are direct sums of Lie algebras of
dimension $\le3$. By Proposition 3.1 of the 2019 paper every Lie algebra of
dimension $\le3$ over any field is zpd; by Lemma 1 their direct sum is zpd.

### 3.3 $\mathfrak g_7$
For $\mathfrak g_7$ the bracket map on
$\Lambda^2L=\langle e_{12},e_{13},e_{14},e_{23},e_{24},e_{34}\rangle$ is
\[
B(e_{12})=e_3,\quad B(e_{13})=e_2,\quad B(e_{23})=e_4,\quad
B(e_{14})=B(e_{24})=B(e_{34})=0.
\]
The images $e_2,e_3,e_4$ are independent, so
\[
M'_L=\langle e_1\wedge e_4,\ e_2\wedge e_4,\ e_3\wedge e_4\rangle.
\]
Since $e_4$ is central, $[e_1,e_4]=[e_2,e_4]=[e_3,e_4]=0$; the three basis
vectors of $M'_L$ are themselves commuting wedges. Thus
$\operatorname{span}K'_L=M'_L$ over every field.

### 3.4 $\mathfrak g_8(0)$
For $\alpha=0$ the brackets are $[e_1,e_2]=e_3$, $[e_1,e_3]=e_3$,
$[e_1,e_4]=e_4$, $[e_2,e_3]=e_4$. The bracket map satisfies
\[
B(e_{12})=B(e_{13})=e_3,\quad B(e_{14})=B(e_{23})=e_4,\quad
B(e_{24})=B(e_{34})=0.
\]
Hence
\[
M'_L=\langle e_1\wedge e_2-e_1\wedge e_3,\quad
e_1\wedge e_4-e_2\wedge e_3,\quad e_2\wedge e_4,\quad e_3\wedge e_4\rangle.
\]
Let $\omega_1=e_1\wedge e_2-e_1\wedge e_3$,
$\omega_2=e_1\wedge e_4-e_2\wedge e_3$. All of the following are commuting
pairs over every field:
\[
\begin{aligned}
[e_1,e_2-e_3]&=0, && e_1\wedge(e_2-e_3)=\omega_1,\\
[e_2,e_4]&=0, && e_2\wedge e_4,\\
[e_3,e_4]&=0, && e_3\wedge e_4,\\
[e_2-e_3+e_4,\ e_1+e_3]&=0, && (e_2-e_3+e_4)\wedge(e_1+e_3)
   =-\omega_1-\omega_2-e_3\wedge e_4.
\end{aligned}
\]
The last identity gives $\omega_2\in\operatorname{span}K'_L$; hence
$\operatorname{span}K'_L=M'_L$.

## 4. Non-zpd proofs and explicit certificates

### 4.1 $\mathfrak g_6$ (characteristic $\ne2$)
Let
\[
\phi(x,y)=x_1y_4-x_4y_1
\]
in the basis $e_1,\dots,e_4$ of $\mathfrak g_6$; equivalently
$\phi(e_1,e_4)=1$ and $\phi(e_i,e_j)=0$ for all other pairs.

For $x=(x_1,\dots,x_4)$, $y=(y_1,\dots,y_4)$ the bracket coordinates are
\[
[x,y]_2=x_1y_2-x_2y_1,\quad
[x,y]_3=x_1y_3-x_3y_1,
\]
\[
[x,y]_4=2(x_1y_4-x_4y_1)+(x_2y_3-x_3y_2).
\]
Suppose $[x,y]=0$. If $x_1\ne0$, the first two equations give
$y_2=x_2y_1/x_1$, $y_3=x_3y_1/x_1$; substituting in the fourth gives
$2(x_1y_4-x_4y_1)=0$, so $\phi(x,y)=0$ because $\operatorname{char}F\ne2$.
If $x_1=0$ and $y_1=0$, then $\phi(x,y)=0$. If $x_1=0$ and $y_1\ne0$, the
first two equations give $x_2=x_3=0$, and the fourth gives
$-2x_4y_1=0$, hence $x_4=0$ and $\phi(x,y)=0$. Thus $\phi$ vanishes on every
commuting pair.

The element
\[
\omega=e_1\wedge e_4-2e_2\wedge e_3
\]
lies in $M'_L$ because $[e_1,e_4]=2e_4$ and $[e_2,e_3]=e_4$, so
$B(\omega)=2e_4-2e_4=0$, and $\phi(\omega)=1$. Hence $\omega\in M'_L$ is not
in $\ker\phi$, so $\operatorname{span}K'_L\ne M'_L$. This proves $\mathfrak g_6$
is not zpd in every characteristic $\ne2$. (At characteristic $2$ the
coefficient $2$ in $[e_1,e_4]=2e_4$ vanishes; the algebra changes type and the
displayed reduced algebra is zpd over $\mathbb F_2$, verified exhaustively.)

### 4.2 $\mathfrak g_8(\alpha)$ with $\alpha\ne0$ (all characteristics)
Let
\[
\phi(x,y)=x_1y_4-x_4y_1
\]
again, i.e. $\phi(e_1,e_4)=1$ and all other basis values zero. For
$\mathfrak g_8(\alpha)$ the bracket coordinates are
\[
[x,y]_2=-\alpha(x_1y_3-x_3y_1),
\]
\[
[x,y]_3=(x_1y_2-x_2y_1)+(x_1y_3-x_3y_1),
\]
\[
[x,y]_4=(x_1y_4-x_4y_1)+(x_2y_3-x_3y_2).
\]
Suppose $[x,y]=0$. Since $\alpha\ne0$, the first equation gives
$x_1y_3-x_3y_1=0$, hence the second gives $x_1y_2-x_2y_1=0$. If $x_1\ne0$,
then $y_2=x_2y_1/x_1$, $y_3=x_3y_1/x_1$, so
$x_2y_3-x_3y_2=0$ and the fourth equation gives $\phi(x,y)=0$. If $x_1=0$
and $y_1=0$, then $\phi(x,y)=0$; if $x_1=0$ and $y_1\ne0$, the second and
third equations give $x_2=x_3=0$, and the fourth gives $-x_4y_1=0$, hence
$\phi(x,y)=0$. Thus $\phi$ vanishes on every commuting pair over every field
(including characteristic $2$).

Now
\[
\omega=e_1\wedge e_4-e_2\wedge e_3\in M'_L
\]
because $[e_1,e_4]=e_4=[e_2,e_3]$, and $\phi(\omega)=1$. Hence
$\operatorname{span}K'_L\ne M'_L$, so $\mathfrak g_8(\alpha)$ is non-zpd for
every $\alpha\ne0$ over every field. At $\alpha=0$ it is zpd by §3.4.

### 4.3 age(1) and its explicit certificate in the paper's basis
Let age(1) have basis $E,H,u,v$ with the paper's brackets
\[
[H,E]=2E,\quad [H,u]=u,\quad [H,v]=-v,\quad [E,v]=u.
\]
Over any field of characteristic not $2$ or $3$, the linear map with columns
\[
f_1=H,\qquad f_2=\frac{E-v}{3},\qquad f_3=\frac{2E+v}{3},\qquad f_4=\frac{u}{3}
\]
is an isomorphism from $\mathfrak g_8(-2)$ (with basis $f_1,\dots,f_4$) to
age(1) (the coefficients require $3\ne0$; over characteristic $0$ this is automatic):
a direct calculation gives
\[
[f_1,f_2]=f_3,\quad [f_1,f_3]=2f_2+f_3,\quad [f_1,f_4]=f_4,\quad
[f_2,f_3]=f_4,
\]
which is exactly $\mathfrak g_8(-2)$. Since $-2\ne0$, this recovers the
non-zpd result for age(1) and places it in the family $\mathfrak g_8(\alpha)$.

Explicitly in the basis $(E,H,u,v)$, define $\phi$ by
\[
\phi(H,u)=1,\qquad\text{all other basis pairs }0.
\]
One checks directly (char $\ne2$) that $\phi$ vanishes on all commuting pairs:
the bracket equations are
\[
x_Hy_E-x_Ey_H=0,\quad x_Hy_v-x_vy_H=0,\quad
(x_Hy_u-x_uy_H)+(x_Ey_v-x_vy_E)=0,
\]
and the same case split as in §4.2 gives $\phi(x,y)=0$. Moreover
\[
\omega=E\wedge v-H\wedge u\in M'_L
\]
because $[E,v]=u=[H,u]$, and $\phi(\omega)=-1$. Thus $\phi$ is a non-zpd
certificate. Also $\phi$ is not a coboundary: if $\phi(x,y)=\tau([x,y])$ with
$\tau$ linear on $[L,L]$, then $\phi(E,v)=0=\tau(u)$ while
$\phi(H,u)=1=\tau(u)$, a contradiction.

## 5. Exact decision methods

### 5.1 Finite fields (implemented)
Let $L$ be a finite-dimensional Lie algebra over $\mathbb F_q$ with structure
constants. The script `zpd.py` computes:
1. $M'_L$ as the nullspace of the $n\times\binom n2$ matrix of
   $\Lambda^2L\to[L,L]$;
2. a basis of $\operatorname{span}K'_L$ by enumerating one representative $x$
   of each projective line in $L$ (there are $(q^n-1)/(q-1)$), computing
   $\ker(\operatorname{ad}x)$ by exact Gaussian elimination, and collecting
   $x\wedge y$ for a basis $y$ of $\ker(\operatorname{ad}x)$;
3. compares the two subspaces by exact row reduction.
This is deterministic, exact and complete: every commuting pair $(x,y)$ is a
scalar multiple of one with $x$ projective representative, and
$[x,y]=0\iff y\in\ker(\operatorname{ad}x)$. The finite-field check
`finite_verify.py` passes all 374 normal-form instances over
$\mathbb F_2,\mathbb F_3,\mathbb F_5,\mathbb F_7,\mathbb F_{11}$ over all
parameter values, and for every non-zpd instance extracts and verifies an
explicit $\phi$.

### 5.2 Algebraically closed fields (effective decision)
Let $K$ be an algebraically closed field with effective polynomial ideal
operations (for example $K=\overline{\mathbb Q}$), and let
$J\subset K[x_1,\dots,x_n,y_1,\dots,y_n]$ be the ideal generated by the
coordinate polynomials $\beta_k(x,y)$ of $[x,y]$. Let
$C=V(J)$ be the commuting variety. Compute the radical $I=\sqrt J$ (standard
effective algorithms exist; Nullstellensatz gives that $I$ is the vanishing
ideal of $C$). Compute a Groebner basis $G$ of $I$, and reduce each coordinate
alternating bilinear form
\[
p_{ij}(x,y)=x_i y_j-x_j y_i
\]
to its normal form modulo $G$. For a linear combination
$\phi=\sum c_{ij}p_{ij}$, the normal form is
$\sum c_{ij}\operatorname{NF}(p_{ij})$; because $G$ is a Groebner basis,
$\phi\in I$ iff this normal form is zero. Equating coefficients of standard
monomials gives an exact linear system for the vector of alternating forms
vanishing on $C$, i.e. for $(\operatorname{span}K'_L)^\perp$. The coboundaries
$\{\tau\circ[,]\}$ form the row space of the $n\times\binom n2$ bracket
matrix, which by duality is $(M'_L)^\perp$ (this is the corrected finite
dimension identity). By Lemma 2.3, $L$ is zpd iff these two spaces are equal.
Thus the algorithm is exact and terminating. (For $K$ of positive
characteristic the same argument works on the algebraic closure; the
characteristic-$0$ 4-dimensional theorem above is the classification over
$C$.)

Over a non-algebraically closed infinite field such as $\mathbb Q$, the
commuting pairs available over $F$ matter (not only those over $\bar F$);
the geometric algorithm above decides zpd over $\bar F$, while a finite-field
or $F$-rational decision must take $F$-rational commuting pairs into account.

## 6. Reproduction

Files in this member directory:
* `zpd.py` — exact finite-field linear algebra and zpd decision/certificates;
* `classify4.py` — the Burde--Steinhoff normal forms and finite-field runs;
* `finite_verify.py` — exhaustive all-parameter finite-field verification
  over $\mathbb F_2,\mathbb F_3,\mathbb F_5,\mathbb F_7,\mathbb F_{11}$ (374
  algebras) with certificates;
* `symbolic_verify_dim4.py` — exact symbolic Jacobi, almost-abelian,
  kernel/commuting-wedge, non-zpd and age(1) isomorphism checks using sympy
  exact rational arithmetic;
* `bd34-dim4-theorem.md` — this report.

Run:
```bash
python3 symbolic_verify_dim4.py
python3 finite_verify.py
python3 classify4.py 5 7
```
