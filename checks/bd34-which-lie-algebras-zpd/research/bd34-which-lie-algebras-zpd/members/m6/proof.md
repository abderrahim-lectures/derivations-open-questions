# BD-34 / BD-57 structural report (member m6, direction d9)

All fields are arbitrary unless a characteristic is stated.  All Lie algebras
in Sections 1--5 are finite-dimensional.  Exact computations are performed by
`check_bd34_structural.py` (using only `fractions.Fraction` and prime-field
arithmetic); its recorded output is `exact_output.txt`.

## 1. Notation and the two kernel formulations

Let $L$ be a Lie algebra over $F$, $\dim_F L=n<\infty$.  Put
$$
M_L=\ker\big(L\otimes L\to [L,L],\ x\otimes y\mapsto[x,y]\big),
\qquad
K_L=\{x\otimes y\in L\otimes L:[x,y]=0\},
$$
and in the exterior square
$$
M'_L=\ker\big(\Lambda^2L\to[L,L],\ x\wedge y\mapsto[x,y]\big),
\qquad
K'_L=\{x\wedge y\in\Lambda^2L:[x,y]=0\}.
$$
By Lemma 2.2 and Lemma 2.3 of Bresar--Guo--Liu--Lu--Zhao (2019),
$$
L\text{ is zpd}\iff \operatorname{span}K_L=M_L
      \iff \operatorname{span}K'_L=M'_L. \tag{1}
$$
Also
$$
\dim M'_L=\binom n2-\dim[L,L],\qquad
\dim M_L=n^2-\dim[L,L]. \tag{2}
$$
(Thus the formula printed in the task statement, $\binom n2-n+\dim Z(L)$, is
not correct: it would require $\dim[L,L]=n-\dim Z(L)$.  For example, for
age(1), $n=4$, $\dim[L,L]=3$, so $\dim M'_L=3$, not $2$.  Direction d2 made
the same observation.)

We also use the tensor spaces from Remark 2.4 of the 2019 paper and from
BD-57:
$$
C_L=\operatorname{span}\{x\otimes y+y\otimes x,\ 
 [x,y]\otimes z+[z,x]\otimes y+[y,z]\otimes x\}. \tag{3}
$$
In characteristic $2$ the first family with $y=x$ is $0$, so the diagonal
tensors $x\otimes x$ must be added.  Define, over an arbitrary field,
$$
C_L^{+}:=\operatorname{span}\big(C_L\cup\{x\otimes x:x\in L\}\big). \tag{4}
$$
In characteristic $\ne2$, $x\otimes x=\frac12(x\otimes x+x\otimes x)\in C_L$,
so $C_L^+=C_L$.

## 2. Comparison of $C_L$, $K_L$, $M_L$ (BD-57)

### Proposition 1 (inclusions and equivalences)
For every Lie algebra $L$ over every field:

1. $K_L\subseteq M_L$, $C_L\subseteq C_L^+\subseteq M_L$.
2. If $L$ is zpd, then $C_L^+\subseteq\operatorname{span}K_L=M_L$; in
   particular $C_L\subseteq M_L$ is contained in $\operatorname{span}K_L$.
3. If $L$ is centrally closed, i.e. $H^2(L,F)=0$, then
   $\operatorname{span}K_L\subseteq C_L^+=M_L$.
4. $L$ is both zpd and centrally closed if and only if
   $C_L^+=\operatorname{span}K_L=M_L$.
5. For finite-dimensional $L$, there is a canonical isomorphism
   $$
   H^2(L,F)^*\cong M_L/C_L^+,
   \qquad\text{hence}\qquad
   \dim_F H^2(L,F)=\dim M_L-\dim C_L^+. \tag{5}
   $$
   In particular, central closedness is equivalent to
   $C_L^+=M_L$ (and in characteristic $\ne2$, to $C_L=M_L$).
6. In characteristic $2$ the uncorrected equality $C_L=M_L$ is not
   equivalent to central closedness.

### Proof
(1) The bracket map sends $x\otimes y\mapsto[x,y]$, so it kills $K_L$,
$x\otimes y+y\otimes x$, $x\otimes x$, and, by the Jacobi identity,
$[x,y]\otimes z+[z,x]\otimes y+[y,z]\otimes x$.

(2) is immediate from (1) and (1) of Section 1.

(3) Let $\xi\in(L\otimes L)^*$ and write $\varphi(x,y)=\xi(x\otimes y)$.
Then $\xi$ is a $2$-cocycle precisely when $\varphi$ is alternating
($\varphi(x,x)=0$, i.e. $\xi(x\otimes x)=0$, and
$\xi(x\otimes y+y\otimes x)=0$) and satisfies the Chevalley cocycle identity,
which is exactly $\xi$ vanishing on the Jacobi tensors.  Hence the space of
$2$-cocycles is $(C_L^+)^\perp$.  Coboundaries are the functionals
$\varphi(x,y)=\tau([x,y])$, i.e. the annihilator $M_L^\perp$.  Since
$C_L^+\subseteq M_L$, all cocycles are coboundaries iff
$(C_L^+)^\perp\subseteq M_L^\perp$, iff $M_L\subseteq C_L^+$, iff equality.
This proves (3) and (5) (taking duals in finite dimension).  Part (4)
combines (2) and (3); part (6) is witnessed below by the one-dimensional
abelian algebra over $\mathbb F_2$ ($H^2=0$, $C_L=0$, $M_L=\mathbb F_2\,x\otimes x$)
and by the four-dimensional algebra $Q$ below. $\square$

Thus the pairs $(C_L^+,K_L,M_L)$ display four strict patterns:
$C^+\subsetneq K=M$ (zpd, not centrally closed), $K\subsetneq C^+=M$
(centrally closed, not zpd), both equal, or both proper.  Explicit examples
are in Section 6.

## 3. Direct sums

### Proposition 2
Let $L=L_1\oplus L_2$.  Then
$$
M'_L=M'_{L_1}\oplus(L_1\otimes L_2)\oplus M'_{L_2},
\qquad
\operatorname{span}K'_L
 =\operatorname{span}K'_{L_1}\oplus(L_1\otimes L_2)\oplus
  \operatorname{span}K'_{L_2}.
\tag{6}
$$
Consequently $L$ is zpd if and only if both $L_1$ and $L_2$ are zpd; by
induction the same holds for every finite direct sum.  (This is the
Brice--Huang theorem; the short wedge proof is included for completeness.)

### Proof
Identify $\Lambda^2(L_1\oplus L_2)=\Lambda^2L_1\oplus(L_1\otimes L_2)
\oplus\Lambda^2L_2$.  The bracket vanishes on $L_1\otimes L_2$ and maps the
two exterior summands to $L_1$ and $L_2$, giving the first equality.  Pairs
$(x_1,0),(x_2,0)$ commute iff $[x_1,x_2]=0$ and give $x_1\wedge x_2$;
pairs $(0,y_1),(0,y_2)$ give $y_1\wedge y_2$; pure cross pairs
$(x_1,0),(0,x_2)$ commute and give every pure tensor in $L_1\otimes L_2$.
A mixed converging pair $(x_1,x_2),(y_1,y_2)$ commutes iff
$[x_1,y_1]=[x_2,y_2]=0$, and its wedge differs from
$x_1\wedge y_1+x_2\wedge y_2$ by an element of $L_1\otimes L_2$.  This gives
the second equality and the criterion. $\square$

Central closedness behaves quite differently under direct sums:
$H^2(F,F)=0$, but $H^2(F^2,F)=\Lambda^2(F^2)^*$ has dimension $1$.  Thus a
direct sum of centrally closed algebras need not be centrally closed, while
$F^2$ is zpd (all commuting wedges span $\Lambda^2F^2$).  In particular,
$x\mapsto L\oplus A$ with $A$ abelian preserves zpd if and only if $L$ is
zpd, since every abelian Lie algebra is zpd.

## 4. Central extensions: a general decomposition and two opposite phenomena

Let $\varphi\in Z^2(L,F)$ be an alternating $2$-cocycle, and let
$$
E_\varphi=L\oplus Fz,\qquad
[x+\alpha z,y+\beta z]=[x,y]+\varphi(x,y)z \tag{7}
$$
be the corresponding one-dimensional central extension, with $z$ central.

### Lemma 3 (central-extension decomposition)
Identify
$\Lambda^2E_\varphi=\Lambda^2L\oplus(L\wedge z)$.  Then
$$
M'_{E_\varphi}=(L\wedge z)\oplus\big(M'_L\cap\ker\varphi\big), \tag{8}
$$
and
$$
\operatorname{span}K'_{E_\varphi}
 =(L\wedge z)+
 \operatorname{span}\{x\wedge y:[x,y]=0,\ \varphi(x,y)=0\}, \tag{9}
$$
where in (9) the second span is taken modulo $L\wedge z$.  Consequently
$E_\varphi$ is zpd if and only if $M'_L\cap\ker\varphi$ is spanned by
decomposable wedges $x\wedge y$ with $[x,y]=0=\varphi(x,y)$.

### Proof
For $x,y\in L$, the bracket in $E_\varphi$ is
$[x,y]+\varphi(x,y)z$, and $z$ is central so $L\wedge z$ is killed by the
bracket.  Equation (8) follows.  A general pair in $E_\varphi$ is
$u=x+\alpha z$, $v=y+\beta z$; it commutes iff $[x,y]=0$ and
$\varphi(x,y)=0$, and then
$u\wedge v=x\wedge y+z\wedge(\text{something in }L)$.  Since every
$e\wedge z$ is a commuting wedge (as $z$ is central), (9) follows. $\square$

### Corollary 4 (zpdification)
Assume $\varphi|_{\operatorname{span}K'_L}=0$, $\varphi|_{M'_L}\ne0$, and
$$
\dim M'_L=\dim\operatorname{span}K'_L+1. \tag{10}
$$
Then $E_\varphi$ is zpd over every field.

### Proof
Since $\varphi$ vanishes on $\operatorname{span}K'_L$ and is nonzero on
$M'_L$, the hyperplane $M'_L\cap\ker\varphi$ has dimension
$\dim M'_L-1=\dim\operatorname{span}K'_L$ and contains
$\operatorname{span}K'_L$; hence it equals $\operatorname{span}K'_L$, which
by definition is spanned by the decomposable commuting wedges of $L$.
Lemma 3 gives the result. $\square$

### 4.1 Both ends zpd, middle non-zpd: the five-dimensional algebra $L_5$

Let $F$ be any field.  Define $L_5$ with basis $e_1,\dots,e_5$ by
$$
[e_1,e_2]=e_3,\quad [e_1,e_3]=e_4,\quad [e_1,e_4]=e_5,\quad
[e_2,e_3]=e_5, \tag{11}
$$
all other brackets zero.  (This is the 5-dimensional nilpotent example also
found in direction d7; the verification below is self-contained.)

- The center is $Fe_5$, and $L_5/Fe_5$ is the standard filiform
  four-dimensional algebra $F_4$:
  $[e_1,e_2]=e_3,\ [e_1,e_3]=e_4$.
- $F_4$ is zpd over every field: its $M'_{F_4}$ is spanned by the four
  commuting coordinate wedges $e_1\wedge e_4,\ e_2\wedge e_3,\
  e_2\wedge e_4,\ e_3\wedge e_4$ (the bracket map has rank $2$, so
  $\dim M'=6-2=4$).
- $L_5$ is non-zpd over every field.  Indeed, write
  $x=\sum x_ie_i$, $y=\sum y_ie_i$ and $a_{ij}=x_iy_j-x_jy_i$.  Then
  $$
  [x,y]=a_{12}e_3+a_{13}e_4+(a_{14}+a_{23})e_5. \tag{12}
  $$
  If $[x,y]=0$, then $a_{12}=a_{13}=0$ and $a_{23}=-a_{14}$.  The Plucker
  relation for the decomposable $2$-vector $x\wedge y$ is
  $a_{12}a_{34}-a_{13}a_{24}+a_{14}a_{23}=0$, hence
  $-a_{14}^2=0$ and $a_{14}=0$.  Therefore the alternating form $\varphi_5$
  with
  $$
  \varphi_5(e_1,e_4)=1,\qquad \varphi_5(e_i,e_j)=0\ \text{otherwise} \tag{13}
  $$
  vanishes on every commuting pair.  On the other hand
  $$
  w=e_1\wedge e_4-e_2\wedge e_3\in M'_{L_5},
  \qquad [w]=e_5-e_5=0,\qquad \varphi_5(w)=1. \tag{14}
  $$
  Hence $\varphi_5$ is a non-zpd certificate:
  $\operatorname{span}K'_{L_5}\subsetneq M'_{L_5}$.

Thus $0\to Fe_5\to L_5\to F_4\to0$ is a central extension with both kernel
and quotient zpd, while $L_5$ is not zpd.  So zpd is not preserved by
central extensions.

### 4.2 Non-zpd quotient, zpd extension: the six-dimensional algebra $E_6$

Keep $L=L_5$ and $\varphi=\varphi_5$ from (13).  First, $\varphi_5$ is a
$2$-cocycle.  Indeed $\varphi_5([x,y],z)$ can be nonzero only if $[x,y]$
and $z$ are, up to order, the pair $\{e_1,e_4\}$.  No bracket equals
$e_1$; the only brackets with nonzero $e_4$-component are
$[e_1,e_3]=e_4$ and $[e_3,e_1]=-e_4$.  Hence the only possibly contributing
triples repeat $e_1$, where the alternating cocycle identity is
automatically $0$.  Thus $\varphi_5\in Z^2(L_5,F)$.

Next we compute $M'_{L_5}$ and $\operatorname{span}K'_{L_5}$ symbolically
over any field.  In the basis
$$
p_{12},p_{13},p_{14},p_{15},p_{23},p_{24},p_{25},p_{34},p_{35},p_{45}
$$
of $\Lambda^2L_5$ ($p_{ij}=e_i\wedge e_j$), the bracket map sends
$p_{12}\mapsto e_3$, $p_{13}\mapsto e_4$, $p_{14}\mapsto e_5$,
$p_{23}\mapsto e_5$ and all other basis wedges to $0$.  Therefore
$$
M'_{L_5}=\operatorname{span}\{m_1,m_2,\dots,m_7\},
$$
where
$$
m_1=p_{14}-p_{23},\quad
(m_2,\dots,m_7)=(p_{15},p_{24},p_{25},p_{34},p_{35},p_{45}). \tag{15}
$$
Thus $\dim M'_{L_5}=7$.  Each of $p_{15},p_{24},p_{25},p_{34},p_{35},p_{45}$
is a commuting coordinate wedge (the corresponding brackets in (11) are
zero), so
$$
\operatorname{span}\{m_2,\dots,m_7\}\subseteq\operatorname{span}K'_{L_5}. \tag{16}
$$
By (13) and the commuting-pair computation above,
$\operatorname{span}K'_{L_5}\subseteq\ker\varphi_5\cap M'_{L_5}
=\operatorname{span}\{m_2,\dots,m_7\}$ (the last equality holds because
$\varphi_5(m_1)=1$ and $\dim M'=7$).  Hence
$$
\operatorname{span}K'_{L_5}
 =\ker\varphi_5\cap M'_{L_5}
 =\operatorname{span}\{m_2,\dots,m_7\},\qquad
 \dim\operatorname{span}K'_{L_5}=6. \tag{17}
$$
In particular all hypotheses of Corollary 4 hold for $\varphi_5$.

Let $E_6=(L_5)_{\varphi_5}$ be the six-dimensional central extension with
basis $e_1,\dots,e_5,z_0$ and brackets
$$
[e_1,e_2]=e_3,\quad [e_1,e_3]=e_4,\quad
[e_1,e_4]=e_5+z_0,\quad [e_2,e_3]=e_5. \tag{18}
$$
Then:

- $E_6$ is zpd over every field, by Corollary 4 and (17).
- $E_6/\langle z_0\rangle\cong L_5$, which is non-zpd by Section 4.1.

Thus the quotient of a zpd Lie algebra by a one-dimensional central ideal
need not be zpd, and a one-dimensional central extension of a non-zpd Lie
algebra can be zpd.  Both sufficient conditions of Lemma 2.5 of the 2019
paper fail for the ideal $I=Fz_0$: first, $[E_6,I]=0$ while
$[E_6,E_6]\cap I=I\ne0$; second, the quotient $L_5$ is not centrally closed
($H^2(L_5,F)$ has dimension $3$ over $F=\mathbb Q,\mathbb F_2,\mathbb F_3$,
see the exact output and (5)).  Thus Lemma 2.5 is sharp even for central
one-dimensional ideals.

## 5. A finite-dimensional centrally closed non-zpd algebra over $\mathbb F_2$

Let $Q$ be the four-dimensional Lie algebra over $\mathbb F_2=\mathbb F$
with basis $h,e,u,v$ and brackets
$$
[h,e]=e,\qquad [h,v]=v,\qquad [e,u]=v,\qquad [e,v]=u, \tag{19}
$$
all other basis brackets zero.  (It is the semidirect product
$\mathfrak b\ltimes V$ in characteristic $2$ with
$B=\operatorname{diag}(0,1)$ and $E=\begin{pmatrix}0&1\\1&0\end{pmatrix}$,
satisfying $[B,E]=E$ in characteristic $2$.  Direction d13's module
classification also predicts non-zpdness of this algebra.)

Exact checks (`check_bd34_structural.py`):

1. $\dim[Q,Q]=3$, $\dim Z(Q)=0$, so $\dim M'_Q=\binom42-3=3$.
2. With $p_{ij}=e_i\wedge e_j$ for $(e_0,e_1,e_2,e_3)=(h,e,u,v)$, the
   bracket map gives $p_{01}\mapsto e_1$ (i.e. $e$),
   $p_{03}\mapsto v$, $p_{12}\mapsto v$, $p_{13}\mapsto u$, and kills
   $p_{02},p_{23}$.  Hence
   $$
   M'_Q=\operatorname{span}\{m_1,m_2,m_3\},\quad
   m_1=h\wedge u,\quad
   m_2=h\wedge v+e\wedge u,\quad
   m_3=u\wedge v. \tag{20}
   $$
3. Exhaustive exact enumeration over $\mathbb F_2$ gives
   $\dim\operatorname{span}K'_Q=2$; in fact one checks the centralizers
   $Z(h)=Z(u)=\operatorname{span}\{h,u\}$ and
   $Z(v)=\operatorname{span}\{u,v\}$ (and $Z(e)=\operatorname{span}\{e\}$),
   so $\operatorname{span}K'_Q=\operatorname{span}\{m_1,m_3\}$.  Thus $Q$
   is not zpd.
4. An explicit certificate is the alternating form $\varphi_Q$ with
   $\varphi_Q(h,v)=1$ and all other basis-pair values $0$.  It vanishes on
   all $40$ commuting pairs of vectors of $Q$ (exact enumeration in the
   script), while $\varphi_Q(m_2)=1$ and $m_2\in M'_Q$.  Hence $Q$ is
   non-zpd.
5. $Q$ is centrally closed: the Chevalley--Eilenberg complex has
   $\dim C^2=6$, $\operatorname{rank}d_1=3$ (since $\dim[Q,Q]=3$), and
   exact computation gives $\operatorname{rank}d_2=3$.  Therefore
   $\dim Z^2=6-3=3=\operatorname{rank}d_1$ and $H^2(Q,\mathbb F_2)=0$.
6. Tensor-space dimensions:
   $$
   \dim M_Q=13,\quad \dim\operatorname{span}K_Q=12,\quad
   \dim C_Q=10,\quad \dim C_Q^+=13. \tag{21}
   $$
   So $K_Q\subsetneq C_Q^+=M_Q$ (centrally closed, not zpd), and the
   characteristic-$2$ distinction between $C_Q$ and $C_Q^+$ is visible:
   $C_Q^+=M_Q$ while $C_Q$ has codimension $3$.

This gives a **finite-dimensional** counterexample to the converse
implications and shows the two properties are independent over finite
fields as well.  (In characteristic $0$, the free Lie algebra on at least
two generators is centrally closed and non-zpd by Corollary 4.4 of the 2019
paper; $Q$ gives a finite example in characteristic $2$.)

## 6. Table: zpd, central closedness, and the three spaces

Dimension formula (5) and the explicit checks above give:

| algebra (field) | dim | zpd | $H^2$ dim | $\dim M_L$ | $\dim\operatorname{span}K_L$ | $\dim C_L$ | $\dim C_L^+$ |
|---|---:|---|---:|---:|---:|---:|---:|
| $\mathbb F$ (char $\ne2$) | 1 | yes | 0 | 1 | 1 | 1 | 1 |
| $\mathfrak{sl}_2(\mathbb Q)$ | 3 | yes | 0 | 6 | 6 | 6 | 6 |
| $F^2$ over $\mathbb F_2$ | 2 | yes | 1 | 4 | 4 | 1 | 3 |
| Heisenberg $h_3$, $\mathbb F_2$ | 3 | yes | 2 | 8 | 8 | 4 | 6 |
| Heisenberg $h_3$, $\mathbb F_3$/$\mathbb Q$ | 3 | yes | 2 | 8 | 8 | 6 | 6 |
| $Q$ over $\mathbb F_2$ | 4 | no | 0 | 13 | 12 | 10 | 13 |
| age(1) over $\mathbb F_3$ | 4 | no | 2 | 13 | 12 | 11 | 11 |
| age(1) over $\mathbb Q$ | 4 | no | 1 | 13 | — | — | 12 |
| $F_4$ filiform over $\mathbb F_3,\mathbb Q$ | 4 | yes | 2 | 14 | 14 | 12 | 12 |
| $L_5$ over $\mathbb F_2,\mathbb F_3,\mathbb Q$ | 5 | no | 3 | 22 | 21 | — ($19$ in char $\ne2$) | 19 |
| $E_6$ over $\mathbb F_2$ | 6 | yes | 4 | 32 | 32 | — | 28 |

The entries follow from the exact script, (2), (5), and the wedge
dimensions.  In characteristic $\ne2$, $C_L=C_L^+$, so the $C_L$ entries
coincide with the $C_L^+$ entries.  For $L_5$ and $E_6$ in characteristic
$\ne2$: $L_5$ has $\dim M=25-3=22$, $\dim K=15+6=21$ (the symmetric tensors
have dimension $15$ and $K'_{L_5}$ has dimension $6$), and
$\dim C^+=22-3=19$; $E_6$ has $\dim M=36-4=32$, $\dim K=32$, and
$\dim C^+=32-4=28$.  The dash in the $C_L$ column for $L_5$ over $\mathbb F_2$
reflects the characteristic-$2$ correction of Proposition 1(6).  The table
exhibits all four logical possibilities:
- zpd and centrally closed: $\mathbb F$ (char $\ne2$), $\mathfrak{sl}_2(\mathbb Q)$;
- zpd but not centrally closed: $F^2$, $h_3$, $E_6$;
- centrally closed but not zpd: $Q$ over $\mathbb F_2$;
- neither zpd nor centrally closed: age(1), $L_5$.

## 7. Reproduction

Run from this directory:
```
python3 check_bd34_structural.py
```
It checks Jacobi identities, the dimensions of $M'$ and $\operatorname{span}K'$,
the exact values of $H^2$ (rational and finite-field rank computations), the
tensor-space dimensions, the explicit certificates on all commuting pairs of
$Q$ and $L_5$, and the direct equality $\operatorname{span}K'=M'$ for $E_6$
over $\mathbb F_2$.  The output must be exactly `exact_output.txt`.
