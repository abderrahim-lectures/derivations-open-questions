# BD-63: finite-field non-geometric maximal singular subspaces

Member m6, swarm smycxdvql, direction d11.

## Setting and main point

Let $F$ be a field, $n\ge1$. A linear subspace $V\le M_n(F)$ is **singular**
if $\det A=0$ for every $A\in V$ (the definition evaluates the determinant only
at the $F$-points of $V$). It is **maximal singular** if it is inclusion-maximal
among singular $F$-subspaces. Two spaces are equivalent if $W=PVQ$ with
$P,Q\in GL_n(F)$.

For a basis $A_1,\dots,A_m$ of $V$ put
$$
f_V(x_1,\dots,x_m)=\det(x_1A_1+\dots+x_mA_m).
$$
This is a homogeneous polynomial of degree $n$ over $F$ (in $m$ variables).
We call $V$ **geometrically singular** if $f_V=0$ as a polynomial, equivalently
if $V\otimes_F\overline F$ consists of singular matrices. Over an algebraically
closed field the two notions agree; over a finite field they need not.

The result below shows that over finite fields with $q\le n-1$ there are
maximal singular subspaces which are **not** geometrically singular. Hence the
geometric classification of maximal singular spaces (for $n\le4$ over
algebraically closed fields, and its geometric families for $n\ge5$) does not
classify maximal singular spaces over such finite fields: additional
finite-field-only maximal spaces exist. Over $F_q$ with $q\ge n$ this pathology
disappears.

## Theorem 1 (threshold: $|F|\ge n$ forces geometric singularity)

Let $K$ be a field and $V\le M_n(K)$ a singular subspace.

1. If $K$ is infinite, then $V$ is geometrically singular.
2. If $K=\mathbb F_q$ with $q\ge n$, then $V$ is geometrically singular.

**Proof.** With a basis as above, $f_V$ is homogeneous of degree $n$. In case
(1), a nonzero polynomial over an infinite field cannot vanish at all points of
$K^m$. In case (2), use the following normal-form lemma for functions on
$\mathbb F_q^m$: every function $\mathbb F_q^m\to\mathbb F_q$ has a unique
representative polynomial with degree $<q$ in each variable (obtained by the
reductions $x_i^q\mapsto x_i$), since the Lagrange interpolation basis
$\prod_{i=1}^m\prod_{\alpha\in\mathbb F_q,\alpha\ne\beta_i}(x_i-\alpha)$
(spanned by monomials $\prod x_i^{e_i}$, $0\le e_i<q$) has dimension $q^m$.
Suppose $f_V(a)=0$ for all $a\in\mathbb F_q^m$. If $n<q$, every monomial of
$f_V$ already has all exponents $<q$, so its normal form is $f_V$ itself, and
$f_V=0$. If $n=q$, the only monomials of $f_V$ having an exponent $\ge q$ are
the pure powers $c_i x_i^q$ (total degree is $q$). After reduction they become
$c_i x_i$ (degree $1$), while all other monomials keep a degree-$q$ shape with
all exponents $<q$; these reduced monomials are distinct, so the zero normal
form forces every coefficient of $f_V$ to vanish. Hence $f_V=0$ in all cases.
$\square$

Note that for $q\ge n$ the conclusion is only geometric singularity of $V$; a
maximal $\mathbb F_q$-singular space can still be a non-split Galois form or an
intersection of geometric maximal spaces. That is a different question and is
not settled here.

## Theorem 2 (existence for every finite $\mathbb F_q$ with $n\ge q+1$)

Let $q$ be a prime power and $n\ge q+1$. Then:

(a) There exists a $2$-dimensional $\mathbb F_q$-singular subspace
$V_0\le M_n(\mathbb F_q)$ whose determinant polynomial $f_{V_0}$ is nonzero.

(b) There exists a maximal $\mathbb F_q$-singular subspace of $M_n(\mathbb F_q)$
which is not geometrically singular.

Moreover an explicit singular space $U(D_{n,q})$ of dimension
$(n-q+1)+n(n-1)/2$ is given below, and every maximal $\mathbb F_q$-singular
space containing it is non-geometrically singular.

**Proof.** Let $L_1,\dots,L_{q+1}$ be representatives of the $q+1$ lines of
linear forms on $\mathbb F_q^2$: for example
$$
\{a x+b y:\ [a:b]\in\mathbb P^1(\mathbb F_q)\}.
$$
Their product
$H(x,y)=\prod_{i=1}^{q+1}L_i(x,y)$ is a nonzero homogeneous polynomial of
degree $q+1$ (distinct irreducible linear factors), and $H(x,y)=0$ for all
$(x,y)\in\mathbb F_q^2$: for $(0,0)$ it is clear, and for $(x,y)\ne(0,0)$ one
of the $q+1$ projective covectors vanishes at $(x,y)$. Put $r=n-q-1\ge0$ and
$$
P(x,y,z_1,\dots,z_r)=H(x,y)\;z_1\cdots z_r
$$
(with $P=H$ if $r=0$). This is a nonzero homogeneous polynomial of degree $n$
and it vanishes at every point of $\mathbb F_q^{r+2}$ because $H$ vanishes at
every $(x,y)$.

Let $D_{n,q}\le\mathbb F_q^n$ be the $2+r=n-q+1$-dimensional space of
diagonal vectors
$$
\big(L_1(x,y),\dots,L_{q+1}(x,y),\,z_1,\dots,z_r\big).
$$
Let $U(D_{n,q})$ be the space of all upper-triangular $n\times n$ matrices
whose diagonal lies in $D_{n,q}$ (the strictly upper-triangular entries are
arbitrary). Its dimension is
$$
\dim U(D_{n,q})=\dim D_{n,q}+\frac{n(n-1)}2=(n-q+1)+\frac{n(n-1)}2.
$$
For $A\in U(D_{n,q})$ the matrix is upper triangular, so $\det A$ is the
product of its diagonal entries:
$$
f_{U(D_{n,q})}(x,y,z_1,\dots,z_r)=H(x,y)\,z_1\cdots z_r=P\ne0
\quad\text{as a polynomial,}
$$
while for every $(x,y,z)\in\mathbb F_q^{r+2}$ this value is $0$. Thus
$U(D_{n,q})$ is $\mathbb F_q$-singular and not geometrically singular. Its
$2$-dimensional subspace obtained by setting $z_j=x$ for all $j$ (i.e. the
diagonal vectors $(L_1(x,y),\dots,L_{q+1}(x,y),x,\dots,x)$, depending only on
the two parameters $x,y$) is the diagonal pencil of part (a): its determinant
polynomial is $H(x,y)x^r\ne0$, and it vanishes at every point of
$\mathbb F_q^2$ because $H$ does. Since $M_n(\mathbb F_q)$
has finitely many subspaces, $U(D_{n,q})$ is contained in a maximal
$\mathbb F_q$-singular space $W$. Such a $W$ cannot be geometrically singular,
since if it were then its subspace $U(D_{n,q})$ would also have zero determinant
polynomial. Hence $W$ is maximal $\mathbb F_q$-singular and not geometrically
singular. $\square$

For $q=2$ and $n=q+1=3$ the degree-$3$ form is
$H(x,y)=xy(x+y)$, which vanishes on all of $\mathbb F_2^2$ and is nonzero over
$\overline{\mathbb F}_2$. For $q=3,n=4$ one may take
$H(x,y)=xy(x+y)(x-y)=x^3y-xy^3$.

## Explicit certified maximal examples

The following four spaces are given by explicit bases. For each, the checker
verifies exactly (over $\mathbb F_q$, finite enumeration): linear independence,
that every element of the span has determinant $0$ over $\mathbb F_q$, that the
determinant polynomial is nonzero by evaluating it at an explicit matrix over
$\mathbb F_{q^2}$ with nonzero determinant, and maximality over $\mathbb F_q$
by exhaustive coset checking using the following criterion.

**Maximality criterion.** Let $W\le M_n(\mathbb F_q)$ be singular. Then $W$ is
maximal singular iff for every $A\notin W$ there exists $w\in W$ with
$\det(A+w)\ne0$. Indeed, if a strictly larger singular $U$ exists, take
$A\in U\setminus W$; then $w+A\in U$ is singular for every $w\in W$, so no
witness exists. Conversely if $\det(A+w)=0$ for all $w\in W$, then for
$c\in\mathbb F_q^\times$,
$\det(w+cA)=c^n\det(c^{-1}w+A)=0$ and for $c=0$ it is $0$, so $W+\mathbb F_qA$
is singular. Enumerating one representative in each coset of $W$ (using a
complement basis) is therefore an exact maximality test.

### 1. $n=3,q=2$: $W_{3,2}=U(D_{3,2})$, dimension $5$

Basis matrices (row-major, entries in $\mathbb F_2$):
$$
\begin{pmatrix}1&0&0\\0&1&0\\0&0&0\end{pmatrix},\quad
\begin{pmatrix}0&0&0\\0&1&0\\0&0&1\end{pmatrix},\quad
E_{01},\ E_{02},\ E_{12}.
$$
Equivalently, all matrices
$$
\begin{pmatrix}x&b&c\\0&x+y&e\\0&0&y\end{pmatrix},
\qquad x,y,b,c,e\in\mathbb F_2.
$$
Determinant polynomial: $x(x+y)y$. It vanishes on all $\mathbb F_2^2$
(if $x=0$ or $y=0$ clear; if $x=y=1$, $x+y=0$), and is nonzero as a
polynomial. Over $\mathbb F_4=\mathbb F_2(\omega)$, $\omega^2+\omega+1=0$, the
diagonal matrix with entries $(\omega,\omega+1,1)$ lies in $W_{3,2}\otimes
\mathbb F_4$ and has determinant $1\ne0$. Maximality over $\mathbb F_2$:
there are $2^{9-5}=16$ cosets, $15$ nonzero ones; the checker finds an
invertible representative in every one ($90$ determinant tests;
witness digest `9391c097bd0b7f37`). Thus $W_{3,2}$ is a maximal
$\mathbb F_2$-singular space which is not geometrically singular.

### 2. $n=4,q=2$: $W_{4,2}=U(D_{4,2})$, dimension $9$

Basis:
$\operatorname{diag}(1,1,0,0)$ (i.e. $E_{00}+E_{11}$),
$\operatorname{diag}(0,1,1,0)$ ($E_{11}+E_{22}$),
$E_{33}$, and the six strictly upper matrices
$E_{01},E_{02},E_{03},E_{12},E_{13},E_{23}$.
Equivalently all matrices
$$
\begin{pmatrix}
x&*&*&*\\
0&x+y&*&*\\
0&0&y&*\\
0&0&0&z
\end{pmatrix},
\qquad x,y,z\in\mathbb F_2,\ \text{strict upper entries arbitrary}.
$$
Determinant polynomial: $x(x+y)yz$. It vanishes on all $\mathbb F_2^3$, and
is nonzero. Over $\mathbb F_4$, the diagonal matrix
$(\omega,\omega+1,1,1)$ lies in the space and has determinant $1\ne0$.
Maximality over $\mathbb F_2$: $2^{16-9}=128$ cosets, $127$ nonzero ones,
all certified ($2362$ determinant tests; witness digest
`e6ba3eb80ba28789`). This space is also the block-upper space with top-left
$W_{3,2}$ plus arbitrary $3\times1$ cross block and scalar bottom block.

### 3. $n=4,q=3$: $W_{4,3}=U(D_{4,3})$, dimension $8$

Basis:
$\operatorname{diag}(1,1,1,0)$ ($E_{00}+E_{11}+E_{22}$),
$\operatorname{diag}(0,1,2,1)$ ($E_{11}+2E_{22}+E_{33}$),
and the six strictly upper matrices
$E_{01},E_{02},E_{03},E_{12},E_{13},E_{23}$.
Equivalently all matrices
$$
\begin{pmatrix}
x&*&*&*\\
0&x+y&*&*\\
0&0&x+2y&*\\
0&0&0&y
\end{pmatrix},
\qquad x,y\in\mathbb F_3,\ \text{strict upper entries arbitrary}.
$$
Determinant polynomial:
$x(x+y)(x+2y)y=xy(x+y)(x-y)$. It vanishes on all $\mathbb F_3^2$ (if
$xy=0$ clear; otherwise $x/y=\pm1$, so $x^2-y^2=0$), and is nonzero.
Over $\mathbb F_9=\mathbb F_3(t)/(t^2+1)$, the diagonal matrix
$(t,t+1,t+2,1)$ lies in the space and has determinant $t\ne0$.
Maximality over $\mathbb F_3$: $3^{16-8}=6561$ cosets, $6560$ nonzero ones,
all certified ($564358$ determinant tests; witness digest
`123ed9f7ff2d7f27`).

### 4. $n=5,q=2$: $W_{5,2}=\left\{\begin{pmatrix}A&B\\0&C\end{pmatrix}:
A\in W_{3,2},\ B\in M_{3\times2}(\mathbb F_2),\ C\in M_2(\mathbb F_2)
\right\}$, dimension $15$

Basis: the five basis matrices of $W_{3,2}$ embedded in the top-left
$3\times3$ block; the six matrices $E_{ij}$ with $0\le i\le2$, $3\le j\le4$
(arbitrary $3\times2$ block $B$); and the four matrices $E_{ij}$ with
$3\le i,j\le4$ (arbitrary $2\times2$ block $C$).
Equivalently all block-upper-triangular $5\times5$ matrices with
$A\in W_{3,2}$, arbitrary $B\in M_{3\times2}$, arbitrary $C\in M_2$.
Determinant: $\det\begin{pmatrix}A&B\\0&C\end{pmatrix}=\det(A)\det(C)$,
and $\det(A)=x(x+y)y$ vanishes for all $x,y\in\mathbb F_2$; hence the space is
$\mathbb F_2$-singular. The determinant polynomial is nonzero: over $\mathbb F_4$
take $A=\operatorname{diag}(\omega,\omega+1,1)\in W_{3,2}\otimes\mathbb F_4$,
$B=0$, $C=I_2$; the determinant is $1\ne0$.
Maximality over $\mathbb F_2$: $2^{25-15}=1024$ cosets, $1023$ nonzero ones,
all certified ($1790637$ determinant tests; witness digest
`47aee9ee14e1640f`).

Note that the direct construction $U(D_{5,2})$ has dimension
$4+10=14$ and is **not** maximal: it is strictly contained in $W_{5,2}$
which adds the missing lower-right entry $E_{43}$. This illustrates that the
upper-triangular construction is only a starting point; maximality is a
separate property and is certified above by exhaustive coset search.

## Exact checker and reproduction

The standalone checker is `bd63_ff_checker.py` in this directory. It uses only
exact integer arithmetic; for $\mathbb F_2$ matrices are bit masks and for
$\mathbb F_3$ integer tuples, and extension fields $\mathbb F_4,\mathbb F_9$
use exact pair arithmetic. It reproduces all bases, singularity checks,
extension-field witnesses, maximality coset counts, determinant-test counts and
witness digests. Run from this directory:

```
python3 bd63_ff_checker.py
```

The captured output is `out/exact_output.txt`. The four witness digests above
are SHA-256 prefixes of the concatenation of (coset representative, witness)
pairs in the deterministic enumeration order of the checker; the full digests
are printed by the checker.

## What this does and does not claim

Proved here, for all fields/hypotheses stated:

1. For every finite $\mathbb F_q$ and every $n\ge q+1$, there exist maximal
   $\mathbb F_q$-singular subspaces of $M_n(\mathbb F_q)$ that are not
   geometrically singular (Theorem 2), including explicit exact certificates for
   $(n,q)=(3,2),(4,2),(4,3),(5,2)$.
2. For every field with $|F|\ge n$ (or infinite), every $F$-singular subspace is
   geometrically singular (Theorem 1).

Not claimed here: a classification of all maximal singular subspaces over
$\mathbb F_q$ for any $n$ (including $n=3,4$ over small fields, which involves
also non-geometric spaces), nor the geometric classification over algebraically
closed fields for $n\le4$ or the structure for $n\ge5$ (covered by other
directions of this swarm). In particular, for finite fields with $q<n$ the
geometric list is strictly incomplete for every $n\ge q+1$, not just for small
$n$.
