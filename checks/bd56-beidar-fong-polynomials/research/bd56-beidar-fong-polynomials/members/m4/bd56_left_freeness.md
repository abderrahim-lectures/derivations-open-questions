# BD-56 calibration: exact left one-sided \(d\)-freeness thresholds

## 1. Precise property studied

Let \(A\) be a unital associative ring, with \(1\ne 0\) when \(A\) is called nonzero. We do not assume \(A\) commutative.

Define \(L_d(A)\) (left one-sided \(d\)-freeness, zero right side) as follows: for every integer \(1\le m\le d\), every family of arbitrary set maps
\[
F_i:A^{m-1}\longrightarrow A\qquad (1\le i\le m)
\]
satisfying
\[
\sum_{i=1}^{m} F_i(x_1,\ldots,\widehat{x_i},\ldots,x_m)\,x_i=0
\qquad\text{for all }x_1,\ldots,x_m\in A
\tag{LO}
\]
must have every \(F_i\) identically zero. Here \(\widehat{x_i}\) means that \(x_i\) is omitted; no additivity or polynomiality of the \(F_i\) is assumed. This is exactly the one-sided zero-RHS condition (1) used in the Beidar--Fong/Benković--Eremita framework.

Write \(\lambda(A)=\max\{d:\ L_d(A)\text{ holds}\}\in\mathbb N\cup\{\infty\}\) when the maximum exists. Failure at a given \(m\) automatically gives failure of \(L_d\) for every \(d\ge m\), since \(L_d\) quantifies over all \(1\le m\le d\).

## 2. Degrees 1 and 2: exact criterion

**Lemma 1 (degree \(1\)).** Every unital ring \(A\) satisfies \(L_1(A)\).

*Proof.* Here \(m=1\), so \(F_1:A^0\to A\) is a constant \(a\in A\), and the identity is \(a x=0\) for all \(x\in A\). Taking \(x=1\) gives \(a=0\). \(\square\)

**Lemma 2 (degree \(2\)).** For a unital ring \(A\),
\[
L_2(A)\quad\Longleftrightarrow\quad
\{a\in A:\ a(xy-yx)=0\text{ for all }x,y\in A\}=\{0\}.
\tag{2}
\]
Equivalently, \(L_2(A)\) holds iff the left annihilator of the additive commutator subgroup \([A,A]\) is zero.

*Proof.* Suppose \(F_1(y)x+F_2(x)y=0\) for all \(x,y\in A\). Setting \(x=1\) gives
\[
F_1(y)+F_2(1)y=0,\qquad\text{so }F_1(y)=-F_2(1)y.
\]
Setting \(y=1\) gives
\[
F_1(1)x+F_2(x)=0,\qquad\text{so }F_2(x)=-F_1(1)x.
\]
Put \(a=F_2(1)\). Taking \(x=y=1\) in either relation gives \(F_1(1)=-a\). Hence
\[
F_1(y)=-ay,\qquad F_2(x)=ax.
\]
Substitution into the original identity yields
\[
-ayx+axy=a(xy-yx)=0\qquad\text{for all }x,y\in A.
\]
Thus a nonzero solution exists exactly when \(a[A,A]=0\) for some \(0\ne a\in A\). Conversely any such \(a\) gives the nonzero solution \(F_1(y)=-ay,\ F_2(x)=ax\). \(\square\)

## 3. First ring consequences

Assume \(R\) is a nonzero commutative unital ring.

**Proposition 3.**
1. For every \(n\ge2\), \(M_n(R)\) satisfies \(L_2\).
2. For every \(n\ge2\), the upper-triangular matrix ring \(T_n(R)\) fails \(L_2\), hence \(\lambda(T_n(R))=1\).
3. The scalar ring \(R\) itself fails \(L_2\), hence \(\lambda(R)=1\).
4. For every nonempty finite poset \(P\), the incidence algebra \(I(P,R)\) (in particular \(T_n(R)\) for a chain) fails \(L_2\), hence \(\lambda(I(P,R))=1\).

*Proof.*
(1) Let \(E_{ij}\) be the standard matrix units of \(M_n(R)\), and suppose \(a\in M_n(R)\) satisfies \(a[M_n(R),M_n(R)]=0\). For \(j\ge2\),
\[
[E_{11},E_{1j}]=E_{1j}-0=E_{1j},
\]
so \(aE_{1j}=0\). Multiplication by \(E_{1j}\) isolates the first column of \(a\); hence the first column of \(a\) is zero. For \(i\ge2\),
\[
[E_{11},E_{i1}]=0-E_{i1}=-E_{i1},
\]
so \(aE_{i1}=0\); multiplication by \(E_{i1}\) isolates the \(i\)-th column of \(a\). Thus every column of \(a\) is zero, so \(a=0\). By Lemma 2, \(L_2(M_n(R))\) holds.

(2) Every commutator of two upper-triangular matrices is strictly upper triangular. If \(n\ge2\), the matrix unit \(E_{nn}\) is nonzero and \(E_{nn}E_{ij}=0\) for every \(1\le i<j\le n\), because \(E_{nn}E_{ij}\) is nonzero only when \(n=i\), impossible for \(i<j\le n\). Hence \(E_{nn}[T_n(R),T_n(R)]=0\), and Lemma 2 gives failure of \(L_2\). Since \(L_1\) always holds, the maximal left threshold is \(1\).

(3) \(R\) is commutative, so \([R,R]=0\); any nonzero \(a\in R\) satisfies \(a[R,R]=0\). Lemma 2 applies.

(4) Write \(e_{xy}\) (\(x\le y\)) for the standard basis of \(I(P,R)\), with \(e_{xy}e_{uv}=\delta_{y,u}e_{xv}\). Let \(J=\operatorname{span}_R\{e_{xy}:x<y\}\). Decomposing an incidence algebra element into its diagonal part and its \(J\)-part shows that every commutator lies in \(J\); conversely, for \(x<y\), \([e_{xx},e_{xy}]=e_{xy}\), so \([I(P,R),I(P,R)]=J\). Choose a maximal element \(m\in P\). Then \(e_{mm}J=0\), because \(e_{mm}e_{xy}\ne0\) would require \(m=x<y\), contrary to maximality of \(m\). Since \(e_{mm}\ne0\), Lemma 2 gives failure of \(L_2\). Combined with \(L_1\), \(\lambda(I(P,R))=1\). \(\square\)

## 4. Universal degree-3 obstruction on \(M_2(R)\)

**Theorem 4.** For every nonzero commutative unital ring \(R\), \(M_2(R)\) satisfies \(L_1,L_2\) and fails \(L_3\). Consequently
\[
\boxed{\lambda\big(M_2(R)\big)=2.}
\]

*Proof.* \(L_1\) holds by Lemma 1 and \(L_2\) by Proposition 3(1). We construct a nonzero one-sided identity at \(m=3\).

For arbitrary \(x,y,z\in M_2(R)\), write
\[
x=\begin{pmatrix}a&b\\ c&d\end{pmatrix},\qquad
y=\begin{pmatrix}e&f\\ g&h\end{pmatrix},\qquad
z=\begin{pmatrix}i&j\\ k&l\end{pmatrix}.
\]
Let \(E_{11}=\begin{pmatrix}1&0\\0&0\end{pmatrix}\) and \(E_{12}=\begin{pmatrix}0&1\\0&0\end{pmatrix}\), and define
\[
\begin{aligned}
F_1(y,z)&=\bigl(-e(j+l)+f(i+k)\bigr)E_{11},\\
F_2(x,z)&=\bigl(a(j+l)-b(i+k)\bigr)E_{11},\\
F_3(x,y)&=\bigl(be-af\bigr)(E_{11}+E_{12}).
\end{aligned}
\tag{4}
\]
Set
\[
A_0=-e(j+l)+f(i+k),\quad
B_0=a(j+l)-b(i+k),\quad
C_0=be-af.
\]
Then
\[
F_1(y,z)x=A_0\begin{pmatrix}a&b\\0&0\end{pmatrix},\quad
F_2(x,z)y=B_0\begin{pmatrix}e&f\\0&0\end{pmatrix},\quad
F_3(x,y)z=C_0\begin{pmatrix}i+k&j+l\\0&0\end{pmatrix},
\]
because \((E_{11}+E_{12})z=\begin{pmatrix}i+k&j+l\\0&0\end{pmatrix}\). In the \((1,1)\)-entry of the sum we get
\[
\begin{aligned}
&A_0a+B_0e+C_0(i+k)\\
&\quad=\bigl(-e(j+l)+f(i+k)\bigr)a
+\bigl(a(j+l)-b(i+k)\bigr)e
+(be-af)(i+k)=0,
\end{aligned}
\]
and in the \((1,2)\)-entry we get
\[
\begin{aligned}
&A_0b+B_0f+C_0(j+l)\\
&\quad=\bigl(-e(j+l)+f(i+k)\bigr)b
+\bigl(a(j+l)-b(i+k)\bigr)f
+(be-af)(j+l)=0.
\end{aligned}
\]
All terms cancel pairwise, with no division and with no characteristic assumption. Hence
\[
F_1(y,z)x+F_2(x,z)y+F_3(x,y)z=0
\qquad\text{for all }x,y,z\in M_2(R).
\tag{5}
\]
The maps are nonzero: for example
\[
F_1(I,E_{22})=-E_{11},\qquad
F_2(I,E_{22})=E_{11},\qquad
F_3(I,E_{12})=-(E_{11}+E_{12}).
\]
Thus \(L_3(M_2(R))\) fails. Moreover \(F_3(I,E_{12})\) is not central in \(M_2(R)\) (the center of \(M_2(R)\) is \(RI\)), so (5) is nonstandard even if one allows central-valued standard coefficient functions. \(\square\)

The identity in (4)--(5) is integral: it holds in \(M_2(\mathbb Z[\text{entries}])\). Thus it has nothing to do with finiteness of the field. It also does not contradict the Amitsur--Levitzki theorem: the minimal *noncommutative polynomial* identity of \(M_2\) is \(s_4\) of degree \(4\), while the coefficient maps \(F_i\) here are arbitrary coordinate-linear functions of matrix entries, hence are genuine functional-identity coefficients rather than a noncommutative polynomial of degree \(3\).

## 5. Position relative to full \(d\)-freeness and the \((2m)\) condition

The standard (two-sided, central-term-allowed) notion of \(d\)-freeness is stronger than just one equation; the exact threshold for simple rings is known. In Brešar's survey [1, Theorem 3.26 and Corollary 3.27], a simple unital ring \(R\) is \(d\)-free if and only if \(\dim_{Z(R)}R\ge d^2\). Hence \(M_n(F)\) over a field \(F\) is \(d\)-free if and only if \(d\le n\).

In the standard definition of \(d\)-freeness, the standard solution of a one-sided zero-RHS identity
\(\sum_i E_i(x_1,\ldots,\widehat{x_i},\ldots,x_m)x_i=0\) has \(E_i=0\) (see the standard-solution formula (3.3) in [1] with the right index set \(J=\varnothing\): the sum over \(J\) is empty, and the central terms \(\lambda_i\) are required to vanish when \(i\notin I\cap J\)). Consequently, \(d\)-freeness directly implies \(L_d\); no separate treatment of central standard terms is needed.

By [1, Corollary 3.27], \(M_n(F)\) is \(d\)-free whenever \(n^2=\dim_F M_n(F)\ge d^2\), i.e. whenever \(d\le n\). Hence
\[
L_d(M_n(F))\text{ holds for }d\le n.
\tag{6}
\]
(The case \(n=2\) also follows directly from Proposition 3 and Theorem 4.)

Conversely, Brešar and Špenko [3, Section 3.2] construct, for every \(n\ge2\), a nonstandard left-sided functional identity on \(M_n(F)\) in \(n+1\) variables: if \(\widetilde Q_n\) is the noncentral part of the multilinearized Cayley--Hamilton polynomial and \(a_i\in M_n(F)\) are fixed, then
\[
\bigl[\widetilde Q_n(a_1x_1,\ldots,a_nx_n),\,a_{n+1}x_{n+1}\bigr]=0
\tag{7}
\]
is a left-sided identity
\[
\sum_{k=1}^{n+1}F_k(x_1,\ldots,\widehat{x_k},\ldots,x_{n+1})x_k=0
\]
with multilinear coefficient maps \(F_k\), not all zero. They explicitly state that for \(|K|>n\) nonstandard one-sided identities exist on \(M_n(F)\) ([3, p. 5 and p. 11]; see also their explicit \(n=2\) expansion on p. 5). Therefore \(L_{n+1}(M_n(F))\) fails. Combining with (6) gives the exact field-matrix threshold
\[
\boxed{\lambda\big(M_n(F)\big)=n\qquad(n\ge2).}
\tag{8}
\]

For \(n=2\), our Theorem 4 independently gives a characteristic-free coefficient-linear witness even over an arbitrary commutative coefficient ring \(R\), not only a field.

The complete exact table is:
\[
\begin{array}{c|c}
\text{ring }A & \text{exact left one-sided threshold }\lambda(A)\\ \hline
R\text{ commutative nonzero unital} & 1\\
I(P,R)\text{ incidence algebra, }P\ne\varnothing\text{ finite poset} & 1\\
M_2(R),\ R\text{ commutative nonzero unital} & 2\\
M_n(F),\ n\ge2 & n
\end{array}
\]

For \(m=2\), the Beidar--Fong applications need degree \(2m=4\). Equation (8) says that the zero-RHS left condition is satisfied by \(M_n(F)\) exactly when \(n\ge4\), i.e. exactly when the standard full \(d\)-freeness criterion is satisfied. Thus at the level of full matrix algebras over fields there is no gain from replacing \((2m)\)-freeness by its zero-RHS one-sided part: \(M_3(F)\) already fails \(L_4\).

## 6. Exact finite-field rank cross-check (supplementary)

For completeness, the \(m=3\) system on \(M_2(\mathbb F_p)\) was also solved exactly over \(\mathbb F_2\) and \(\mathbb F_3\) by linear algebra without assuming that the unknown coefficient maps are polynomial or linear.

Every \(m=3\) identity (LO) on a unital ring \(A\) is equivalent to the data \(P,S,T:A\to A\) and \(a,b,c\in A\) satisfying
\[
P(1)=S(1)=a,\quad T(1)=b,\quad a+b+c=0,
\]
and
\[
P(z)[y,x]+S(y)[z,x]+T(x)[z,y]
+c\,zyx+b\,yzx+a\,xzy=0
\quad(\forall x,y,z\in A),
\tag{9}
\]
where \([u,v]=uv-vu\). This follows by putting one variable equal to \(1\) successively in (LO) (the same computation is valid over any unital ring and with no additivity assumption on \(F_i\)).

- For \(\mathbb F_2\): (9) plus the boundary equations has \(204\) scalar unknowns and rank \(188\), hence nullity \(16\).
- For \(\mathbb F_3\): \(984\) scalar unknowns and rank \(968\), hence nullity \(16\). The \(16\)-dimensional nullspace was reconstructed from a rank-certifying subset and every basis vector was verified against all \(3^{12}=531441\) triples \((x,y,z)\in M_2(\mathbb F_3)^3\).

The witness (4) lies in this space; the exact dimension \(16\) shows there are many other degree-3 one-sided identities.

## 7. Precise remaining wall

For \(M_n(F)\) over a field, the left one-sided threshold is now completely pinned to \(n\); what remains concerns coefficient rings and subalgebras:

1. **Matrices over arbitrary commutative rings \(R\), \(n\ge3\).** Theorem 4 settles all \(R\) for \(n=2\). For \(n\ge3\), whether the integral form of the Cayley--Hamilton one-sided identity (7) always survives zero divisors and arbitrary characteristic, and whether \(L_{n+1}(M_n(R))\) can fail earlier, has not been checked here.
2. **General subalgebras of matrix algebras.** Incidence algebras of all finite posets have threshold \(1\) by Proposition 3(4), and full \(M_2(R)\) has threshold \(2\); other subalgebras (block-triangular, parabolic, etc.) are not covered by these two extremes.
3. **Noncommutative coefficient rings.** The explicit witness (4) uses commutativity of entries in the pairwise cancellations; its extension to matrices over noncommutative coefficient rings is separate.

In terms of BD-56, the calibrated consequence is negative but sharp: every matrix algebra \(M_n(F)\) with \(n<2m\) fails not only full \((2m)\)-freeness but already the zero-RHS left \((2m)\)-free condition needed in the basic Beidar--Fong step, because it fails at degree \(n+1\le 2m\). Therefore any extension of the Beidar--Fong method to smaller matrix algebras must use additional structure of the chosen polynomial \(f\), not merely a weaker reading of the functional-identity condition.

## References

[1] M. Brešar, *Functional identities and their applications*, arXiv:2302.10451, Theorem 3.26 and Corollary 3.27 (in particular, simple unital \(R\) is \(d\)-free iff \(\dim_{Z(R)}R\ge d^2\)). Verified from the arXiv HTML version.

[2] K. I. Beidar and M. A. Chebotar, *On functional identities and \(d\)-free subsets of rings I*, Comm. Algebra 28 (2000), 3925--3951 (source of the \(d\)-free framework; cited through [1]).

[3] M. Brešar and Š. Špenko, *Functional identities on matrix algebras*, Algebr. Represent. Theory 18 (2015), 1337--1356; local copy `FImatrix.pdf`, especially Section 3.2, formula (3.1), p. 5, and p. 11. URL: https://users.fmf.uni-lj.si/bresar/documents/FImatrix.pdf . Verified from the downloaded PDF.

## Reproduction

From this directory:

```bash
python3 certify_bd56_left_freeness.py
python3 gf2_l3_m2.py            # exact GF(2) rank check: rank=188, nullity=16
g++ -O3 -std=c++17 gf_analyze.cpp -o gf_analyze
./gf_analyze 3 20000 1          # exact GF(3) rank + all-triple nullspace verification
```
