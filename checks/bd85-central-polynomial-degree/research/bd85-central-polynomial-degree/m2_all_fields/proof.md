# Status: PROVED — $m_2=4$ over every field

This is a self-contained proof for arbitrary noncommutative polynomials with zero constant term. No homogeneity, multilinearity, infinite-field, or algebraic-closure assumption is used. In particular, the proof includes $\mathbb F_2$ and $\mathbb F_3$.

Reproduce from this member directory with
```bash
python3 research/bd85-central-polynomial-degree/m2_all_fields/verify_m2.py
```
The checker exits 0 and prints `ALL M2 ALL-FIELD CHECKS PASSED: m_2=4 over every field`. Its output is `results/bd85-m2-all-fields/output.txt`, and the row-provenance certificate is `results/bd85-m2-all-fields/certificate.json`. Independently recompute the two saved minors with
```bash
/opt/math/bin/sage research/bd85-central-polynomial-degree/m2_all_fields/verify_minors_sage.py
```
whose output is `results/bd85-m2-all-fields/sage-output.txt`.

## 1. Lower bound: degree at most 3 is impossible

We prove the stronger statement that a central polynomial of total degree at most 3 on $M_2(F)$ is the zero polynomial.

### 1.1 A full-rank integer certificate in three variables

Order the 39 nonconstant words in three variables of lengths 1, 2, and 3 by length and then lexicographically. Thus the coefficient vector of an arbitrary polynomial of total degree at most 3 in $x_1,x_2,x_3$ lies in $F^{39}$.

Use the following 11 integer matrices, written in flattened row-major form $(a,b,c,d)=\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)$:
```text
Z=(0,0,0,0)       I=(1,0,0,1)
E11=(1,0,0,0)     E12=(0,1,0,0)
E21=(0,0,1,0)     E22=(0,0,0,1)
D12=(1,0,0,2)     U=(1,1,0,1)
L=(1,0,1,1)       G=(1,2,3,4)
D23=(2,0,0,3).
```
For each of the $11^3$ ordered triples of these matrices, evaluate all 39 words over $\mathbb Z$. If the four entry-evaluation rows are $R_{00},R_{01},R_{10},R_{11}$, form the three integer centrality rows
$$R_{01},\qquad R_{10},\qquad R_{00}-R_{11}.$$
A coefficient vector satisfies all three rows at a tuple exactly when its evaluation there is a scalar matrix. After discarding zero rows, there are 2849 rows. Their canonical TSV SHA-256 is
```text
cc8ddea9f9523a13ca460dec1ab30cf0a916426daccf3f47c5f524136929e71e.
```

The certificate file records the word and matrix orders, the hash of all 2849 rows, and every selected minor row with its matrix tuple and constraint type. Two selected $39\times39$ minors $A$ and $B$ have exact determinants
$$\det A=-729=-3^6,\qquad \det B=-512=-2^9.$$
The checker recomputes both determinants by pure-Python fraction-free Bareiss elimination and independently by SymPy. Sage also independently recomputed them as $-729$ and $-512$.

These two minors prove full column rank 39 over every field:

* in characteristic 0, both determinants are nonzero;
* in characteristic 2, $\det A$ is odd;
* in characteristic 3, $\det B=-512$ is nonzero modulo 3;
* in characteristic $p>3$, both determinants are nonzero modulo $p$, since their only prime divisors are 2 and 3.

Equivalently, $\gcd(|\det A|,|\det B|)=1$, so no prime divides both determinants. Reducing the integer rows modulo the characteristic therefore gives 39 independent central constraints in every characteristic. Consequently, every central polynomial of total degree at most 3 in three variables has zero coefficient vector.

### 1.2 Arbitrary numbers of variables

Let $c$ be central on $M_2(F)$, of total degree at most 3, in any number of variables. Choose any monomial $w$ occurring in $c$, and let $S$ be the set of variables occurring in $w$. Then $|S|\le3$. Set every variable outside $S$ to zero. Every monomial involving an outside variable vanishes, so the resulting polynomial $c_S$ in at most three variables is still central: its evaluations are a subset of the evaluations of $c$.

After relabelling and, if necessary, adjoining unused variables, Section 1.1 applies to $c_S$. Hence $c_S=0$ as a formal polynomial. Since $w$ survives this substitution, its coefficient in $c$ is zero. The monomial $w$ was arbitrary, so $c=0$.

Therefore no central non-PI polynomial of degree at most 3 exists over any field, and $m_2\ge4$. This support-restriction argument replaces the invalid finite-field polarization/closure reduction.

## 2. Upper bound: a degree-4 central non-PI polynomial

Let
$$c(x_1,x_2)=[x_1,x_2]^2=(x_1x_2-x_2x_1)^2.$$
It has zero constant term and total degree 4; its free-algebra expansion is
$$x_1x_2x_1x_2-x_1x_2x_2x_1-x_2x_1x_1x_2+x_2x_1x_2x_1.$$

Every commutator of $2\times2$ matrices has trace zero. A traceless matrix has the form
$$U=\begin{pmatrix}a&b\\c&-a\end{pmatrix},$$
and direct expansion over $\mathbb Z[a,b,c]$ gives
$$U^2=(a^2+bc)I_2.$$
Thus $c(A,B)$ is scalar for all $A,B\in M_2(F)$, in every characteristic.

It is not a polynomial identity. At $(A,B)=(E_{12},E_{21})$,
$$[A,B]=E_{11}-E_{22},\qquad [A,B]^2=I_2,$$
which is nonzero in every characteristic. Hence $m_2\le4$.

Combining the two bounds gives
$$\boxed{m_2=4\quad	ext{for every field }F.}$$

## 3. Exact checks performed

The reproduction script regenerates all 2849 rows from the word and matrix lists; checks both minors with two exact determinant implementations; verifies their gcd and characteristic coverage; symbolically checks the generic commutator trace and traceless-square identities over $\mathbb Z$; expands the degree-4 polynomial; and evaluates the non-PI witness term by term. An additional Sage run independently checked both saved minors and their gcd. No floating point, randomization, sampled rank, or external mathematical theorem is used.
