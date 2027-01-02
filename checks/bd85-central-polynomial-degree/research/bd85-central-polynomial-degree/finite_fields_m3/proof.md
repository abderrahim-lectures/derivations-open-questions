# Exact one-variable finite-field results for $M_3$

**Scope.** These results concern polynomials in one variable only. They are not a classification of multivariable polynomials and are not a proof of the all-field value $m_3=8$.

Reproduce the primary check from this member directory with
```bash
python3 research/bd85-central-polynomial-degree/finite_fields_m3/verify_one_variable.py
```
and the independent Sage check with
```bash
/opt/math/bin/sage research/bd85-central-polynomial-degree/finite_fields_m3/verify_one_variable_sage.py
```
The constructive minimal-polynomial-class check is
```bash
python3 research/bd85-central-polynomial-degree/finite_fields_m3/verify_minimal_classes.py
```
All three exit 0. Outputs are `results/bd85-finite-fields-m3/output.txt`, `results/bd85-finite-fields-m3/sage-output.txt`, and `results/bd85-finite-fields-m3/minimal-classes-output.txt`; exact data are in `results/bd85-finite-fields-m3/certificate.json` and `results/bd85-finite-fields-m3/minimal-classes.json`.

## 1. Rank criterion

For a fixed finite field $F_q$ and degree $m$, let
$$V_m=\left\{\sum_{k=1}^m a_kx^k:a_k\in F_q\right\}.$$
For every $A\in M_3(F_q)$, the nine matrix entries of $\sum a_kA^k$ give nine linear entry rows in the $m$ coefficients. The six off-diagonal entries of the evaluated matrix and its two diagonal differences (entry $00$ minus entry $11$, and entry $11$ minus entry $22$) give eight scalar-matrix constraint rows. Let $E_m$ and $H_m$ be the resulting evaluation matrices using all $q^9$ matrices. Then
$$\operatorname{PI}_m=\ker E_m,\qquad C_m=\ker H_m,$$
where $C_m$ is the space of one-variable central polynomial functions of degree at most $m$. Since the central constraints are linear combinations of entry constraints, $\operatorname{PI}_m\subseteq C_m$. A strict inequality is detected exactly by $\operatorname{rank}H_m<\operatorname{rank}E_m$.

All ranks below were computed by exact modular elimination in Python and independently by Sage using transposed evaluation matrices.

### 1.1 Minimal-polynomial classes

If $A$ has minimal polynomial $m$, then $F_q[A]\cong F_q[t]/(m)$. For a one-variable polynomial $p$,
$$p(A)=0\iff m\mid p,\qquad p(A)\text{ is scalar}\iff p\bmod m\text{ is constant}.$$
Both properties therefore depend only on $m$, not on the particular matrix $A$. One representative of each occurring minimal polynomial gives evaluation matrices with the same identity and central kernels as the full matrix enumeration; equal kernels in the same $m$-dimensional coefficient space also give equal ranks.

The occurring classes have a constructive description. Every scalar gives a degree-1 minimal polynomial. Every reducible monic quadratic occurs: distinct roots $a,b$ use $\operatorname{diag}(a,b,a)$, and a repeated root $a$ uses $J_2(a)\oplus[a]$. Every monic cubic occurs as the minimal polynomial of its companion matrix. An irreducible quadratic cannot be the minimal polynomial of a $3\times3$ matrix: its characteristic polynomial would be $m(t-a)$, and the rational-canonical divisibility condition would force a linear invariant factor to divide the irreducible $m$. Cayley--Hamilton excludes degree above 3.

Thus there are $q+q(q+1)/2+q^3$ classes: 13 for $q=2$ and 36 for $q=3$. `verify_minimal_classes.py` constructs these representatives, computes every rank from them, and separately audits all $q^9$ matrices to prove that no minimal-polynomial class is missing. It also recovers the unique F_2 coefficient vector below.

## 2. $M_3(\mathbb F_2)$: the one-variable threshold is 10

For $1\le m\le9$,
$$\operatorname{rank}E_m=\operatorname{rank}H_m=m,$$
so $\operatorname{PI}_m=C_m=0$. At $m=10$,
$$\operatorname{rank}E_{10}=10,\qquad \operatorname{rank}H_{10}=9,$$
so $\operatorname{PI}_{10}=0$ and $\dim C_{10}=1$.

An independent exhaustive enumeration of all $2^{10}-1$ nonzero coefficient vectors found exactly one central vector, namely
$$\boxed{p(x)=x^4+x^5+x^6+x^8+x^9+x^{10}}.$$
Among all 512 matrices in $M_3(\mathbb F_2)$, 464 satisfy $p(A)=0$ and 48 satisfy $p(A)=I_3$. For example,
$$A=\begin{pmatrix}0&0&1\\0&1&1\\1&1&0\end{pmatrix},
\qquad p(A)=I_3.$$
Thus $p$ is central and non-PI, and the least degree of a one-variable central non-PI polynomial function on $M_3(\mathbb F_2)$ is exactly 10. Sage independently evaluated $p$ on all 512 matrices and confirmed the same value distribution.

## 3. $M_3(\mathbb F_3)$ through degree 8

For every $1\le m\le8$, exact evaluation on all $3^9=19683$ matrices gives
$$\operatorname{rank}E_m=\operatorname{rank}H_m=m.$$
Hence both the one-variable identity space and the one-variable central space are zero in each degree at most 8. No claim is made here about degree 9 or higher, other numbers of variables, or other fields.

## 4. Centrality does not extend to $\mathbb F_4$

Let $\mathbb F_4=\mathbb F_2(u)$ with $u^2+u+1=0$, and encode $0,1,u,1+u$ by $0,1,2,3$. The primary checker exhaustively verifies the multiplication table's associativity, distributivity, and inverses. For the polynomial $p$ above and
$$B=\begin{pmatrix}0&0&0\\0&0&1\\0&1&u\end{pmatrix},$$
exact evaluation gives
$$p(B)=\begin{pmatrix}0&0&0\\0&u&u+1\\0&u+1&u+1\end{pmatrix},$$
which is not scalar. Sage independently produced the same matrix. Therefore centrality of $p$ over $\mathbb F_2$ does not persist under the field extension to $\mathbb F_4$, and passage to an algebraic closure is invalid for arbitrary finite-field central polynomial functions.
