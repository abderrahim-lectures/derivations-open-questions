# Exact minimal central-polynomial degree for $M_3(\mathbb F_2)$

**Status: PROVED, with exact machine-checkable certificates.**
$$oxed{m_3(\mathbb F_2)=7.}$$
In particular, the assertion that $m_3=8$ over every field is false. This report settles only the field $\mathbb F_2$; it does not determine $m_3(F)$ for other fields of characteristic 2 or 3.

The degree-7 polynomial and the six constraint-certificate files were found by member m2 (direction d10). I copied the data unchanged and independently wrote and ran a separate checker for the word bases, every recorded constraint, every rank, the standard identity, and the example on every matrix pair. The proof below does not rely on m2's rank code.

## 1. Definitions and notation

A central polynomial is required to have zero constant term, to take only scalar-matrix values, and not to be a polynomial identity. Its degree means total degree; neither homogeneity nor multilinearity is assumed.

Encode a $3\times3$ matrix over $\mathbb F_2$ by the integer whose nine bits are its row-major entries. Thus $I_3$ is encoded by $273=2^0+2^4+2^8$. Let
$$s_6(x_1,\ldots,x_6)=\sum_{\sigma\in S_6}\operatorname{sgn}(\sigma)
 x_{\sigma(1)}\cdots x_{\sigma(6)}.$$
Over $\mathbb F_2$ every sign is $1$, so $s_6$ is the sum of all 720 permutation words.

## 2. The upper bound: a central polynomial of degree 7

The file `data/f2_m3_central_deg7.txt` defines $c=c_6+c_7$, with eight degree-6 terms
$$\begin{aligned}
c_6={}&xxyxyy+xxyyyx+xyxxyy+xyyyxx\\
     &+yxxyxy+yxyxxy+yyxxyx+yyxyxx,
\end{aligned}$$
and twenty degree-7 terms
$$\begin{aligned}
c_7={}&xxyxyyy+xxyyxyy+xxyyyxy+xxyyyyx\\
&+xyxxyyy+xyyxxyy+xyyyxxy+xyyyyxx\\
&+yxxyxyy+yxxyyxy+yxxyyyx+yxyxxyy\\
&+yxyyxxy+yxyyyxx+yyxxyxy+yyxxyyx\\
&+yyxyxxy+yyxyyxx+yyyxxyx+yyyxyxx .
\end{aligned}$$
All coefficients are $1$ in $\mathbb F_2$.

The checker evaluates $c$ on **all** $512^2=262144$ pairs in $M_3(\mathbb F_2)^2$ and checks that all six off-diagonal entries vanish and the three diagonal entries agree. Every pair passes. There are 53760 pairs with value $I_3$; all other values are zero. In particular, at
$$A=\begin{pmatrix}0&1&0\\1&0&0\\0&0&0\end{pmatrix},\qquad
B=\begin{pmatrix}0&1&1\\0&0&0\\1&0&0\end{pmatrix},$$
(encoded by $10$ and $70$), the checker obtains $c(A,B)=I_3$. Hence $c$ is not a polynomial identity and $m_3(\mathbb F_2)\le7$.

This is genuinely a nonhomogeneous phenomenon: the checker also finds a pair, $A=10$, $B=5$, at which $c_6$ alone is nonscalar. Thus the degree-7 component is essential to the displayed certificate.

## 3. Excluding every central polynomial of degree at most 6

### 3.1 Exact-support decomposition

For a polynomial $f$ and a subset $T$ of its variables, write $f_{[T]}$ for the result of setting every variable outside $T$ to zero. If $f$ takes only scalar values, so does $f_{[T]}$. For each set $S$, define the exact-support component
$$f_S=\sum_{T\subseteq S}(-1)^{|S|-|T|}f_{[T]}.$$
This is the sum of precisely those terms of $f$ whose variable set is $S$. It takes only scalar values because every term on the right does. Also $f=\sum_S f_S$. If $f$ is not an identity, at least one $f_S$ is not an identity.

Consequently, a central nonidentity polynomial of total degree at most 6 would give, after relabeling, a central nonidentity polynomial of total degree at most 6 with **full support** in $r$ variables for some $1\le r\le6$.

### 3.2 Rank certificates for every full-support space

For each $r$, the corresponding data file lists the complete basis of words of lengths $1,\ldots,6$ containing all $r$ variables. The checker independently proves completeness by checking distinctness and enumerating the full-support word count. Each listed matrix tuple gives eight linear conditions on a coefficient vector: six off-diagonal entries and two diagonal differences. A full-rank condition matrix over a **subset** of tuples is already a universal obstruction, so no sampling assumption is involved.

The independently recomputed ranks are:

| arity $r$ | full-support words | recorded tuples | rank over $\mathbb F_2$ | conclusion |
|---:|---:|---:|---:|---|
| 1 | 6 | 3 | 6 | no nonzero central vector |
| 2 | 114 | 22 | 114 | no nonzero central vector |
| 3 | 732 | 95 | 732 | no nonzero central vector |
| 4 | 1824 | 231 | 1824 | no nonzero central vector |
| 5 | 1920 | 241 | 1920 | no nonzero central vector |
| 6 | 720 | 92 | 719 | central nullity at most 1 |

For $r=6$, the checker verifies in addition that the all-ones coefficient vector satisfies every recorded condition. Thus the central kernel is exactly its one-dimensional span, namely the span of $s_6$.

### 3.3 The remaining vector is an identity

The checker evaluates $s_6$ at all $9^6=531441$ matrix-unit 6-tuples and obtains zero at every one. Since $s_6$ is multilinear and matrix units are a basis of $M_3(\mathbb F_2)$, this proves $s_6=0$ on **all** matrix 6-tuples. Therefore the one-dimensional kernel in arity 6 consists of identities.

Together with the support decomposition, these certificates rule out every central nonidentity polynomial of total degree at most 6, including nonhomogeneous and non-multilinear polynomials. Hence $m_3(\mathbb F_2)\ge7$. Section 2 gives equality.

## 4. Scope and the failed blanket reduction

This proof treats arbitrary finite-field polynomial functions directly. A multilinear computation of spaces $C_{3,m}$ and $PI_{3,m}$ alone cannot justify an all-field lower bound for arbitrary central polynomials: before using such a computation, one must prove a degree-preserving reduction that produces a nonidentity multilinear central polynomial. Scalar extension of an arbitrary central polynomial over a finite field is not automatic. The example here makes this distinction essential, not merely technical.

The result is compatible with the characteristic-zero minimum $m_3=8$. It shows that $m_d$ must be indexed by the base field, and it leaves the following precise questions open: $m_3(\mathbb F_3)$, $m_3$ over infinite characteristic-2 fields, and whether the value 7 extends to other finite characteristic-2 fields.

## 5. Files and reproduction

- `verify_f2_m3.cpp`: independent exact checker.
- `data/f2_m3_central_deg7.txt`: the 28 terms in Section 2.
- `data/f2_m3_deg6_support_n1.txt` through `n6.txt`: full-support word bases and constraint tuples.
- `SHA256SUMS`: byte-level checksums of the input data.
- `exact-output.txt`: captured successful output.

From the project root, run:

```bash
cd .ultramath/smycxd7k7/m8 && bash reproduce.sh
```

The checker uses only integer and $\mathbb F_2$ arithmetic, has no random number generator or floating point, and exits nonzero on any failed assertion.
