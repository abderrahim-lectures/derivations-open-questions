# BD-84 part 2, member m10: complete degree-3 classification on $M_4(\mathbb F_2)$

## Result

The field is exactly $\mathbb F_2$ (characteristic 2), and the algebra is $A=M_4(\mathbb F_2)$. Write

$$f=\sum_{\sigma\in S_3}c_\sigma x_{\sigma(1)}x_{\sigma(2)}x_{\sigma(3)}$$

in the word order $(012,021,102,120,201,210)$. A coefficient vector is encoded by the mask $\sum_i c_i2^i$. Put

$$E=c_0+c_3+c_4,\qquad O=c_1+c_2+c_5,\qquad S=E+O=\sum_i c_i.$$

All 64 polynomials are classified as follows.

| Case | Number of masks | Exact image |
|---|---:|---|
| $f=0$ | 1 | $\{0\}$ |
| $f\ne0$, $E=O=0$ | 15 | $\mathfrak{sl}_4(\mathbb F_2)$, size $2^{15}=32768$ |
| otherwise | 48 | $M_4(\mathbb F_2)$, size $2^{16}=65536$ |

Thus there is no nonzero PI, no nonzero central/scalar-image polynomial, no finer image type, and no additive-nonclosure counterexample in this case. `classification_m4f2.txt` lists the image and proof tag of every mask. The machine-checked total is `zero=1 sl4=15 M4=48`.

This report proves the result using the trace criterion from part 1, exact rank certificates, an exact finite cover, and the structural arguments below. It does not assume the general claims of the late-2026 preprints.

## 1. Elementary case and symmetries

If $S=1$, then $f(x,I,I)=Sx=x$, so the image is all of $A$. This handles 32 masks.

If $E=O=0$, part 1's trace identity gives $\operatorname{im}f\subseteq\mathfrak{sl}_4(\mathbb F_2)$. Since $\dim_{\mathbb F_2}\mathfrak{sl}_4=15$, a rank-15 linear image inside it is already all of it.

Variable relabelling by $S_3$ preserves the image. Reversing every word transposes the image (after transposing all inputs), and both $A$ and $\mathfrak{sl}_4$ are transpose-invariant. Nonzero scalar multiplication is trivial over $\mathbb F_2$. These symmetries are the only coefficient-orbit reductions used here.

The 31 nonzero masks with $S=0$ form exactly seven orbits:

| Orbit rep | Size | $E,O$ | Image | Proof for the whole orbit |
|---|---:|---|---|---|
| 03 | 6 | $1,1$ | $A$ | rank-16 witness at mask 05 |
| 06 | 6 | $0,0$ | $\mathfrak{sl}_4$ | unit specialization to a commutator |
| 10 | 3 | $1,1$ | $A$ | rank-normal-form argument at mask 33 |
| 15 | 6 | $0,0$ | $\mathfrak{sl}_4$ | rank-15 witness at mask 15 |
| 27 | 6 | $1,1$ | $A$ | rank-16 witness at mask 27 |
| 30 | 3 | $0,0$ | $\mathfrak{sl}_4$ | exact double-commutator cover |
| 63 | 1 | $1,1$ | $A$ | standard-polynomial block construction |

The sizes sum to 31. Together with the 32 elementary masks and zero, this accounts for all 64 masks.

## 2. Exact single-pair rank certificates

For fixed $a,b$, the map $L_{a,b}(c)=f(a,b,c)$ is linear. Rank 16 proves surjectivity. For a form in $W=\{E=O=0\}$, rank 15 proves image $\mathfrak{sl}_4$.

Matrices are encoded by 16-bit integers in row-major order, with bit $4i+j$ giving entry $(i,j)$, $0\le i,j<4$. The following three witnesses suffice:

| Mask | Coefficients $(c_0,\dots,c_5)$ | $a$ | $b$ | Verified rank |
|---|---|---|---|---:|
| 05 | $(1,0,1,0,0,0)$ | `0x0021` | `0x2184` | 16 |
| 27 | $(1,1,0,1,1,0)$ | `0x0021` | `0x2184` | 16 |
| 15 | $(1,1,1,1,0,0)$ | `0x0421` | `0xc218` | 15 |

Explicitly, $a=$ `0x0021` is $\operatorname{diag}(1,1,0,0)$, and $b=$ `0x2184` is

$$\begin{pmatrix}
0&0&1&0\\0&0&0&1\\1&0&0&0\\0&1&0&0
\end{pmatrix}.$$

Also $a=$ `0x0421` is $\operatorname{diag}(1,1,1,0)$, and $b=$ `0xc218` is

$$\begin{pmatrix}
0&0&0&1\\1&0&0&0\\0&1&0&0\\0&0&1&1
\end{pmatrix}.$$

`verify_m4f2.py` recomputes every selected column by direct $4\times4$ multiplication and direct evaluation of all six words, without using the C++ unit-product shortcuts. It uses a separate lowest-pivot Gaussian elimination. It also recomputes the seven orbits. The raw deterministic search output is `rank_witnesses_m4f2.txt`; its additional witnesses are consistent but are not needed for the final proof.

These certificates and orbit transfer cover the orbits 03, 15, and 27, hence 18 forms.

## 3. Orbit 06: unit specialization

The representative mask 06 is

$$f(x,y,z)=xzy+yxz.$$

At $x=I$,

$$f(I,y,z)=zy+yz=[z,y]$$

in characteristic 2. By Albert–Muckenhoupt, every trace-zero matrix over every field is a commutator, so this image contains $\mathfrak{sl}_4(\mathbb F_2)$. The trace criterion gives the reverse inclusion. Variable symmetries settle all six forms in the orbit. `verify_symbolic.py` checks the coefficient and substitution identities exactly.

## 4. Orbit 30: exact double-commutator cover

The representative mask 30 is

$$f(x,y,z)=xzy+yxz+yzx+zxy=[[x,z],y].$$

Consequently, in characteristic 2,

$$f(A,A,B)=[[A,B],A]=[A,[A,B]]=A^2B+BA^2.$$

For each fixed $A$, this is a linear map in $B$. The program `double_commutator_cover_m4f2.cpp` enumerates $A$ deterministically, computes the exact span of its 16 basis images, and takes the union. It stops after covering all 32768 trace-zero matrices. The output ends with

```text
# FINAL covered=32768 target=32768 listed_A=244
```

and the last listed matrix is `A=05d6`. Thus only a small initial deterministic segment of the $2^{16}$ possible $A$'s was needed, not the $2^{32}$ matrix pairs.

The independent `verify_double_cover.py` checks, for every one of the 244 listed $A$'s and all 16 basis matrices $B$, that direct evaluation of mask 30 at $(A,A,B)$ equals the directly computed double commutator $[A,[A,B]]$. It enumerates every listed image span and verifies that their union is exactly $\{X:\operatorname{tr}X=0\}$. Its output ends with `DOUBLE_COMMUTATOR_COVER_PASS`. Orbit transfer handles masks 30, 43, and 53.

## 5. Orbit 10: rank normal form and a commutator

This orbit contains mask 33,

$$f(x,y,z)=xyz+zyx.$$

Let $W\in M_4(\mathbb F_2)$ have rank $r$. Choose invertible $P,Q$ with

$$PWQ=D_r=\operatorname{diag}(I_r,0).$$

Let $J$ be the invertible four-cycle permutation matrix, whose diagonal is zero, and put $H=QJP$ and $A=H^{-1}$. Then

$$\operatorname{tr}(WH)=\operatorname{tr}(WQJP)
=\operatorname{tr}(PWQJ)=\operatorname{tr}(D_rJ)=0.$$

By Albert–Muckenhoupt, write $WH=[D,T]$. Direct expansion gives

$$f(A,HD,TA)=DTA+TDA=(DT+TD)A=[D,T]A=WHA=W.$$

Hence every $W$ is a value. This checked argument settles masks 10, 20, and 33.

## 6. Mask 63: the standard cubic $s_3$

In characteristic 2, mask 63 is the sum of all six words, so all standard-polynomial signs are 1.

For a scalar target $\lambda I_4$, note that $\operatorname{tr}(\lambda I_4)=0$ and

$$s_3(I,R,S)=3RS+3SR=RS+SR=[R,S].$$

Albert–Muckenhoupt therefore gives every scalar target.

Now let $W$ be nonscalar. Choose $v$ with $v,Wv$ independent; such a $v$ exists, since otherwise every vector would be an eigenvector and $W$ would be scalar. Because $v,Wv$ are independent, we can also choose a functional $\ell$ satisfying

$$\ell(v)=1,\qquad \ell(Wv)=\operatorname{tr}W.$$

In the decomposition $\ker\ell\oplus\mathbb F_2v$, write

$$W=\begin{pmatrix}T&U\\V&w\end{pmatrix},\qquad w=\operatorname{tr}W.$$

Then $U\ne0$ (otherwise $Wv=wv$), and $\operatorname{tr}T=0$ because the characteristic is 2. Choose $3\times3$ matrices $B,D$ with $[B,D]=T$, and a row $C$ with $CU=w$; the latter exists because $U\ne0$. Define block inputs

$$X=\begin{pmatrix}D&0\\C&1\end{pmatrix},\qquad
Y=\begin{pmatrix}I_3&0\\0&0\end{pmatrix},\qquad
Z=\begin{pmatrix}B&U\\V&0\end{pmatrix}.$$

Exact expansion of all six words gives

$$s_3(X,Y,Z)=
\begin{pmatrix}[B,D]&U\\V&CU\end{pmatrix}=W.$$

Conjugating the inputs back to the standard basis gives the original target. `verify_symbolic.py` verifies this block identity symbolically over $\mathbb F_2$, with noncommutative block atoms and a central scalar parameter; it does not rely on numerical examples. Therefore mask 63 is surjective.

## 7. Literature audit and verification status

- `sources/preprint-2611.00195v1-degrees3-4-arbitrary-fields.txt` (Tang, Theorem 1.3) claims the same cubic classification over arbitrary fields; Proposition 2.2 and Proposition 5.1 are relevant to this case. The whole preprint, including its quartic sections, was **not** audited and is **not** used as authority here. The needed characteristic-2 arguments were independently checked above, and the proper traceless orbit was replaced by an exact finite certificate.
- [Vitas, arXiv:2310.15600](https://arxiv.org/abs/2310.15600), Theorems 3.3 and 3.6 in the local v2 text, require characteristic different from 2 and 3 or characteristic $p\ge5$, respectively, and concern algebraically closed extensions. They do not cover $M_4(\mathbb F_2)$ and were not used.
- `sources/preprint-2611.00206v2-large-order.txt`, Theorem 1.1, asserts the result only for $n\ge B(d)$. The audited statement gives no bound $B(3)\le4$, so it does not settle this small case and was not used.

## 8. Exact remaining wall outside this direction

No class on $M_4(\mathbb F_2)$ remains open. For coordination, `wall_m3f4.py` and `wall_m3f4.txt` give an exact coefficient-orbit count for $M_3(\mathbb F_4)$:

| Class | Normalized nonzero orbits | Actual nonzero forms | Status here |
|---|---:|---:|---|
| $S\ne0$ | 102 | 3072 | full by $f(x,I,I)=Sx$ |
| $W\setminus\{0\}$ | 12 | 255 | $\mathfrak{sl}_3$ by Mesyan, since $4\ge3$ |
| $S=0$, $E=O\ne0$ | 31 | 768 | **not settled by m10** |

There are 4095 nonzero forms, 1365 normalized scalar classes, and 145 full symmetry orbits in total. The naive pair space is $|M_3(\mathbb F_4)|^2=(4^9)^2=2^{36}=68{,}719{,}476{,}736$ pairs per representative. The obstruction in the residual class is precisely the small characteristic-2 field: the elementary identity and Mesyan do not apply, and Vitas's characteristic restrictions exclude it. Tang's separate $\mathbb F_4$ argument in section 4.1 of `2611.00195v1` is recorded as **unverified by m10**.

## 9. Reproduction and exact outputs

From this member directory run:

```bash
bash reproduce.sh
```

It compiles both C++ programs, regenerates and byte-compares their outputs, runs all independent Python checkers, recomputes the classification and the $\mathbb F_4$ wall counts, and prints `M4F2_DEGREE3_REPRODUCTION_PASSED`. The recorded run is in `reproduce.log`. All arithmetic is integer/bit arithmetic over the stated finite fields; there is no floating point and no randomization.

Principal files:

- `classify_m4f2.py`, `classification_m4f2.txt`, `verification_classification.txt`;
- `rank_witnesses_m4f2.cpp`, `rank_witnesses_m4f2.txt`, `verify_m4f2.py`, `verification_m4f2.txt`;
- `double_commutator_cover_m4f2.cpp`, `double_commutator_cover_m4f2.txt`, `verify_double_cover.py`, `verification_double_cover.txt`;
- `verify_symbolic.py`, `verification_symbolic.txt`;
- `wall_m3f4.py`, `wall_m3f4.txt`;
- `reproduce.sh`, `reproduce.log`.
