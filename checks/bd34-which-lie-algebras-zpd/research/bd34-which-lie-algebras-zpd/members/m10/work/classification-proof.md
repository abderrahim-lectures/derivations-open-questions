# Two-dimensional modules over the nonabelian two-dimensional Lie algebra

## Main result

Let $F$ be an arbitrary field, and let

$$H=Fh\oplus Fe,\qquad [h,e]=e.$$

Let $V$ be a two-dimensional $H$-module, and put $B=\rho(h)$ and $E=\rho(e)$. Thus $B,E\in\operatorname{End}_F(V)$ and

$$BE-EB=E.$$

Write

$$M_V=\ker(H\otimes V\longrightarrow V,\quad x\otimes v\longmapsto xv),$$

$$K_V=\{x\otimes v:x\in H,\ v\in V,\ xv=0\}.$$

Recall that $V$ is **zero action determined** (zad) precisely when $\operatorname{span}K_V=M_V$. This is Lemma 2.6 of [Brešar–Guo–Liu–Lü–Zhao, *Zero product determined Lie algebras*](https://arxiv.org/abs/1610.07178).

### Theorem 1 (complete classification in dimension two)

Exactly one of the following cases occurs.

1. **Zero $E$.** If $E=0$, then $V$ is zad for every $B$.
2. **Nonzero nilpotent $E$.** If $E\ne0$ and $E^2=0$, there are a scalar $a\in F$ and a basis $v_1,v_2$ of $V$ such that
   $$Bv_1=av_1,\qquad Bv_2=(a-1)v_2,\qquad Ev_1=0,\qquad Ev_2=v_1.$$
   In this normal form, $V$ is zad if and only if $a\in\{0,1\}$.
3. **Invertible $E$ in characteristic two.** This case occurs only when $\operatorname{char}F=2$. After a basis change and a replacement of $h$ by $h-\lambda e$ for some $\lambda\in F$, there are $a\in F$ and $\delta\in F^\times$ such that
   $$B=\begin{pmatrix}a&0\\0&a+1\end{pmatrix},\qquad
   E=\begin{pmatrix}0&\delta\\1&0\end{pmatrix}.$$
   Every such module is non-zad.

In characteristic different from two, every nonzero $E$ satisfies $E^2=0$, so only Cases 1 and 2 occur. In characteristic two, Cases 2 and 3 cover all nonzero $E$.

### Theorem 2 (the four-dimensional split extensions)

For $G=H\ltimes V$, with $V$ regarded as an abelian ideal, one has

$$G\text{ is zpd}\quad\Longleftrightarrow\quad V\text{ is zad}.$$

Consequently, the zpd status of every such four-dimensional $G$ is given exactly by Theorem 1. Explicit spanning certificates in the zad cases and alternating-form certificates in all non-zad cases are given below.

## 1. Preliminaries and the transfer of witnesses

Identify $H\otimes V$ with $V\oplus V$ by

$$h\otimes v\longmapsto(v,0),\qquad e\otimes v\longmapsto(0,v).$$

The action map is then

$$T(u,w)=Bu+Ew,$$

and $M_V=\ker T$. A decomposable tensor $(ah+be)\otimes v$ has coordinates $(av,bv)$, and it lies in $K_V$ exactly when $aBv+bEv=0$. For the Lie algebra $G$, write $M'_G=\ker(\Lambda^2G\to G,\ x\wedge y\mapsto[x,y])$, and let $h^*,e^*,v_1^*,v_2^*$ denote the dual basis.

Any two commuting elements of $H$ are linearly dependent, since

$$[ah+be,ch+de]=(ad-bc)e.$$

Also $H$ is zpd by Proposition 3.1 of the same paper (all Lie algebras of dimension at most three over any field are zpd). Hence Lemma 2.12 of that paper applies over every field and proves Theorem 2. For completeness, here is the witness-transfer calculation used below.

### Lemma 3 (alternating witness transfer)

Let $f:H\times V\to F$ be bilinear and suppose that $xv=0$ implies $f(x,v)=0$. On $G=H\ltimes V$, define

$$\phi(x+u,y+v)=f(x,v)-f(y,u)\qquad(x,y\in H,\ u,v\in V).$$

Then $\phi$ is alternating and vanishes on every commuting pair of $G$. If there is no linear functional $\tau$ on $V$ such that $f(x,v)=\tau(xv)$ for all $x,v$, then $\phi$ is not a coboundary.

**Proof.** Alternation is immediate from the formula. Suppose $x+u$ and $y+v$ commute. Comparing the $H$- and $V$-components of their bracket gives

$$[x,y]=0,\qquad xv=yu.$$

If $x=0$, then $yu=xv=0$, so $f(y,u)=0$ and $\phi(x+u,y+v)=0$. If $x\ne0$, the commuting hypothesis in $H$ gives $y=\lambda x$ for some $\lambda\in F$. Then

$$x(v-\lambda u)=xv-\lambda xu=xv-yu=0,$$

and hence

$$\phi(x+u,y+v)=f(x,v)-f(\lambda x,u)=f(x,v-\lambda u)=0.$$

Finally, if $\phi(x+u,y+v)=\Phi([x+u,y+v])$ for a linear $\Phi$, then taking the first summand in $H$ and the second in $V$ gives $f(x,v)=\phi(x,v)=\Phi(xv)$. Thus $\tau=\Phi|_{HV}$ would factor $f$ through the action. $\square$

In the applications, $f$ is the bilinear form associated to a linear functional $\xi$ on $H\otimes V$ such that $\xi(K_V)=0$ but $\xi(M_V)\ne0$. Such a $f$ cannot factor through the action, because every element of $M_V$ is a relation $\sum_i x_i\otimes v_i$ with $\sum_i x_iv_i=0$.

## 2. The normal-form dichotomy

Taking traces in $BE-EB=E$ gives $\operatorname{tr}E=0$. By Cayley–Hamilton in dimension two, $E^2$ is a scalar multiple of $I$. On the other hand,

$$[B,E^2]=[B,E]E+E[B,E]=E^2+E^2=2E^2.$$

The left side is zero because $E^2$ is scalar. Therefore $2E^2=0$. If $\operatorname{char}F\ne2$, this proves $E^2=0$. If $\operatorname{char}F=2$, Cayley–Hamilton gives $E^2=\delta I$; either $\delta=0$, hence $E^2=0$, or $\delta\ne0$, hence $E$ is invertible.

### 2.1. Nonzero nilpotent $E$

Assume $E\ne0$ and $E^2=0$. Then $\ker E=\operatorname{im}E$ is one-dimensional. Choose $v_1$ spanning this line and $v_2$ with $Ev_2=v_1$. From $BE-EB=E$ and $Ev_1=0$, we get $EBv_1=0$, so $Bv_1=av_1$ for some $a\in F$. Furthermore,

$$E\bigl(Bv_2-(a-1)v_2\bigr)=Bv_1-v_1-(a-1)v_1=0.$$

Thus $Bv_2-(a-1)v_2=\beta v_1$ for some $\beta$. Replacing $v_2$ by $v_2-\beta v_1$ preserves $Ev_2=v_1$ and gives $Bv_2=(a-1)v_2$. This proves the normal form in Case 2.

### 2.2. Invertible $E$ in characteristic two

Assume $\operatorname{char}F=2$ and $E^2=\delta I$ with $\delta\ne0$. The matrix $E$ cannot be scalar, since then $[B,E]=0\ne E$. Hence its minimal polynomial has degree two. For a suitable $v$, the vectors $v,Ev$ form a basis and put $E$ in the form

$$E=\begin{pmatrix}0&\delta\\1&0\end{pmatrix}.$$

Writing $B=\begin{pmatrix}a&b\\c&d\end{pmatrix}$, the equation $BE-EB=E$ is equivalent to

$$b=\delta c,\qquad d=a+1.$$

Therefore

$$B=aI+cE+D,\qquad D=\begin{pmatrix}0&0\\0&1\end{pmatrix}.$$

Replacing $h$ by $h-ce$ preserves $[h,e]=e$ and replaces $B$ by $B-cE=aI+D$. This is only a change of basis of the acting algebra: the action map and its decomposable zero-action tensors are permuted accordingly, so zad status is unchanged. This proves Case 3.

## 3. Proof of the classification

### 3.1. Case $E=0$: always zad

Here $T(u,w)=Bu$, so

$$M_V=\{(u,w):Bu=0\}.$$

For every $v\in\ker B$, $h\otimes v\in K_V$, and for every $w\in V$, $e\otimes w\in K_V$. These tensors span $M_V$. Hence $V$ is zad.

### 3.2. Nonzero nilpotent $E$: the exact criterion

Use the normal form from Section 2.1 and coordinates $(p,q,r,s)$ on $H\otimes V$ corresponding to

$$h\otimes v_1,\quad h\otimes v_2,\quad e\otimes v_1,\quad e\otimes v_2.$$

The action map is

$$T(p,q,r,s)=(ap+s)v_1+(a-1)q\,v_2.$$

Also

$$\alpha B+\beta E=
\begin{pmatrix}\alpha a&\beta\\0&\alpha(a-1)\end{pmatrix}.$$

#### If $a\notin\{0,1\}$

The two linear forms $ap+s$ and $(a-1)q$ are independent, so $\dim M_V=2$. Explicitly,

$$M_V=\operatorname{span}\{h\otimes v_1-a\,e\otimes v_2,\ e\otimes v_1\}.$$

If $\alpha\ne0$, the matrix $\alpha B+\beta E$ is invertible. If $\alpha=0$, its nonzero kernel vectors occur only for the action of $e$, with kernel $Fv_1$. Consequently,

$$\operatorname{span}K_V=F(e\otimes v_1),$$

which has dimension one. Thus $V$ is not zad.

**Alternating certificate.** Let $\xi(h\otimes v_1)=1$ and let $\xi$ vanish on the other three coordinate tensors. Then $\xi(K_V)=0$, while $\xi(h\otimes v_1-a e\otimes v_2)=1$. The associated $f$ has $f(h,v_1)=1$ and all other basis values zero. Lemma 3 gives the alternating form $\phi$ on $G$ with

$$\phi(h,v_1)=1,$$

and all other values on independent basis pairs equal to zero. It vanishes on all commuting pairs. Moreover,

$$\omega=h\wedge v_1-a\,e\wedge v_2\in M'_G,$$

because its bracket is $av_1-av_1=0$, and $\phi(\omega)=1$. Thus $\phi$ is an explicit non-zpd certificate.

#### If $a=0$

Now $T(p,q,r,s)=s v_1-q v_2$, so

$$M_V=\operatorname{span}\{h\otimes v_1,e\otimes v_1\}.$$

Both generators belong to $K_V$, because $hv_1=0$ and $ev_1=0$. Hence $V$ is zad.

#### If $a=1$

Now $T(p,q,r,s)=(p+s)v_1$, so $M_V$ is the three-dimensional hyperplane $p+s=0$. It is spanned by

$$e\otimes v_1,\qquad h\otimes v_2,\qquad (h+e)\otimes(v_1-v_2).$$

All three are in $K_V$: respectively $ev_1=0$, $hv_2=0$, and

$$(h+e)(v_1-v_2)=v_1-v_1=0.$$

They are linearly independent, so they span $M_V$. Hence $V$ is zad. This completes Case 2.

### 3.3. Invertible $E$ in characteristic two: always non-zad

Use the normal form from Section 2.2. Since $E$ is invertible, $T$ is surjective and therefore $\dim M_V=4-2=2$. In coordinates,

$$T(p,q,r,s)=(ap+\delta s)v_1+((a+1)q+r)v_2,$$

and a convenient basis of $M_V$ is

$$m_1=\delta h\otimes v_1+a\,e\otimes v_2,\qquad
m_2=h\otimes v_2+(a+1)e\otimes v_1.$$

For $x=\alpha h+\beta e$,

$$\alpha B+\beta E=
\begin{pmatrix}\alpha a&\beta\delta\\\beta&\alpha(a+1)\end{pmatrix}.$$

If $\alpha=0$, this is either zero or invertible, so it contributes no nonzero decomposable zero-action tensor. If $\alpha\ne0$, normalize the decomposable tensor so that $\alpha=1$ and put $t=\beta/\alpha$. Singularity is equivalent to

$$\delta t^2=a(a+1).$$

In characteristic two, $t\mapsto t^2$ is injective: $t^2=s^2$ implies $(t+s)^2=0$. Hence at most one $t$ occurs. For each fixed $t$, the singular matrix is nonzero and has a one-dimensional kernel, so it contributes at most one line to $\operatorname{span}K_V$. Therefore

$$\dim\operatorname{span}K_V\le1<2=\dim M_V,$$

and $V$ is not zad.

**Alternating certificates.** The following construction covers every $a$ and $\delta$.

* If $a\ne0$, choose $t$ with $\delta t^2=a(a+1)$ if such a $t$ exists; otherwise set $t=0$ (in that case $K_V=0$). Define $f$ by
  $$f(h,v_1)=a,\qquad f(h,v_2)=t\delta,\qquad f(e,v_1)=f(e,v_2)=0.$$
  If a singular normalized action exists, its kernel is spanned by $t\delta v_1+av_2$, and the only zero-action decomposable line is
  $$(h+te)\otimes(t\delta v_1+av_2).$$
  The value of $f$ on this line is $at\delta+at\delta=0$. Thus $f$ vanishes on $K_V$. On the other hand, its associated functional satisfies $\xi(m_1)=a\delta\ne0$. Lemma 3 gives
  $$\phi=h^*\wedge(a v_1^*+t\delta v_2^*),$$
  which vanishes on all commuting pairs. The wedge
  $$\omega=\delta h\wedge v_1+a\,e\wedge v_2$$
  lies in $M'_G$, since its bracket is $\delta av_1+a\delta v_1=0$ in characteristic two, and $\phi(\omega)=a\delta\ne0$.
* If $a=0$, the only zero-action decomposable line is $F(h\otimes v_1)$. Define $f(h,v_2)=1$ with all other basis values zero. It vanishes on $K_V$, while $\xi(m_2)=1$. Lemma 3 gives $\phi=h^*\wedge v_2^*$, vanishing on all commuting pairs. The wedge
  $$\omega=h\wedge v_2+e\wedge v_1$$
  lies in $M'_G$ and satisfies $\phi(\omega)=1$.

This completes Theorem 1. Theorem 2 follows from Lemma 2.12 as explained in Section 1.

## 4. Consequences and exact examples

### 4.1. The aging algebra $\operatorname{age}(1)$

Over any field of characteristic different from two, consider the four-dimensional algebra with basis $H,E,u,v$ and nonzero brackets

$$[H,E]=2E,\qquad [H,u]=u,\qquad [H,v]=-v,\qquad [E,v]=u.$$

Thus $[E,u]=0$ and $u,v$ span an abelian ideal. Putting $h=H/2$, $e=E$, $v_1=u$, $v_2=v$ gives the nilpotent normal form with $a=1/2$. Since $a\notin\{0,1\}$, the algebra is non-zpd.

In the original basis, an explicit certificate is

$$\phi(H,u)=1,$$

with all other independent basis values zero, and

$$\omega=H\wedge u-E\wedge v\in M'_L,\qquad \phi(\omega)=1.$$

The vanishing of $\phi$ on commuting pairs follows by rescaling the certificate in Section 3.2. In particular, this recovers the complex non-zpd statement for $\operatorname{age}(1)$ and extends the same formal algebra to every characteristic different from two.

### 4.2. A characteristic-two example over $\mathbf F_2$

Take $a=0$, $\delta=1$ in Case 3. The nonzero brackets in the basis $h,e,v_1,v_2$ are

$$[h,e]=e,\qquad [h,v_2]=v_2,\qquad [e,v_1]=v_2,\qquad [e,v_2]=v_1,$$

with $[h,v_1]=[v_1,v_2]=0$. The representation identity $[B,E]=E$ holds in characteristic two. The algebra is non-zpd, with certificate

$$\phi=h^*\wedge v_2^*,\qquad
\omega=h\wedge v_2+e\wedge v_1\in M'_L,\qquad \phi(\omega)=1.$$

The reproduction script exhaustively verifies $\phi(x,y)=0$ for all 64 commuting ordered pairs $(x,y)$ over $\mathbf F_2$.

### 4.3. Exact census of action-matrix pairs

The script `work/zad_classification.py` enumerates **ordered matrix pairs**, not isomorphism classes. It uses only integer arithmetic modulo the prime and deterministic exact row reduction. The results are:

| Field | Case | Parameter | Number of pairs | zad? |
|---|---|---:|---:|---|
| $\mathbf F_2$ | $E=0$ | — | 16 | yes |
| $\mathbf F_2$ | nonzero nilpotent $E$ | $a=0$ | 6 | yes |
| $\mathbf F_2$ | nonzero nilpotent $E$ | $a=1$ | 6 | yes |
| $\mathbf F_2$ | invertible $E$ | $\delta=1$ | 12 | no |
| $\mathbf F_3$ | $E=0$ | — | 81 | yes |
| $\mathbf F_3$ | nonzero nilpotent $E$ | $a=0$ | 24 | yes |
| $\mathbf F_3$ | nonzero nilpotent $E$ | $a=1$ | 24 | yes |
| $\mathbf F_3$ | nonzero nilpotent $E$ | $a=2$ | 24 | no |

There are 40 representation matrix pairs over $\mathbf F_2$ and 153 over $\mathbf F_3$. For every pair, the script independently computes $\dim M_V$ and $\dim\operatorname{span}K_V$ and checks the predicted answer. It also checks the $a=2$ certificate over $\mathbf F_3$ on all 513 commuting ordered pairs; here

$$B=\operatorname{diag}(2,1),\qquad E=\begin{pmatrix}0&1\\0&0\end{pmatrix},\qquad
\phi=h^*\wedge v_1^*,$$

$$\omega=h\wedge v_1-2e\wedge v_2\in M'_L,\qquad \phi(\omega)=1.$$

Run from this member directory:

```bash
python3 work/zad_classification.py
python3 checks/recompute.py
python3 checks/f4_certificate.py
```

The first output is recorded in `work/zad_classification.out` and ends with `ALL EXACT CHECKS PASSED`.

A second implementation, `checks/recompute.py`, avoids row reduction entirely: it constructs $M_V$ as a finite set and computes $\operatorname{span}K_V$ by exact closure under scalar multiplication and addition. It passed all 40 pairs over $\mathbf F_2$ and all 153 over $\mathbf F_3$, reproduced every count above, and checked both the normalized and original-coordinate $\operatorname{age}(1)$ certificates over $\mathbf F_3$. Its output is in `checks/recompute.out`.

The general characteristic-2 certificate was also exercised with both $a$ and $t$ nonzero over $\mathbf F_4=\mathbf F_2[\omega]/(\omega^2+\omega+1)$. Taking $a=\omega$ and $\delta=t=1$, `checks/f4_certificate.py` verified the representation and determinant identities, vanishing of the module functional on all 40 zero-action ordered pairs, and vanishing of $\phi$ on all 2176 commuting ordered pairs; its $M'_G$ witness has nonzero value $\omega$. Output is in `checks/f4_certificate.out`.

## 5. Scope and remaining wall

This is a complete arbitrary-field classification for two-dimensional modules over the particular acting algebra $H=Fh+Fe$, $[h,e]=e$, and hence for the corresponding four-dimensional split extensions. It does not classify higher-dimensional modules, non-split extensions, or split extensions by other acting algebras. The exact additional phenomenon in characteristic two is the invertible-$E$ normal form; an argument that assumes nilpotence of $E$ in every characteristic would miss it.

## Sources

- [M. Brešar, X. Guo, G. Liu, R. Lü, K. Zhao, *Zero product determined Lie algebras*](https://arxiv.org/abs/1610.07178), arXiv:1610.07178; published in *European Journal of Mathematics* 5 (2019), 424–453, [DOI](https://doi.org/10.1007/s40879-018-0225-1), Zbl 1473.17017. Used: Lemma 2.6 (zad criterion), Lemma 2.12 (split-extension equivalence), Proposition 3.1 (dimension at most three).
- [M. Brešar, *Zero Product Determined Algebras*](https://doi.org/10.1007/978-3-030-80242-4), Section 3.1, especially p. 34, for the general problem and its open status.
- zbMATH Open record [Zbl 1473.17017](https://zbmath.org/7073691), checked through the API on 2027-01-01; the general search for `"zero product determined" and Lie` returned 26 records. No novelty claim is based on that search.
