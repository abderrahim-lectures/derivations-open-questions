# Zero-Jordan-product preservers on division quaternion algebras

## 0. Definitions

Let \(F\) be a field with \(\operatorname{char}F\ne2\). Let \(D_1,D_2\) be quaternion division algebras over \(F\), with their canonical conjugations \(x\mapsto\bar x\), reduced traces \(\operatorname{Tr}(x)=x+\bar x\), and reduced norms \(N(x)=x\bar x\in F\). Write
\[
  D_r=F\mathbf 1\oplus V_r,\qquad
  V_r=\{u\in D_r:\bar u=-u\}=\{u:\operatorname{Tr}(u)=0\}
  \quad(r=1,2).
\]
Then \(V_r\) is the 3-dimensional space of *pure quaternions*. For \(u,v\in V_r\), both \(u^2\) and \(uv+vu\) lie in \(F\mathbf 1\), and we put
\[
  q_r(u)=u^2\in F,\qquad
  b_r(u,v)=\frac{uv+vu}{2}\in F .
\]
Thus \(b_r\) is a nondegenerate symmetric bilinear form on \(V_r\), \(q_r(u)=b_r(u,u)\), and
\[
  uv+vu=2b_r(u,v)\mathbf 1 . \tag{1}
\]
Because \(D_r\) is a division algebra, \(N(x)\ne0\) for every \(x\ne0\). In particular, for \(0\ne u\in V_r\),
\[
  -q_r(u)=N(u)\ne0, \tag{2}
\]
so \(q_r\) is anisotropic.  Every quaternion algebra over \(F\) is the Clifford algebra of a 2-dimensional quadratic space (in particular, the Hamilton algebra over an ordered field is \(\mathrm{Cl}_{0,2}\)); the division cases below are the nonsplit Clifford-algebra cases. If \(D=(-1,-1)_K\) over an ordered field \(K\) (e.g. \(K=\mathbb Q\) or \(\mathbb R\)), then \(D=\mathbb H_K\) is the Hamilton quaternion algebra, \(q(u)=-\|u\|^2\), and \(b(u,v)=-\langle u,v\rangle\) for the usual positive-definite scalar product on \(V\).

For an associative ring or algebra, write
\[
  x\circ y=xy+yx.
\]
A map \(\alpha\colon A\to B\) is a *zero-Jordan-product preserver* (ZJP-preserver) if
\[
  x\circ y=0\quad\Longrightarrow\quad \alpha(x)\circ\alpha(y)=0
  \qquad(\forall x,y\in A). \tag{3}
\]

## 1. Zero-Jordan pairs in a quaternion division algebra

Let \(D\) be a quaternion division algebra over \(F\), with decomposition \(D=F\mathbf 1\oplus V\) and forms \(q,b\) as above. Write \(x=\alpha\mathbf 1+u\), \(y=\beta\mathbf 1+v\) with \(\alpha,\beta\in F\) and \(u,v\in V\). Using (1),
\[
  x\circ y
  =2\bigl(\alpha\beta+b(u,v)\bigr)\mathbf 1
   +2(\alpha v+\beta u). \tag{4}
\]

### Lemma 1 (zero-Jordan pairs)

For \(x=\alpha\mathbf 1+u\) and \(y=\beta\mathbf 1+v\) in \(D\),
\[
  x\circ y=0
\]
if and only if either

* \(x=0\) or \(y=0\); or
* \(x=u\) and \(y=v\) are nonzero pure quaternions and \(b(u,v)=0\).

In particular, \(D\) has no nonzero square-zero element, and for nonzero \(z,w\in D\),
\[
  z\circ w=0
  \quad\Longleftrightarrow\quad
  z,w\in V\setminus\{0\},\quad b(z,w)=0. \tag{5}
\]

**Proof.**  Assume \(x,y\ne0\). From (4),
\[
  \alpha v+\beta u=0,\qquad \alpha\beta+b(u,v)=0. \tag{6}
\]
If \(\alpha=0\), then \(\beta u=0\). Since \(x\ne0\) implies \(u\ne0\), we get \(\beta=0\), and then \(b(u,v)=0\). The case \(\beta=0\) is symmetric. If \(\alpha,\beta\ne0\), the first equation of (6) gives \(v=-(\beta/\alpha)u\), and substituting into the second gives
\[
  0=\alpha\beta+b\!\left(u,-\frac\beta\alpha u\right)
   =\alpha\beta-\frac\beta\alpha q(u)
   =\frac\beta\alpha\bigl(\alpha^2-q(u)\bigr).
\]
But \(N(x)=(\alpha\mathbf 1+u)(\alpha\mathbf 1-u)=\alpha^2-q(u)\), and \(N(x)\ne0\) because \(x\ne0\). Contradiction. Thus only the pure case is possible. The converse follows directly from (4).  Taking \(x=y\ne0\) shows \(2x^2=x\circ x\ne0\), so there are no nonzero square-zero elements.  ∎

## 2. Arbitrary maps

### Theorem 2 (classification of arbitrary ZJP-preservers)

Let \(\alpha\colon D_1\to D_2\) be an arbitrary function. Then \(\alpha\) is a ZJP-preserver if and only if

1. \(\alpha(0)=0\); and
2. for all \(u,v\in V_1\) with \(b_1(u,v)=0\),
   \[
     \alpha(u)\circ\alpha(v)=0. \tag{7}
   \]

Equivalently, for every pair of nonzero \(b_1\)-orthogonal pure \(u,v\in V_1\), either \(\alpha(u)=0\), or \(\alpha(v)=0\), or \(\alpha(u),\alpha(v)\) are nonzero pure in \(V_2\) and \(b_2(\alpha(u),\alpha(v))=0\). There is no further restriction on the restriction of \(\alpha\) to \(D_1\setminus V_1\).

**Proof.**  *Necessity.*  Applying (3) to \(x=y=0\) gives \(\alpha(0)\circ\alpha(0)=2\alpha(0)^2=0\). By Lemma 1 in \(D_2\), \(\alpha(0)=0\). Condition (7) is the remaining case of (3) supplied by Lemma 1.

*Sufficiency.*  If \(x\circ y=0\), Lemma 1 says that either \(x=0\), or \(y=0\), or \(x=u,y=v\in V_1\setminus\{0\}\) with \(b_1(u,v)=0\). The first two cases use \(\alpha(0)=0\), and the last is (7). A nonzero element of \(D_1\setminus V_1\) forms a zero-Jordan pair only with \(0\).  ∎

### Wild arbitrary maps

* **Pure-killed maps.**  Choose any function \(\beta\colon D_1\setminus V_1\to D_2\), and put
  \[
    \alpha(0)=0,\qquad \alpha(v)=0\ (v\in V_1),\qquad
    \alpha(x)=\beta(x)\ (x\notin V_1).
  \]
  Then \(\alpha\) is a ZJP-preserver.

* **Line-supported pure values.**  Let \(L\subset V_1\) be a one-dimensional \(F\)-line, and choose any function \(\gamma\colon L\setminus\{0\}\to D_2\) (possibly with non-pure values). Put \(\alpha(0)=0\), \(\alpha(u)=\gamma(u)\) for \(u\in L\setminus\{0\}\), and \(\alpha(u)=0\) for \(u\in V_1\setminus L\). Since \(q_1\) is anisotropic, no two nonzero vectors of \(L\) are \(b_1\)-orthogonal, and every vector orthogonal to a vector of \(L\) lies outside \(L\). Hence (7) holds; values outside \(V_1\) can again be arbitrary.

* **A surjective arbitrary preserver over \(\mathbb Q\).**  Let \(D_1,D_2\) be quaternion division algebras over \(\mathbb Q\) (for example \((-1,-1)_{\mathbb Q}\)). Both \(D_1\setminus V_1\) and \(D_2\) are countably infinite. Enumerate them as \(\{x_n\}\) and \(\{y_n\}\), respectively, and define
  \[
    \alpha(x_n)=y_n,\qquad \alpha(v)=0\quad(v\in V_1).
  \]
  Then \(\alpha\) is a surjective ZJP-preserver satisfying (7), whose restriction to \(V_1\) is zero. Thus even surjectivity alone does not force a standard form for arbitrary maps.

## 3. Linear maps and additive maps over \(\mathbb Q\)

### Theorem 3 (linear classification for maps between quaternion division algebras)

Let \(T\colon D_1\to D_2\) be \(F\)-linear. Then \(T\) is a ZJP-preserver if and only if there exist \(c\in D_2\) and an \(F\)-linear map \(p\colon V_1\to V_2\) such that
\[
  T(\alpha\mathbf 1+u)=\alpha c+p(u)
  \qquad(\alpha\in F,\ u\in V_1), \tag{8}
\]
where either \(p=0\), or there is a scalar \(\lambda\in F^\times\) such that
\[
  b_2(p(u),p(v))=\lambda\,b_1(u,v)
  \qquad(\forall u,v\in V_1). \tag{9}
\]
(A map satisfying (9) with \(\lambda=0\) is necessarily \(p=0\) by anisotropy; one may therefore simply require (9) for some \(\lambda\in F\), with \(0\) allowed.)

When \(F=\mathbb Q\), every additive map \(T\colon D_1\to D_2\) is automatically \(\mathbb Q\)-linear, so (8)–(9) classifies all additive ZJP-preservers between rational quaternion division algebras.

**Proof.**  Put \(c=T(\mathbf 1)\). For \(u\in V_1\), decompose
\[
  T(u)=\ell(u)\mathbf 1+p(u),
\]
with \(\ell\colon V_1\to F\) linear and \(p\colon V_1\to V_2\) linear. Since \(b_1\) is nondegenerate, there is \(n\in V_1\) such that
\[
  \ell(u)=b_1(n,u)\qquad(u\in V_1). \tag{10}
\]
If \(\ell\ne0\), then \(n\ne0\) and, by anisotropy (2), \(q_1(n)=b_1(n,n)\ne0\). Then
\[
  V_1=Fn\oplus H,\qquad H=n^\perp=\ker\ell,
\]
is an orthogonal decomposition, and \(H\) is a nondegenerate 2-dimensional quadratic space.

For \(u,v\in V_1\) with \(b_1(u,v)=0\), we have \(u\circ v=0\), hence \(T(u)\circ T(v)=0\). Applying (4) in \(D_2\) to \(T(u)=\ell(u)\mathbf 1+p(u)\) and \(T(v)=\ell(v)\mathbf 1+p(v)\) gives
\[
  \ell(u)\ell(v)+b_2(p(u),p(v))=0, \tag{11}
\]
\[
  \ell(u)p(v)+\ell(v)p(u)=0. \tag{12}
\]

We first show that \(p\) vanishes on \(H\). Let \(v\in H\). If \(v\ne0\), choose \(0\ne h\in H\cap v^\perp\) (a 1-dimensional space because \(H\) is nondegenerate of dimension \(2\)); if \(v=0\) the assertion is trivial. For any \(\gamma\in F^\times\), put \(u=\gamma n+h\). Then \(\ell(u)=\gamma q_1(n)\ne0\) and \(b_1(u,v)=0\). Equation (12) gives \(\ell(u)p(v)=0\), so \(p(v)=0\). Thus \(p|_H=0\).

Consequently \(p(\alpha n+h)=\alpha w\), where \(w:=p(n)\). Choose nonzero \(h\in H\) and \(k\in H\) with \(b_1(h,k)\ne0\) (possible since \(H\) is nondegenerate), and set
\[
  u=n+h,\qquad
  \gamma=-\frac{b_1(h,k)}{q_1(n)}\in F^\times,\qquad
  v=\gamma n+k.
\]
Then \(b_1(u,v)=\gamma q_1(n)+b_1(h,k)=0\), while
\[
  \ell(u)=q_1(n)\ne0,\qquad \ell(v)=\gamma q_1(n)\ne0.
\]
Also \(p(u)=w\) and \(p(v)=\gamma w\). Substituting into (12) yields
\[
  0=\ell(u)p(v)+\ell(v)p(u)
   =q_1(n)\gamma w+\gamma q_1(n)w
   =2\gamma q_1(n)w.
\]
Since \(2,\gamma,q_1(n)\ne0\), we get \(w=0\). Hence \(p=0\), and then (11) gives \(\ell(u)\ell(v)=0\) for the above orthogonal pair, a contradiction. Therefore \(\ell=0\).

Thus \(T|_{V_1}=p\colon V_1\to V_2\) and
\[
  b_2(p(u),p(v))=0\qquad\text{whenever }b_1(u,v)=0. \tag{13}
\]
Choose a \(b_1\)-orthogonal basis \(e_1,e_2,e_3\) of \(V_1\) (possible because \(\operatorname{char}F\ne2\)), and put
\[
  d_i=b_1(e_i,e_i)\ne0,\qquad w_i=p(e_i),\qquad A_i=b_2(w_i,w_i).
\]
From \(b_1(e_i,e_j)=0\) (\(i\ne j\)) and (13), we get \(b_2(w_i,w_j)=0\) for \(i\ne j\). For \(i\ne j\), set
\[
  x=e_i+\alpha e_j,\qquad y=-d_j\alpha e_i+d_i e_j
  \qquad(\alpha\in F^\times).
\]
Then \(b_1(x,y)=-d_i d_j\alpha+d_i d_j\alpha=0\). Therefore \(b_2(p(x),p(y))=0\). Since \(w_i\perp w_j\),
\[
  0=b_2(w_i+\alpha w_j,-d_j\alpha w_i+d_i w_j)
   =\alpha(d_i A_j-d_j A_i).
\]
As \(\alpha\ne0\),
\[
  d_i A_j=d_j A_i\qquad(i\ne j). \tag{14}
\]
Hence \(A_i/d_i\) is a common scalar \(\lambda\in F\). If \(\lambda=0\), then \(A_i=0\) for all \(i\), i.e. \(q_2(w_i)=0\); anisotropy (2) in \(D_2\) gives \(w_i=0\) for all \(i\), so \(p=0\). If \(\lambda\ne0\), then the \(w_i\) are nonzero and pairwise \(b_2\)-orthogonal, hence form a basis of \(V_2\), and for \(u=\sum x_i e_i\), \(v=\sum y_i e_i\),
\[
  b_2(p(u),p(v))
   =\sum_{i=1}^3 x_i y_i A_i
   =\lambda\sum_{i=1}^3 x_i y_i d_i
   =\lambda\,b_1(u,v).
\]
Thus (9) holds.

Conversely, if (8) and (9) hold, then for a source zero-Jordan pair we only need consider nonzero pure \(u,v\) with \(b_1(u,v)=0\) (Lemma 1). Their images are \(p(u),p(v)\in V_2\) and
\[
  b_2(p(u),p(v))=\lambda b_1(u,v)=0,
\]
so \(T(u)\circ T(v)=0\) by (4).  ∎

### Additive maps over \(\mathbb Q\)

If \(F=\mathbb Q\), every additive map \(T\colon D_1\to D_2\) is \(\mathbb Q\)-linear: for \(n\in\mathbb N\),
\[
  nT(x/n)=T(x)\implies T(x/n)=T(x)/n,
\]
and hence \(T(mx/n)=(m/n)T(x)\). Therefore Theorem 3 applies verbatim to arbitrary additive ZJP-preservers between rational quaternion division algebras.

### Surjectivity criterion

Under (8)–(9), if \(p\ne0\) then (14) with \(\lambda\ne0\) shows that the \(w_i=p(e_i)\) form a basis of \(V_2\), so \(p(V_1)=V_2\). Hence
\[
  \operatorname{im}T=Fc+p(V_1).
\]
Consequently,
\[
  T\text{ is surjective}
  \quad\Longleftrightarrow\quad
  p\ne0\quad\text{and}\quad c\notin V_2. \tag{15}
\]
Indeed, if \(p\ne0\) and \(c\notin V_2\), then \(D_2=V_2\oplus Fc\); if \(c\in V_2\), the image lies in \(V_2\); and if \(p=0\), the image has dimension at most \(1\).

## 4. Surjective additive counterexample to the scalar–Jordan form

Let \(D\) be any quaternion division algebra over a field \(F\) of characteristic \(\ne2\); for concreteness take \(D=(-1,-1)_{\mathbb Q}\) and \(i^2=j^2=k^2=-1\). Choose
\[
  c=\mathbf 1+i,\qquad p=\mathrm{id}_V .
\]
Then \(p\) satisfies (9) with \(\lambda=1\), and
\[
  T_0(t\mathbf 1+x i+y j+z k)
    =t\mathbf 1+(t+x)i+y j+z k \tag{16}
\]
is an additive \(F\)-linear ZJP-preserver by Theorem 3 (with \(D_1=D_2=D\)). Its matrix in the basis \((\mathbf 1,i,j,k)\) is
\[
  \begin{pmatrix}
    1&0&0&0\\
    1&1&0&0\\
    0&0&1&0\\
    0&0&0&1
  \end{pmatrix},
\]
which has determinant \(1\); indeed
\[
  T_0^{-1}(A\mathbf 1+B i+C j+D k)
    =A\mathbf 1+(B-A)i+C j+D k.
\]
Thus \(T_0\) is even bijective, and by (15) it is surjective.

We now show that \(T_0\) is not of the form \(\lambda\sigma\), where \(\lambda\) is central and \(\sigma\colon D\to D\) is an additive Jordan homomorphism. Suppose \(T_0=\lambda\sigma\). Since \(T_0\ne0\), we have \(\lambda\ne0\) and \(\sigma\ne0\). Since \(\sigma\) is a Jordan homomorphism,
\[
  \sigma(\mathbf 1)\circ\sigma(\mathbf 1)
    =\sigma(\mathbf 1\circ\mathbf 1)
    =\sigma(2\mathbf 1)=2\sigma(\mathbf 1),
\]
so \(\sigma(\mathbf 1)^2=\sigma(\mathbf 1)\). A division ring has only the idempotents \(0,\mathbf 1\). If \(\sigma(\mathbf 1)=0\), then for every \(x\),
\[
  0=\sigma(\mathbf 1)\circ\sigma(x)=\sigma(\mathbf 1\circ x)
   =\sigma(2x)=2\sigma(x),
\]
so \(\sigma=0\), contradiction. Hence \(\sigma(\mathbf 1)=\mathbf 1\). The center of \(D\) is \(F\mathbf 1\), so \(\lambda\in F\mathbf 1\). Then
\[
  T_0(\mathbf 1)=\lambda\sigma(\mathbf 1)=\lambda\mathbf 1
\]
would be a scalar quaternion, contradicting
\[
  T_0(\mathbf 1)=\mathbf 1+i\notin F\mathbf 1.
\]
Therefore \(T_0\) is a bijective additive ZJP-preserver not of scalar–Jordan form. In particular, the known matrix theorem cannot be naively extended from \(M_n(F)\), \(n\ge4\), to all finite-dimensional central simple algebras: quaternion division algebras of degree \(2\), even over \(\mathbb Q\) with \(1/2\) present, already admit such additive bijective nonstandard preservers.

## 5. Hamilton quaternion specialization and scope

For \(D=(-1,-1)_K\) over an ordered field \(K\) (notably \(K=\mathbb Q,\mathbb R\)), \(b(u,v)=-\langle u,v\rangle\) for the standard positive-definite dot product. Theorem 3 then says that every \(K\)-linear ZJP-preserver between Hamilton quaternion algebras has the form
\[
  T(t\mathbf 1+u)=t c+\mu\,O(u),
\]
where \(c\in D_2\), \(\mu\in K\), and \(O\colon V_1\to V_2\) is a \(K\)-linear orthogonal map (up to the usual isometry of the positive-definite 3-spaces); more generally, the similarity form (9) is the coordinate-free statement.

The following remain outside the theorem above:

* additive maps \(D_1\to D_2\) over a field \(F\ne\mathbb Q\) that are additive but not \(F\)-linear (e.g. \(\mathbb Z\)-linear maps \(\mathbb H_{\mathbb R}\to\mathbb H_{\mathbb R}\) not \(\mathbb R\)-linear);
* split quaternion algebras (isomorphic to \(M_2(F)\)), which belong to the matrix-algebra directions;
* general codomains \(D_1\to B\) where \(B\) is not a division quaternion algebra, except for the arbitrary-target constraints supplied by Lemma 1 and Theorem 2.

## 6. Exact verification script

`verify_quaternion.py` uses exact integer/Fraction arithmetic.  On the 625-point grid \(\{-2,-1,0,1,2\}^4\subset\mathbb H_{\mathbb Q}\), it exhaustively checks:

* \(390\,625\) pairs for the zero-Jordan pair characterization of Lemma 1;
* \(3\,313\) source zero-Jordan pairs for \(T_0\);
* \(3\,313\) source zero-Jordan pairs each for a pure-killed nonlinear map, a line-supported pure map, and a scaled orthogonal additive example;
* exact invertibility identities for \(T_0\).

All checks pass.  The finite grid is only a corroborating sanity check; the proofs cover the infinite algebras.
