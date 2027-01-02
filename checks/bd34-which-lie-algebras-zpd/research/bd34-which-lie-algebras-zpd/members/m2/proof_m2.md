# BD-34 (member m2): Upper triangular suffix matrix Lie algebras are zpd, and a characteristic-3 Borel failure

All fields are arbitrary unless a characteristic is explicitly imposed.  The letter
$F$ denotes the ground field.  Let $E_{ij}\in M_n(F)$ be the matrix unit with 1 in
row $i$, column $j$, and let $[A,B]=AB-BA$.

## 1. Main theorem: suffix upper triangular matrix algebras

Let $n\ge 1$ and let
$$
i\le q_i\le n+1\qquad (1\le i\le n)
$$
be arbitrary integers (no monotonicity is required).  Put
$$
L(q)=\operatorname{span}_F\{\,E_{ij}\;:\;1\le i\le n,\ q_i\le j\le n\,\}.
\tag{1}
$$
Because $q_i\ge i$, every basis element has $i\le j$, so $L(q)\subseteq\mathfrak t_n(F)$.
It is a Lie subalgebra: if $E_{ij},E_{k\ell}\in L(q)$, then
$[E_{ij},E_{k\ell}]=\delta_{jk}E_{i\ell}-\delta_{\ell i}E_{k j}$.
In the first case $\ell\ge j\ge q_i$, so $E_{i\ell}\in L(q)$; in the second case
$j\ge \ell=i\ge q_k$, so $E_{kj}\in L(q)$.

**Theorem 1.** For every field $F$, every $n\ge 1$, and every choice of integers
$i\le q_i\le n+1$, the Lie algebra $L(q)$ is zero product determined.

In particular, taking $q_i=i$ gives the full upper triangular Lie algebra
$\mathfrak t_n(F)$, and taking $q_i=i+1$ ($i<n$), $q_n=n+1$ gives the strictly
upper triangular Lie algebra $\mathfrak n_n(F)$.

### Proof of Theorem 1

Let $f:L(q)\times L(q)\to F$ be bilinear and suppose
$$
[x,y]=0\quad\Longrightarrow\quad f(x,y)=0\qquad(x,y\in L(q)).
\tag{2}
$$
We must produce a linear functional $\lambda$ on $[L(q),L(q)]$ such that
$f(x,y)=\lambda([x,y])$ for all $x,y$.

First, (2) with $y=x$ gives $f(x,x)=0$.  Applying (2) to $x+y$ therefore gives
$$
f(x,y)+f(y,x)=0\qquad(x,y\in L(q)).
\tag{3}
$$
This identity is valid in every characteristic (in characteristic 2 it says
$f(x,y)=f(y,x)$).

For distinct $i<j<k$ put
$$
c_{i,j,k}:=f(E_{ij},E_{jk})
$$
whenever $E_{ij},E_{jk}\in L(q)$; closure then gives $E_{ik}\in L(q)$.
When the diagonal unit $D_i:=E_{ii}$ belongs to $L(q)$ (equivalently $q_i=i$)
and $E_{jk}\in L(q)$, write
$$
a_{i,jk}:=f(D_i,E_{jk}).
\tag{4}
$$
If $D_i,E_{jk}\in L(q)$ and $i\notin\{j,k\}$, then $[D_i,E_{jk}]=0$, so (2)
gives $a_{i,jk}=0$ in that situation.

We record four consequences of (2).

**(A) Independence of the intermediate index.** Suppose
$i<j<k$, $i<\ell<k$, and $E_{ij},E_{i\ell},E_{jk},E_{\ell k}\in L(q)$.
Take
$$
x=E_{ij}+E_{i\ell},\qquad y=E_{jk}-E_{\ell k}.
$$
Then
$$
[x,y]=[E_{ij},E_{jk}]-[E_{i\ell},E_{\ell k}]=E_{ik}-E_{ik}=0.
$$
The cross terms $[E_{ij},E_{\ell k}]$ and $[E_{i\ell},E_{jk}]$ vanish because
$j\ne\ell$.  Hence $0=f(x,y)=c_{i,j,k}-c_{i,\ell,k}$, i.e.
$$
c_{i,j,k}=c_{i,\ell,k}.
\tag{5}
$$
Thus for fixed endpoint indices $i<k$, $c_{i,j,k}$ is independent of the
available intermediate index $j$.

**(B) The two endpoint diagonal actions.** Suppose $D_j,D_k,E_{jk}\in L(q)$.
Since
$$
[D_j+D_k,E_{jk}]=E_{jk}-E_{jk}=0,
$$
equation (2) yields
$$
a_{j,jk}+a_{k,jk}=0.
\tag{6}
$$

**(C) A diagonal at the left endpoint.** Suppose $D_j,E_{jr},E_{rk}\in L(q)$
with $j<r<k$ (so also $E_{jk}\in L(q)$).  Put
$$
x=D_j+E_{jr},\qquad y=E_{rk}-E_{jk}.
$$
Using $[D_j,E_{rk}]=[E_{jr},E_{jk}]=0$, we obtain
$$
[x,y]=-[D_j,E_{jk}]+[E_{jr},E_{rk}]=-E_{jk}+E_{jk}=0.
$$
Consequently
$$
0=f(x,y)=-a_{j,jk}+c_{j,r,k},
\qquad\text{so}\qquad
a_{j,jk}=c_{j,r,k}.
\tag{7}
$$

**(D) A diagonal at the right endpoint.** Suppose $D_k,E_{jr},E_{rk}\in L(q)$
with $j<r<k$.  Put
$$
x=D_k+E_{rk},\qquad y=E_{jr}-E_{jk}.
$$
Since $[D_k,E_{jr}]=[E_{rk},E_{jk}]=0$ and
$[D_k,E_{rk}]=-E_{rk}$, $[D_k,E_{jk}]=-E_{jk}$,
$[E_{rk},E_{jr}]=-E_{jk}$, we get
$$
[x,y]=E_{jk}-E_{jk}=0.
$$
Therefore
$$
0=f(x,y)=-a_{k,jk}-c_{j,r,k},
\qquad\text{so}\qquad
a_{k,jk}=-c_{j,r,k}.
\tag{8}
$$

Now let $E_{ik}$ ($i<k$) be a basis element of $[L(q),L(q)]$.  Every bracket of
two basis elements that can produce $E_{ik}$ is one of:
$[D_i,E_{ik}]$, $-[D_k,E_{ik}]$, or $[E_{ir},E_{rk}]$ with $i<r<k$.
(The formula $[E_{ab},E_{cd}]=\delta_{bc}E_{ad}-\delta_{da}E_{cb}$ shows
this.)  Define a scalar $\mu_{ik}$ as follows.

* If there exists $r$ with $i<r<k$ and $E_{ir},E_{rk}\in L(q)$, set
  $\mu_{ik}:=c_{i,r,k}$.  This is well defined by (A).
* Otherwise, if $D_i\in L(q)$, set $\mu_{ik}:=a_{i,ik}$.
* Otherwise $D_k$ must belong to $L(q)$; set $\mu_{ik}:=-a_{k,ik}$.

These definitions are compatible with every available expression for
$E_{ik}$ in $[L(q),L(q)]$:
* if a path through $r$ exists and $D_i\in L(q)$, (7) gives
  $a_{i,ik}=c_{i,r,k}=\mu_{ik}$;
* if a path exists and $D_k\in L(q)$, (8) gives
  $a_{k,ik}=-c_{i,r,k}=-\mu_{ik}$;
* if no path exists and both $D_i,D_k\in L(q)$, (6) gives
  $a_{i,ik}=-a_{k,ik}$, so either branch gives the same value;
* if no path exists and only one of $D_i,D_k$ is present, the statement is
  immediate.

Thus we obtain a linear functional $\lambda$ on the derived algebra
$[L(q),L(q)]$ by setting $\lambda(E_{ik})=\mu_{ik}$ on this basis and extending
linearly.

It remains to check $f(x,y)=\lambda([x,y])$ on pairs of basis elements.  For two
diagonal units, both sides are zero.  For a diagonal unit $D_d$ and
$E_{jk}$:
* if $d\notin\{j,k\}$, both sides are zero;
* if $d=j$, then $[D_j,E_{jk}]=E_{jk}$ and
  $f(D_j,E_{jk})=a_{j,jk}=\lambda(E_{jk})=\lambda([D_j,E_{jk}])$;
* if $d=k$, then $[D_k,E_{jk}]=-E_{jk}$ and
  $f(D_k,E_{jk})=a_{k,jk}=-\lambda(E_{jk})
  =\lambda(-E_{jk})=\lambda([D_k,E_{jk}])$.

For two off-diagonal basis elements $E_{ab},E_{cd}$, the bracket is nonzero
only if $b=c$ or $d=a$.  If $b=c$, then
$[E_{ab},E_{bc}]=E_{ac}$ and
$$
f(E_{ab},E_{bc})=c_{a,b,c}=\mu_{ac}=\lambda(E_{ac})
=\lambda([E_{ab},E_{bc}]).
$$
If $d=a$, this is the reversed pair and follows from (3).  If neither $b=c$
nor $d=a$, the two elements commute and both sides are zero.  Hence
$f=\lambda\circ[\ ,\ ]$ on the whole of $L(q)\times L(q)$.  Therefore $L(q)$
is zpd. $\square$

**Corollary 2.** Over every field $F$ (including characteristic 2) and for every
$n\ge 1$:
1. the strictly upper triangular Lie algebra $\mathfrak n_n(F)$ is zpd;
2. the full upper triangular Lie algebra $\mathfrak t_n(F)$ is zpd;
3. every coordinate row-suffix subalgebra (1) is zpd.

These results have no characteristic restriction.

## 2. Trace-zero Borel subalgebras of $\mathfrak{sl}_n$

For $n\ge1$ put
$$
\mathfrak n_n(F)=\{[a_{ij}]\in\mathfrak t_n(F):a_{ii}=0\},\qquad
D_n=\{\operatorname{diag}(h_1,\dots,h_n):h_1+\cdots+h_n=0\},
$$
and
$$
\mathfrak b_n^0(F):=D_n\oplus\mathfrak n_n(F)
  =\{A\in\mathfrak t_n(F):\operatorname{tr}(A)=0\}.
\tag{9}
$$
This is the standard Borel subalgebra of $\mathfrak{sl}_n(F)$.  For
$h=\operatorname{diag}(h_1,\dots,h_n)\in D_n$ and $p<q$,
$$
[h,E_{pq}]=(h_p-h_q)E_{pq}.
\tag{9b}
$$

**Theorem 2.** Let $F$ be any field.
1. For $n=1,2$, $\mathfrak b_n^0(F)$ is zpd.
2. For $n=3$, $\mathfrak b_3^0(F)$ is zpd if and only if
   $\operatorname{char}F\ne3$.
3. For $n\ge4$, $\mathfrak b_n^0(F)$ is zpd over every field, with no
   characteristic restriction.

Equivalently, among all trace-zero Borel matrix Lie algebras
$\mathfrak b_n^0(F)$, the single exceptional pair is
$(n,\operatorname{char}F)=(3,3)$.

### 2.1 Positive direction: all cases except $(n,\operatorname{char}F)=(3,3)$

The cases $n=1,2$ have dimension at most $2$, so they are zpd by Proposition
3.1 of the 2019 paper.  Assume now $n\ge3$, and assume additionally
$\operatorname{char}F\ne3$ when $n=3$.  Let
$f:\mathfrak b_n^0(F)\times\mathfrak b_n^0(F)\to F$ vanish on commuting
pairs.  As in (3), $f(x,y)+f(y,x)=0$.

First restrict $f$ to $\mathfrak n_n(F)\times\mathfrak n_n(F)$.  For
$1\le i<j<k\le n$ put $c_{i,j,k}:=f(E_{ij},E_{jk})$.  If $j,\ell$ are two
distinct intermediate indices with $i<j,\ell<k$, then
$$
x=E_{ij}+E_{i\ell},\qquad y=E_{jk}-E_{\ell k}
$$
commute, because all cross terms vanish and
$[E_{ij},E_{jk}]=[E_{i\ell},E_{\ell k}]=E_{ik}$.  Hence
$0=f(x,y)=c_{i,j,k}-c_{i,\ell,k}$.  Thus for fixed $i<k$,
$$
H_{i,k}:=c_{i,j,k}\quad(i<j<k)
\tag{9c}
$$
is independent of the intermediate index $j$.

Next let $h\in D_n$ and $p<q$.  Put
$$
w_{pq}(h):=h_p-h_q,\qquad \ell_{pq}(h):=f(h,E_{pq}).
$$
Whenever $w_{pq}(h)=0$, the elements $h$ and $E_{pq}$ commute, so
$\ell_{pq}(h)=0$.  The functional $w_{pq}$ is nonzero on $D_n$: since
$n\ge3$, choose $s\notin\{p,q\}$ and let $h$ have $1$ in position $p$,
$-1$ in position $s$, and $0$ elsewhere.  Then $\sum h_i=0$ and
$w_{pq}(h)=1$.  Consequently $\ker w_{pq}$ has codimension 1 in $D_n$, and
there is a unique scalar $\lambda_{pq}\in F$ such that
$$
\ell_{pq}(h)=\lambda_{pq}\,w_{pq}(h)
  \qquad\text{for all }h\in D_n.
\tag{9d}
$$

We claim that
$$
\lambda_{pq}=H_{p,q}\qquad(p<q,\ q-p\ge2).
\tag{9e}
$$
Fix $p<r<q$.  We need an element $h\in D_n$ satisfying
$$
w_{rq}(h)=0,\qquad w_{pq}(h)\ne0.
\tag{9f}
$$
Such an $h$ exists under our hypotheses:
* if $n\ge4$, choose $s\notin\{p,r,q\}$ and take
  $h_p=0$, $h_r=h_q=1$, $h_s=-2$, and all other entries $0$; then
  $\sum h_i=0$, $w_{rq}(h)=0$, and $w_{pq}(h)=-1\ne0$;
* if $n=3$, then $(p,r,q)=(1,2,3)$ and
  $\operatorname{char}F\ne3$, so $h=\operatorname{diag}(-2,1,1)$ works:
  $w_{23}(h)=0$ and $w_{13}(h)=-3\ne0$.

Given such $h$, set
$$
x:=h+E_{pr},\qquad y:=E_{rq}-\frac{1}{w_{pq}(h)}E_{pq}.
$$
Because $w_{rq}(h)=0$ we have $[h,E_{rq}]=0$, and therefore
$$
[x,y]
 =[h,E_{rq}]-\frac{1}{w_{pq}(h)}[h,E_{pq}]+[E_{pr},E_{rq}]
 =0-\frac{1}{w_{pq}(h)}w_{pq}(h)E_{pq}+E_{pq}=0.
$$
So $0=f(x,y)$.  Expanding, using $f(h,E_{rq})=\ell_{rq}(h)=0$ (because
$w_{rq}(h)=0$), $f(h,E_{pq})=\lambda_{pq}w_{pq}(h)$, and
$f(E_{pr},E_{rq})=c_{p,r,q}=H_{p,q}$, gives
$$
0=-\frac{1}{w_{pq}(h)}\lambda_{pq}w_{pq}(h)+H_{p,q}
  =-\lambda_{pq}+H_{p,q},
$$
which proves (9e).

Now define a linear functional $\lambda$ on $[\mathfrak b_n^0(F),
\mathfrak b_n^0(F)]$ by $\lambda(E_{pq}):=\lambda_{pq}$ for $p<q$.  Here
$[\mathfrak b_n^0(F),\mathfrak b_n^0(F)]=\mathfrak n_n(F)$: indeed
$w_{pq}$ is nonzero on $D_n$, so $E_{pq}$ is a commutator of an element of
$D_n$ with $E_{pq}$.  For $h\in D_n$ and $p<q$, (9d) says
$f(h,E_{pq})=\lambda([h,E_{pq}])$.  For two off-diagonal basis elements,
the only noncommuting pairs are $(E_{ab},E_{bc})$ with $a<b<c$; on these,
(9c) and (9e) give
$$
f(E_{ab},E_{bc})=c_{a,b,c}=H_{a,c}=\lambda_{a,c}
=\lambda([E_{ab},E_{bc}]).
$$
All remaining pairs in the spanning set $D_n\cup\{E_{pq}:p<q\}$ commute and
give zero on both sides.  Hence $f(x,y)=\lambda([x,y])$ for all $x,y$.
This proves all the positive assertions of Theorem 2.

### 2.2 The exceptional case $(n,\operatorname{char}F)=(3,3)$: explicit non-zpd certificate

Now let $F$ be a field of characteristic 3.  For $n=3$, the basis
$$
D_1=\operatorname{diag}(2,1,0),\quad
D_2=\operatorname{diag}(2,0,1),\quad
X=E_{12},\quad Y=E_{13},\quad Z=E_{23},
\tag{10}
$$
spans $\mathfrak b_3^0(F)$, where $2=1+1$ in $F$ (and $2=-1$ because
$\operatorname{char}F=3$).

The nonzero brackets among the basis elements are
$$
[D_1,X]=X,\quad [D_1,Y]=2Y,\quad [D_1,Z]=Z,
$$
$$
[D_2,X]=2X,\quad [D_2,Y]=Y,\quad [D_2,Z]=2Z,\quad [X,Z]=Y,
\tag{11}
$$
and all other basis brackets are zero.

Define an alternating bilinear form $\varphi$ on $\mathfrak b_3^0(F)$ by
$$
\varphi(D_1,Y)=2,\qquad \varphi(D_2,Y)=1,
\tag{12}
$$
and $\varphi=0$ on all other pairs of distinct basis elements.  (This specifies
an alternating form because $\varphi(u,v)=-\varphi(v,u)$ and
$\varphi(u,u)=0$.)

**Claim.** $\varphi(x,y)=0$ whenever $[x,y]=0$.

Write
$$
x=a_1D_1+a_2D_2+a_3X+a_4Y+a_5Z,\qquad
y=b_1D_1+b_2D_2+b_3X+b_4Y+b_5Z.
$$
Put
$$
U=a_1+2a_2,\qquad V=b_1+2b_2.
$$
Using (11), the coordinates of $[x,y]$ in the basis $(X,Z,Y)$ are:
$$
[x,y]_X=U b_3-V a_3,
\tag{13}
$$
$$
[x,y]_Z=U b_5-V a_5,
\tag{14}
$$
$$
[x,y]_Y=V a_4-U b_4+(a_3 b_5-a_5 b_3).
\tag{15}
$$
On the other hand, by (12),
$$
\varphi(x,y)=V a_4-U b_4.
\tag{16}
$$
Indeed, in characteristic 3,
$(2a_1+a_2)b_4-a_4(2b_1+b_2)=-U b_4+V a_4$.

If $[x,y]=0$, equations (13)--(14) say
$U b_3=V a_3$ and $U b_5=V a_5$.  If $(U,V)\ne(0,0)$, these imply
$a_3 b_5-a_5 b_3=0$; if $U=V=0$, then $\varphi(x,y)=0$ directly.  In the first
case, (15) gives
$0=[x,y]_Y=\varphi(x,y)+0$, so $\varphi(x,y)=0$ as well.  This proves the
claim.

Finally, set
$$
w:=D_1\wedge Y+X\wedge Z\in\Lambda^2\mathfrak b_3^0(F).
\tag{17}
$$
Its bracket image is
$[D_1,Y]+[X,Z]=2Y+Y=3Y=0$, so $w\in M'_{\mathfrak b_3^0(F)}$.  However,
$$
\varphi(w)=\varphi(D_1,Y)+\varphi(X,Z)=2\ne0.
\tag{18}
$$
Thus $\varphi$ vanishes on $K'_{\mathfrak b_3^0(F)}$ but not on
$M'_{\mathfrak b_3^0(F)}$.  By Lemma 2.3 of the 2019 paper,
$\mathfrak b_3^0(F)$ is **not** zero product determined.

This holds over every field of characteristic 3, not only over $\mathbb F_3$.

**Consequence: zpd is not inherited by subalgebras.**  The algebra
$\mathfrak b_3^0(F)$ is a subalgebra of $\mathfrak t_3(F)$, and by Theorem 1,
$\mathfrak t_3(F)$ is zpd.  Hence a subalgebra of a zpd Lie algebra need not be
zpd.

## 3. Exact finite-field checks

The deterministic script `verify_m2.py` in this directory performs exact
arithmetic only (integers modulo $p$, no floating point, no random choices).  It
enumerates all elements of each finite Lie algebra and computes the full span of
commuting wedges $K'_L$, and compares it with $\ker(\Lambda^2L\to[L,L])$.  It
verifies:

* $\mathfrak n_n(\mathbb F_p)$ and $\mathfrak t_n(\mathbb F_p)$ are zpd for
  small $(n,p)$ (for $n\le 5$, $p=2$, and $n\le 4$, $p=3$);
* several non-monotone suffix algebras $L(q)$ are zpd;
* the trace-zero Borel algebras $\mathfrak b_3^0(\mathbb F_2)$ and
  $\mathfrak b_3^0(\mathbb F_5)$ are zpd, while
  $\mathfrak b_3^0(\mathbb F_3)$ has
  $\dim M'=7$, $\dim\operatorname{span}K'=6$, and outputs the explicit
  witness $\varphi$ of (12) and $w$ of (17);
* the classical checks $\mathfrak{sl}_3(\mathbb F_3)$,
  the transpose-skew algebra $so_4(\mathbb F_2)$ and the symplectic algebra
  $sp_4(\mathbb F_2)$ are zpd, while the failure above persists.  Additional
  exploratory scripts in this directory check $\mathfrak{gl}_n$,
  $\mathfrak{pgl}_n$, $\mathfrak{psl}_n$ and further small cases.

Selected exact dimensions (the unreduced ones are in the script output):

| $L$ | field | $\dim L$ | $\dim[L,L]$ | $\dim M'$ | $\dim\operatorname{span}K'$ | zpd |
|---|---|---:|---:|---:|---:|---|
| $\mathfrak n_3$ | $\mathbb F_2$ | 3 | 1 | 2 | 2 | yes |
| $\mathfrak n_4$ | $\mathbb F_3$ | 6 | 3 | 12 | 12 | yes |
| $\mathfrak n_5$ | $\mathbb F_2$ | 10 | 6 | 39 | 39 | yes |
| $\mathfrak t_3$ | $\mathbb F_3$ | 6 | 3 | 12 | 12 | yes |
| $\mathfrak t_4$ | $\mathbb F_2$ | 10 | 6 | 39 | 39 | yes |
| $\mathfrak b_3^0$ | $\mathbb F_3$ | 5 | 3 | 7 | 6 | **no** |
| $\mathfrak b_3^0$ | $\mathbb F_2,\mathbb F_5$ | 5 | 3 | 7 | 7 | yes |
| $\mathfrak{sl}_3$ | $\mathbb F_3$ | 8 | 8 | 20 | 20 | yes |

## 4. Scope and open points

* Theorem 1 settles every coordinate row-suffix subalgebra of the standard
  upper triangular matrix algebra over an arbitrary field, including
  $\mathfrak n_n$ and $\mathfrak t_n$ in all characteristics.
* Theorem 2 completely settles the trace-zero Borel algebras
  $\mathfrak b_n^0(F)=\mathfrak{sl}_n(F)\cap\mathfrak t_n(F)$ over all fields:
  the unique non-zpd pair is $(n,\operatorname{char}F)=(3,3)$, certified above.
  In particular, the arbitrary-characteristic extension of the complex
  parabolic theorem fails for this one pair and holds for all other trace-zero
  Borels.
* Not settled here: general multi-step ladder matrix Lie algebras of Brice
  containing entries below the main diagonal, arbitrary non-coordinate
  subalgebras, and the full classification of zpd among all finite-dimensional
  Lie algebras.
