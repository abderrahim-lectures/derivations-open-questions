# BD-96 part 3: arbitrary-field proofs for D9a, D9b, D9c and P1--P5

All fields are arbitrary, of every characteristic (in particular characteristic 2).
Every identity below is a polynomial identity over $\mathbb Z$; the exact
checker `research/bd96/part3/check_proofs.py` verifies the commutator formulas on
a $\mathbb Z$-basis of $Q\times Q$, all rank strata over $\mathbb F_2,\mathbb F_3$,
and the parameterized rank tables over $\mathbb F_2,\mathbb F_3,\mathbb F_5$.

## 0. Reduction and the exact height-two criterion

Let $A=I(X,K)$, $Z(A)=K\delta$, $D=\operatorname{span}\{e_{xx}\}$,
$Q=A/Z(A)$, $T=D/Z(A)$, $J=\operatorname{span}\{e_{xy}:x<y\}$. For a bijective
strong commutativity preserver $\varphi$ put $E=\varphi(D)$ and $M=E/Z(A)$.
Then $\varphi(Z(A))=Z(A)$, $\varphi(C_A(a))=C_A(\varphi(a))$, so $E$ is an
$n$-dimensional abelian subspace containing $Z(A)$, $C_A(E)=E$, and the induced
linear isomorphism $L:Q\to Q$ maps $T$ onto $M$, preserves zero commutators in
both directions, and preserves
$$\rho(q)=\operatorname{rank}(h\mapsto[q,h]:Q\to J)=\dim A-\dim C_A(q)$$
pointwise: $\rho(Lq)=\rho(q)$ for all $q\in Q$.

**Height-two normalization criterion** (proved in
`results/bd96-height-two-four-point.md`, Section 5; a full audit including the
necessity of both conditions is in `.ultramath/smycr4qdi/m5/proof.md`). Let $X$
be a finite connected height-two poset (longest chain has three elements), and
$E\subseteq A$ an $n$-dimensional subspace. Then there exist a bijective strong
shift-type $S_\alpha$ and an inner automorphism $\operatorname{Ad}_v$ with
$\operatorname{Ad}_vS_\alpha(E)=D$ if and only if:
* (A) $E$ is abelian;
* (H1) for every non-bridge cover $c=(x,y)$ of the comparability graph, not both
  $t_c(E)=0$ and $u_c(E)\ne0$;
* (H2) for every non-cover strict pair $(x,v)$, $t_{xv}(E)\ne0$.

Here $t_{xy}(a)=a_{xx}-a_{yy}$ and $u_{xy}(a)=a_{xy}$. The suffciency proof uses
the local cover formulas $[a,b]_c=t_c(a)u_c(b)-t_c(b)u_c(a)$, bridge cut shifts
$\alpha(e_c)=d_c$, the inner units $v_0=\delta+\sum_c\mu_ce_c$ and
$v_1=\delta+\sum_{x<v}\nu_{xv}e_{xv}$, and the height-two fact that products of
two non-cover radical basis elements vanish. The necessity of (H2) uses that
every shift-type map preserves every non-cover $t_{xv}$ (equation (5) at
$e_{xv}$ and connectedness of $G-e_{xv}$), and inner automorphisms preserve all
$t_{xy}$.

In each case below we prove that for every strong image $E=\varphi(D)$ the
diagonal functionals $t_c$ for all strict pairs (or at least all non-bridge
covers and non-covers) are nonzero on $E$; then (H1),(H2) hold and the
criterion finishes.

## 1. D9a over every field

D9a has strict pairs $01,12,13$ (covers) and $02,03$ (non-covers). On $Q$ use
coordinates $(a,b,c,x,y,z,u,v)$ where
$a=t_{01}=d_0-d_1$, $b=t_{12}=d_1-d_2$, $c=t_{13}=d_1-d_3$, and
$x=u_{01},y=u_{12},z=u_{13},u=u_{02},v=u_{03}$. Then $t_{02}=a+b$,
$t_{03}=a+c$. For $h=(A,B,C,X,Y,Z,U,V)$ the five commutator components are
$$\begin{aligned}
R_1&=[q,h]_{01}=aX-xA, & R_2&=[q,h]_{12}=bY-yB,\\
R_3&=[q,h]_{13}=cZ-zC, & R_4&=[q,h]_{02}=(a+b)U-u(A+B)+xY-yX,\\
R_5&=[q,h]_{03}=(a+c)V-v(A+C)+xZ-zX.
\end{aligned}\tag{1.1}$$

### 1.1 Rank-one cone

**Lemma 1.1.** Over every field, $\{q\in Q:\rho(q)=1\}=(Ke_{02}\cup Ke_{03})\setminus\{0\}$.

*Proof.* The supports of $R_1,R_2,R_3$ in the $h$-variables are the pairwise
disjoint sets $\{A,X\},\{B,Y\},\{C,Z\}$, so at most one of them is nonzero when
$\rho(q)=1$.

If all three vanish, then $a=b=c=x=y=z=0$ and $R_4=-u(A+B)$, $R_5=-v(A+C)$;
rank one occurs exactly when one of $u,v$ is nonzero, giving $Ke_{02}$ or
$Ke_{03}$.

If $R_1\ne0$, then $b=y=c=z=0$. Now $R_4=aU-u(A+B)+xY$ has $U$-coefficient
$a$, so rank one forces $a=0$; then $x\ne0$ and $R_4=-uA+xY$ has $Y$-coefficient
$x\ne0$, not a multiple of $R_1=-xA$, contradiction. If $R_2\ne0$, then
$a=x=c=z=0$ and $R_4=bU-u(A+B)-yX$ has $U$-coefficient $b$ and $X$-coefficient
$-y$; rank one forces $b=0$, then $y\ne0$ and the $X$-term contradicts
$R_2=-yB$. If $R_3\ne0$, then $a=x=b=y=0$ and $R_4=-u(A+B)$ has $A$-coefficient
$-u$, forcing $u=0$; then $R_5=cV-v(A+C)-zX$ must be a multiple of
$R_3=cZ-zC$, forcing $c=0$ from the $V$-coefficient, and then $z\ne0$ from
$R_3\ne0$ contradicts the $X$-coefficient $-z\ne0$ of $R_5$. $\square$

Since $L$ is a linear bijection preserving $\rho$, it permutes the two lines
$Ke_{02},Ke_{03}$. For every $q\in Q$,
$$[q,e_{02}]=(a+b)e_{02}=t_{02}(q)e_{02},\qquad
[q,e_{03}]=(a+c)e_{03}=t_{03}(q)e_{03}.$$
As $L$ preserves zero commutators, it follows (whether $L$ fixes or swaps the
two rank-one lines) that both $t_{02}$ and $t_{03}$ are nonzero functionals on
$M=L(T)$: indeed if $L(e_{02})=\lambda e_{02}$ then
$\ker(t_{02}\circ L)=\ker t_{02}$ so $t_{02}\circ L=c\,t_{02}$ with $c\ne0$;
if $L(e_{02})=\lambda e_{03}$ then $t_{03}\circ L=c\,t_{02}$ and similarly for
$t_{02}\circ L$. In both cases $t_{02},t_{03}$ do not vanish identically on
$M$. $\square$

### 1.2 Rank strata of T

On $T$ (radical coordinates zero) the rows reduce to
$aX,bY,cZ,(a+b)U,(a+c)V$, so
$$\rho(t)=\mathbf1_{a\ne0}+\mathbf1_{b\ne0}+\mathbf1_{c\ne0}
+\mathbf1_{a+b\ne0}+\mathbf1_{a+c\ne0}.\tag{1.2}$$
The locus $\rho\le3$ in $T$ is exactly the union of six $1$-dimensional
subspaces:
$$(0,1,0),\ (0,0,1)\quad(\rho=2),$$
$$(1,0,0),\ (1,0,-1),\ (1,-1,0),\ (1,-1,-1)\quad(\rho=3).\tag{1.3}$$
Indeed $\rho(t)\le3$ means at least two of the five linear forms
$a,b,c,a+b,a+c$ vanish, and the pairwise intersections of their kernels are
exactly these six lines.

### 1.3 The cover $01$: $t_{01}(M)\ne0$

Assume for contradiction that $a=t_{01}$ vanishes identically on $M$. Since
$t_{02}=a+b$ and $t_{03}=a+c$ are nonzero on $M$, the restrictions of $b$ and
$c$ to $M$ are nonzero functionals. Abelianness of $M$ (isotropy for the five
alternating forms in (1.1)) gives:
* from $[q,h]_{12}=b_qy_h-y_qb_h$: $y=\lambda b$ on $M$ for some $\lambda\in K$;
* from $[q,h]_{13}=c_qz_h-z_qc_h$: $z=\mu c$ on $M$ for some $\mu\in K$;
* from $[q,h]_{02}=b_qu_h-u_qb_h+x_qy_h-y_qx_h$ and $y=\lambda b$:
  $u-\lambda x=\nu b$ on $M$ for some $\nu\in K$;
* from $[q,h]_{03}=c_qv_h-v_qc_h+x_qz_h-z_qx_h$ and $z=\mu c$:
  $v-\mu x=\rho c$ on $M$ for some $\rho\in K$.

Thus on $M$ all coordinates are functions of $(b,c,x)$:
$$y=\lambda b,\quad z=\mu c,\quad u=\lambda x+\nu b,\quad v=\mu x+\rho c.$$
If $b=c=x=0$ then all eight coordinates vanish, so $(b,c,x)$ identifies $M$
with $K^3$.

Perform the invertible change of $h$-variables
$$B'=Y-\lambda B,\quad C'=Z-\mu C,\quad
U''=U-\nu A-\nu B-\lambda X,\quad V''=V-\rho A-\rho C-\mu X.$$
Substituting the parameterization into (1.1) gives
$$R_1=-xA,\quad R_2=bB',\quad R_3=cC',\quad
R_4=bU''+x(B'-\lambda A),\quad R_5=cV''+x(C'-\mu A).\tag{1.4}$$
For $x=0$ the rows are $bB',cC',bU'',cV''$ with disjoint variables, so
$\rho=2\mathbf1_{b\ne0}+2\mathbf1_{c\ne0}$. For $x\ne0$, scale $R_1$ to $A$:
* if $b=c=0$, the nonzero rows span $A,B',C'$, so $\rho=3$;
* if exactly one of $b,c$ is nonzero, $\rho=4$;
* if both are nonzero, $\rho=5$.
Hence the rank-$3$ locus of $M$ is exactly one line, $\{b=c=0,\ x\ne0\}$,
whereas $T$ has four rank-$3$ lines by (1.3). This contradicts
$\rho\circ L=\rho$ and proves $t_{01}(M)\ne0$. $\square$

### 1.4 The cover $12$: $t_{12}(M)\ne0$

By Section 1.3 we know $a=t_{01}$ is nonzero on $M$, and by Section 1.1 so is
$t_{03}=a+c$. Suppose for contradiction that $b=t_{12}$ vanishes on $M$. We
split according to whether the functional $c=t_{13}$ is nonzero on $M$.

**Case 1: $c$ is nonzero on $M$.** Isotropy gives:
* from $b=0$ and $[q,h]_{01}=aX-xA$ with $a\ne0$: $x=\alpha a$;
* from $[q,h]_{13}=cZ-zC$ with $c\ne0$: $z=\gamma c$;
* from $[q,h]_{02}=aU-u(A+B)+xY-yX$ and $x=\alpha a$:
  $u+\alpha y=\beta a$;
* from $[q,h]_{03}=(a+c)V-v(A+C)+xZ-zX$, $x=\alpha a$, $z=\gamma c$:
  $v+\alpha\gamma c=\delta(a+c)$ (using $(a+c)\wedge(v+\alpha\gamma c)=0$
  and $a\wedge c=(a+c)\wedge c$).
Thus $M$ is parametrized over $(a,c,y)$ by
$$x=\alpha a,\quad z=\gamma c,\quad u=-\alpha y+\beta a,\quad
v=-\alpha\gamma c+\delta(a+c).\tag{1.5}$$
The change of variables $X'=X-\alpha A$, $Z'=Z-\gamma C$,
$V'=V-\delta(A+C)+\alpha\gamma C$ turns (1.1) into
$$\begin{aligned}
R_1&=aX', & R_2&=-yB, & R_3&=cZ',\\
R_4&=aU-yX'+\alpha aY-\beta aA+(\alpha y-\beta a)B,\\
R_5&=(a+c)V'-\gamma cX'+\alpha aZ'.
\end{aligned}\tag{1.6}$$
Direct rank computation from (1.6):
* For $a=0$: $\rho=2$ when exactly one of $c,y$ is nonzero, and $\rho=4$
  when both are nonzero.
* For $a\ne0$ (normalize $a=1$): $\rho=3$ exactly at $(c,y)=(0,0)$ and
  $(-1,0)$; all other points have rank $4$ or $5$.
Thus the rank-$\le3$ locus of $M$ consists of four projective points (the two
rank-$2$ points $(0,1,0),(0,0,1)$ and the two rank-$3$ points $(1,0,0)$,
$(1,-1,0)$ in coordinates $(a,c,y)$). But $T$ has six rank-$\le3$ lines by
(1.3), contradiction.

**Case 2: $c=0$ on $M$.** Then $b=c=0$ on $M$; $a\ne0$. Isotropy of the
forms $01,02,03$ gives $x=\alpha a$, $u=-\alpha y+\beta a$,
$v=-\alpha z+\delta a$, with $y,z$ free. Thus $M$ is parametrized over
$(a,y,z)$ by
$$x=\alpha a,\quad u=-\alpha y+\beta a,\quad v=-\alpha z+\delta a.$$
The same variables $X'=X-\alpha A$ lead to
$$\begin{aligned}
R_1&=aX',& R_2&=-yB,& R_3&=-zC,\\
R_4&=aU-yX'+\alpha aY-\beta aA+(\alpha y-\beta a)B,\\
R_5&=aV-zX'+\alpha aZ-\delta aA+(\alpha z-\delta a)C.
\end{aligned}$$
For $a=0$ the rank is $2$ when exactly one of $y,z$ is nonzero and $3$ when
both are nonzero. For $a\ne0$ normalize $a=1$: $\rho=3$ if $y=z=0$,
$\rho=4$ if exactly one of $y,z$ is nonzero, and $\rho=5$ if both are nonzero.
Hence the rank-$\le3$ locus of $M$ contains the whole projective line $a=0$
(minus two rank-$2$ points, all remaining points rank $3$) together with one
further rank-$3$ point $[1:0:0]$. Over an infinite field this gives infinitely
many rank-$3$ lines (versus four in $T$). Over $\mathbb F_q$, the number of
rank-$3$ lines is $q$; it differs from $4$ unless $q=4$. In the remaining case
$q=4$ three of the four rank-$3$ lines of $M$ are collinear (they lie on
$a=0$), while the four rank-$3$ lines in (1.3) have no three collinear:
the four points $(1,0,0),(1,0,-1),(1,-1,0),(1,-1,-1)$ in $P(T)$ have
$3\times3$ determinant $\pm1$ for every triple. Contradiction in every
characteristic and every field size.

Therefore $t_{12}(M)\ne0$. Swapping vertices $2$ and $3$ is an automorphism of
D9a exchanging the covers $12$ and $13$, so $t_{13}(M)\ne0$ as well.

Thus all five strict-pair functionals $t_{01},t_{12},t_{13},t_{02},t_{03}$ are
nonzero on $E=\varphi(D)$: (H1) and (H2) hold, and the height-two criterion
proves BD-96 for D9a over every field. The poset D9c is the opposite of D9a
(vertex permutation $[2,1,0,3]$ reverses the strict relations; checked in
`check_proofs.py`). The transpose anti-isomorphism
$\tau(e_{xy})=e_{yx}$ satisfies $\tau(ab)=\tau(b)\tau(a)$,
$[\tau(a),\tau(b)]=-\tau([a,b])$, preserves $D$ and $Z(A)$, sends strong
bijections to strong bijections and shift-type/inner maps to maps of the same
type, so BD-96 for X and X$^{\mathrm{op}}$ are equivalent. Hence D9c is
settled over every field too. $\square$

## 2. D9b over every field

D9b has strict pairs $01,12,03,32$ (covers) and $02$ (non-cover). On $Q$ use
coordinates $(a,b,c,x,y,z,w,u)$ where
$a=t_{01}=d_0-d_1$, $b=t_{12}=d_1-d_2$, $c=t_{03}=d_0-d_3$, and
$x=u_{01},y=u_{12},z=u_{03},w=u_{32},u=u_{02}$. Then
$t_{02}=a+b$ and $t_{32}=a+b-c$. For $h=(A,B,C,X,Y,Z,W,U)$:
$$\begin{aligned}
R_1&=[q,h]_{01}=aX-xA, & R_2&=[q,h]_{12}=bY-yB,\\
R_3&=[q,h]_{03}=cZ-zC, &
R_4&=[q,h]_{32}=(a+b-c)W-w(A+B-C),\\
R_5&=[q,h]_{02}=(a+b)U-u(A+B)+xY-yX+zW-wZ.
\end{aligned}\tag{2.1}$$

### 2.1 Rank-one cone and H2

**Lemma 2.1.** Over every field, $\{q\in Q:\rho(q)=1\}=Ke_{02}\setminus\{0\}$.

*Proof.* The supports of $R_1,R_2,R_3$ are pairwise disjoint, so at most one is
nonzero. If all vanish, $a=b=c=x=y=z=0$, then $R_4=-w(A+B-C)$ and
$R_5=-u(A+B)-wZ$. If $w\ne0$, $R_4$ has a $C$-coefficient $w$ while $R_5$ has
a $Z$-coefficient $-w\ne0$, so they are independent; rank one therefore forces
$w=0$, and then $R_5=-u(A+B)$ has rank one exactly when $u\ne0$, giving
$Ke_{02}$. If $R_1\ne0$, then $b=y=c=z=0$; $R_4$ has $W$-coefficient $a$, so
rank one forces $a=0$, then $x\ne0$ and $R_5=-u(A+B)+xY-wZ$ has $Y$-coefficient
$x\ne0$, not a multiple of $R_1=-xA$, contradiction. If $R_2\ne0$, then
$a=x=c=z=0$, $R_4$ has $W$-coefficient $b$ forcing $b=0$, then $y\ne0$ and
$R_5=-u(A+B)-yX-wZ$ has $X$-coefficient $-y\ne0$, contradiction. If
$R_3\ne0$, then $a=x=b=y=0$, $R_4$ has $W$-coefficient $-c$ and $A,B$
coefficients $-w$, forcing $c=w=0$; then $z\ne0$, but $R_5=-u(A+B)+zW$ has
$W$-coefficient $z\ne0$, contradiction. $\square$

Since $L$ preserves $\rho$, $L(e_{02})$ is a nonzero multiple of $e_{02}$.
As $[q,e_{02}]=(a+b)e_{02}$ for every $q$, preservation of zero commutators
gives $\ker(t_{02}\circ L)=\ker t_{02}$, so $t_{02}\circ L=c\,t_{02}$ with
$c\ne0$ and $t_{02}(M)\ne0$. In particular, on the hyperplane $a=0$ we have
$t_{02}=b$, so the restriction of the coordinate functional $b$ to $M$ is
nonzero if $a$ vanishes on $M$.

### 2.2 Rank strata of T

On $T$ the rank is
$$\rho(t)=\mathbf1_{a\ne0}+\mathbf1_{b\ne0}+\mathbf1_{c\ne0}
+\mathbf1_{a+b-c\ne0}+\mathbf1_{a+b\ne0}.\tag{2.2}$$
The locus $\rho\le3$ is the union of six $1$-dimensional subspaces:
$$\text{rank }2:\ (0,0,1),\ (1,-1,0);\qquad
\text{rank }3:\ (0,1,0),\ (0,1,1),\ (1,0,0),\ (1,0,1).\tag{2.3}$$

### 2.3 The cover $01$: $t_{01}(M)\ne0$

Assume for contradiction that $a=0$ on $M$. Then $b$ is a nonzero functional
on $M$, and isotropy of $[q,h]_{12}=bY-yB$ gives $y=\lambda b$ on $M$ with
$\lambda\in K$. We split into three exhaustive cases.

**Case A: $c$ is nonzero on $M$.** Isotropy of $[q,h]_{03}=cZ-zC$ gives
$z=\mu c$ on $M$.

*A1: $b-c=t_{32}$ is nonzero on $M$.* Isotropy of $R_4$ gives
$w=\nu(b-c)$ on $M$. Isotropy of $R_5$ (with $y=\lambda b$, $z=\mu c$,
$w=\nu(b-c)$) gives $u=\lambda x+\mu\nu c+\beta b$ on $M$. Thus $M$ is
parametrized over $(b,c,x)$ by
$$y=\lambda b,\ z=\mu c,\ w=\nu(b-c),\ u=\lambda x+\mu\nu c+\beta b.$$
The change of variables $B'=Y-\lambda B$, $C'=Z-\mu C$,
$D'=W-\nu(A+B-C)$ and row reduction (verified in `check_proofs.py`) yield the
following exact rank table:
$$\begin{array}{c|c|c}
 &\text{condition on }(b,c,x)&\rho\\ \hline
x=0&b=c=0&0\\
x=0&b=0,\ c\ne0&2\\
x=0&c=0,\ b\ne0\quad\text{or}\quad b=c\ne0&3\\
x=0&b,c\ne0,\ b\ne c&4\\
x\ne0&b=c=0&2\\
x\ne0&b=0\ \text{or}\ c=0\ \text{or}\ b=c\ (\ne0)&4\\
x\ne0&b,c\ne0,\ b\ne c&5
\end{array}$$
Hence the rank-$\le3$ projective points are exactly
$$[0:1:0]\ (\rho=2),\quad [0:0:1]\ (\rho=2),\quad
[1:0:0]\ (\rho=3),\quad [1:1:0]\ (\rho=3),$$
i.e. four points, whereas $T$ has six rank-$\le3$ lines by (2.3).

*A2: $b=c$ on $M$.* Then $y=\lambda b$, $z=\mu b=c$ and isotropy of $R_5$
gives $u=\lambda x-\mu w+\beta b$ on $M$; $M$ is parametrized over $(b,x,w)$.
Direct row reduction gives: for $b\ne0$, the rank is $3$ at $(x,w)=(0,0)$, $4$
if exactly one of $x,w$ is nonzero, and $5$ if both are nonzero; for $b=0$,
the rank is $2$ at $[0:1:0]$ and $[0:0:1]$, $0$ at the origin, and $3$ on the
remaining points of the line $b=0$. Hence the rank-$\le3$ locus consists of
two rank-$2$ points and $q$ rank-$3$ projective points (the $q-1$ points of the
line $b=0$ with $x,w\ne0$ plus the point $[1:0:0]$), where $q=|K|$. It cannot
be linearly isomorphic to the configuration in $T$: for $q=2,3$ the counts
differ ($2,3$ versus $4$); for $q\ge5$ the count is infinite or exceeds $4$;
for $q=4$ three rank-$3$ points lie on the line $b=0$, whereas the four
rank-$3$ points in (2.3) have no three collinear (determinants $\pm1$).

**Case B: $c=0$ on $M$.** Then $a=c=0$; $b$ is nonzero on $M$,
$y=\lambda b$, and isotropy of $R_4$ (since $t_{32}=b$) gives $w=\nu b$; then
isotropy of $R_5$ gives $u=\lambda x+\nu z+\beta b$. Thus $M$ is parametrized
over $(b,x,z)$ by $y=\lambda b$, $w=\nu b$, $u=\lambda x+\nu z+\beta b$.
The rank table is: for $b\ne0$, rank $3$ at $(x,z)=(0,0)$, rank $4$ if exactly
one of $x,z$ is nonzero, rank $5$ if both are nonzero; for $b=0$, rank $2$ at
$[0:1:0]$ and $[0:0:1]$, rank $0$ at the origin, and rank $3$ at the other
points of the line $b=0$. This is the same configuration as Case A2 and gives
the same contradiction (counts for $q=2,3$; unique plane/line geometry for
$q\ge4$; no three collinear versus a punctured line for $q=4$).

Thus $a=t_{01}$ cannot vanish on $M$, i.e. $t_{01}(M)\ne0$.

Now use the symmetries of D9b. The automorphism $\sigma$ swapping $1$ and $3$
(exchanging covers $01\leftrightarrow03$ and $12\leftrightarrow32$), and the
anti-automorphism $\rho$ reversing the order ($0\leftrightarrow2$, fixing
$1,3$; exchanging oriented pairs $01\leftrightarrow12$ and
$03\leftrightarrow32$), act transitively on the four cover pairs. Both
$\sigma$ and $\rho$ are strong commutativity preservers (one is an
automorphism, the other satisfies $[\rho(a),\rho(b)]=-\rho([a,b])$), preserve
$D$ and $Z(A)$, and map strong images to strong images; they preserve whether
$t_c$ vanishes identically (up to nonzero sign). Since $t_{01}(M)\ne0$ holds
for every strong image $M$, so does $t_c(M)\ne0$ for all four covers
$01,12,03,32$. Together with $t_{02}(M)\ne0$ from Section 2.1, both (H1) and
(H2) hold, and the height-two criterion proves BD-96 for D9b over every
field. $\square$

## 3. The five posets P1--P5 over every field

The five five-point height-two posets of incidence dimension 10 are
$$\begin{array}{c|c|c}
 &\text{strict pairs}&\text{covers}\\ \hline
P1&01,02,03,04,12&01,12,03,04\\
P2&01,02,03,12,42&01,12,03,42\\
P3&01,02,03,12,43&01,12,03,43\\
P4&01,02,12,32,34&01,12,32,34\\
P5&01,02,12,32,42&01,12,32,42.
\end{array}$$
In each case the core pairs $01,12,02$ form the three-element chain $0<1<2$
with its non-cover $02$; the remaining two strict pairs $c_1,c_2$ are covers
and are precisely the bridges of the comparability graph (we label them
$c_1,c_2$ as the last two columns; for P1 $(c_1,c_2)=(03,04)$, for P2
$(03,42)$, P3 $(03,43)$, P4 $(32,34)$, P5 $(32,42)$). Thus the only
non-bridge covers are $01$ and $12$, and the only non-cover is $02$.

On $Q$ use coordinates
$$(a,b,s_1,s_2;\,x,y,u,z_1,z_2)$$
where $a=t_{01}$, $b=t_{12}$, $s_i=t_{c_i}$, and
$x=u_{01},y=u_{12},u=u_{02},z_i=u_{c_i}$. Then $t_{02}=a+b$. For
$h=(A,B,S_1,S_2;X,Y,U,Z_1,Z_2)$, direct incidence multiplication gives the
uniform formulas
$$\begin{aligned}
[q,h]_{01}&=aX-xA, & [q,h]_{12}&=bY-yB,\\
[q,h]_{02}&=(a+b)U-u(A+B)+xY-yX,\\
[q,h]_{c_i}&=s_iZ_i-z_iS_i\quad(i=1,2).
\end{aligned}\tag{3.1}$$
The core variables $(A,B,X,Y,U)$ and the two bridge blocks $(S_i,Z_i)$ have
disjoint column supports. Define $r_0(q_V)$ as the rank of the first three
rows on $V=\operatorname{span}\{a,b,x,y,u\}$, and
$\varepsilon_i(q)=1$ if $(s_i,z_i)\ne(0,0)$ and $0$ otherwise. Then
$$\rho(q)=r_0(q_V)+\varepsilon_1(q)+\varepsilon_2(q).\tag{3.2}$$

### 3.1 Low-rank lemmas

Define $R=Ku$ (the class of $e_{02}$, so $u=u_{02}$), the two planes
$P_i=K(s_i,z_i)$, and $U_1=K(x,u)=\operatorname{span}\{e_{01},e_{02}\}$,
$U_2=K(y,u)=\operatorname{span}\{e_{12},e_{02}\}$.

**Lemma 3.1.**
1. The nonzero rank-one elements of $Q$ are precisely
   $(R\cup P_1\cup P_2)\setminus\{0\}$.
2. If $\rho(q)\le2$, $a=0$, and $x\ne0$, then $q\in U_1\setminus R$.
   Symmetrically, if $\rho(q)\le2$, $b=0$, and $y\ne0$, then
   $q\in U_2\setminus R$.

*Proof.* (1) $r_0(q_V)=0$ iff $a=b=x=y=u=0$, and $r_0(q_V)=1$ iff
$a=b=x=y=0$, $u\ne0$ (use the disjoint supports of the first two rows and the
$Z$- or $Y$-term of the third row exactly as in the proofs of Lemma 1.1 and
Lemma 2.1; the core is the three-row matrix of the $3$-chain). Then (3.2)
shows that rank one occurs exactly when the core has rank one and both bridge
blocks vanish (giving $R$), or the core is zero and exactly one bridge block
is nonzero (giving $P_1$ or $P_2$).

(2) Under the hypotheses, $a=0,x\ne0$; if $(b,y)\ne0$, the rows
$\ell_1=-xA$, $\ell_2=bY-yB$, $\ell_0=bZ-z(A+B)+xY-yX$ are linearly
independent: a relation $\alpha\ell_1+\beta\ell_2+\gamma\ell_0=0$ has
$Z$-coefficient $\gamma b$ and $X$-coefficient $-\gamma y$, so $\gamma=0$;
then the $Y$- and $B$-coefficients give $\beta=0$, and the $A$-coefficient
gives $-\alpha x=0$, so $\alpha=0$. Hence $r_0\ge3$, contradicting
$\rho\le2$; thus $b=y=0$. Now $\ell_1=-xA$ and
$\ell_0=-z(A+B)+xY$ are independent because $x\ne0$. By (3.2) both bridge
blocks vanish, leaving only $x$ and $z$; hence $q\in U_1$ and $x\ne0$ so
$q\notin R$. The $(b,y)$ statement is identical after swapping the two chain
covers. $\square$

### 3.2 Low-rank configuration of T

On $T$ (all radical coordinates zero), (3.2) gives
$$\rho(a,b,s_1,s_2)=\mathbf1_{a\ne0}+\mathbf1_{b\ne0}+\mathbf1_{a+b\ne0}
+\mathbf1_{s_1\ne0}+\mathbf1_{s_2\ne0}.\tag{3.3}$$
The rank-one lines in $T$ are exactly the two coordinate axes $Ks_1,Ks_2$.
Put $P_0=\{a=b=0\}\subset T$ and $C=\{s_1=s_2=0\}\subset T$. Then
$T=P_0\oplus C$, and
$$T\cap\{\rho\le2\}=P_0\cup c_a\cup c_b\cup c_+,\tag{3.4}$$
where $c_a,c_b,c_+$ are the three distinct lines in $C$ given by $a=0$,
$b=0$, and $a+b=0$; nonzero points of these lines have rank two, and $P_0$
has its two rank-one axes and rank two elsewhere. Also $T\cap R=0$.

Since $L$ preserves $\rho$, it preserves the rank-one cone
$R\cup P_1\cup P_2$; its maximal $2$-dimensional linear subspaces are
$P_1,P_2$ and its unique $1$-dimensional component is $R$, so $L$ permutes
$P_1,P_2$ and fixes $R$.

Let $M=L(T)$, $S=L(P_0)$, $C'=L(C)$, and $c_i'=L(c_i)$. Then
$M=S\oplus C'$, the three lines $c_a',c_b',c_+'$ are distinct in the
$2$-plane $C'$, and
$$M\cap\{\rho\le2\}=S\cup c_a'\cup c_b'\cup c_+'.\tag{3.5}$$
Moreover the rank-one lines of $M$ are the images of $Ks_1,Ks_2$, hence lie one
in each (or in a permutation of) the planes $P_1,P_2$; therefore
$S=\operatorname{span}(L(Ks_1),L(Ks_2))\subseteq P_1\oplus P_2$. In particular
all core coordinates $a,b,x,y,z$ vanish identically on $S$, and
$M\cap R=0$ (a nonzero point of $M\cap R$ would be a third rank-one line of
$M$).

### 3.3 (H1) and (H2)

**(H1) at $01$.** Suppose $a|_M=0$ but $x|_M\ne0$. By Lemma 3.1(2), every
$q\in M$ with $\rho(q)\le2$ and $x(q)\ne0$ lies in $U_1$. Since $S\subseteq
P_1\oplus P_2$, we have $x|_S=0$; hence $x|_{C'}$ is a nonzero functional on
the $2$-plane $C'$, and its kernel in $C'$ is one line. Among the three
distinct lines $c_a',c_b',c_+'$ in $C'$, at least two are not contained in
$\ker x$. Every nonzero element of either such line has rank two (it lies in
the rank-$\le2$ locus (3.5), not in $S$ since the lines meet $S$ only at $0$)
and has nonzero $x$, so the whole line lies in $M\cap U_1$. Two distinct lines
span $C'$, so $\dim(M\cap U_1)\ge2$; then $U_1\subseteq M$, hence $R=Ku$
(where $u=u_{02}$) is contained in $M$, contradicting $M\cap R=0$. Therefore
$a|_M=0$ forces $x|_M=0$, so the cover $01$ has no bad projection on $E$.
The cover $12$ is identical using $U_2$: $b|_M=0$ forces $y|_M=0$.

**(H2) at $02$.** For every $q\in Q$,
$[q,e_{02}]=(a+b)e_{02}$. If $t_{02}=a+b$ vanished identically on $M$, then
$[Lt,e_{02}]=0$ for all $t\in T$. Since $L$ preserves zero commutators and
$L^{-1}(e_{02})\in R=Ke_{02}$ is nonzero, this would imply
$[t,e_{02}]=0$ for all $t\in T$, i.e. $t_{02}(t)=0$ on $T$, false (e.g. at
$t$ with $a=1,b=s_1=s_2=0$). Hence $t_{02}(M)\ne0$.

The only non-bridge covers are $01,12$ (H1 holds); the only non-cover is $02$
(H2 holds). The height-two normalization criterion therefore proves BD-96 for
$P1,P2,P3$ over every field. The transpose anti-isomorphism gives the
dualities $P1^{\mathrm{op}}\cong P5$, $P3^{\mathrm{op}}\cong P4$, and
$P2^{\mathrm{op}}\cong P2$ (vertex permutations $[2,1,0,3,4]$,
$[2,1,0,3,4]$, $[2,1,0,4,3]$, verified in `check_proofs.py`), hence the
conjecture holds for $P4,P5$ too. $\square$
