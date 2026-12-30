# BD-96: strong commutativity preservers of incidence algebras

This folder holds the exact checkers and finite data for the partial answer to
the conjecture of Fornaroli, Khrypchenko and Santulo on strong commutativity
preservers of incidence algebras (arXiv:2207.10713v1, p. 19).

## The conjecture

Let $X$ be a finite connected poset and let $K$ be a field. Let $A=I(X,K)$ be
its incidence algebra, with basis $e_{xy}$ for $x\le y$ and multiplication
$e_{xy}e_{uv}=\delta_{yu}e_{xv}$. Put $D=\operatorname{span}\{e_{xx}\}$ and
$J=\operatorname{span}\{e_{xy}:x<y\}$. A bijective $K$-linear map
$\varphi:A\to A$ is a **strong commutativity preserver** when
$[\varphi(a),\varphi(b)]=0$ if and only if $[a,b]=0$.

A **shift** is a map $S_\alpha(f)=f+\alpha(f)$, where $\alpha:A\to D$ is
$K$-linear. Following Proposition 2.4 of the source, define
$S_\alpha$ to be of **shift type** when $\alpha$ satisfies

$$
\begin{aligned}
[\alpha(e_{xy}),e_{uv}]&=0 &&\text{for } e_{xy}\ne e_{uv},\tag{5}\\
[\alpha(e_z),e_{xy}]&=0 &&\text{for } z\notin\{x,y\}\text{ or } \ell(x,y)>1,\tag{6}\\
[\alpha(e_x),e_{xy}]&=[e_{xy},\alpha(e_y)] &&\text{for } \ell(x,y)=1,\tag{7}\\
[\alpha(e_x),e_{xy}]&\ne -e_{xy} &&\text{for } \ell(x,y)=1,\tag{8}\\
\alpha(\delta)&\ne -\delta.\tag{9}
\end{aligned}
$$

Here $\ell(x,y)$ is the length of the interval $[x,y]$ and
$\delta=\sum_x e_{xx}$ is the unit. By Proposition 2.4, conditions (5)--(8)
make $S_\alpha$ a strong commutativity preserver, and (9) makes it bijective.

The conjecture states that for every finite connected $X$, every field $K$ and
every bijective strong commutativity preserver $\varphi$, there are a
bijective strong shift $S_\alpha$ and an inner automorphism $\psi$ such that
$\psi\circ S_\alpha\circ\varphi$ preserves $D$.

## Partial answer

1. **Height-one posets.** The conjecture holds for every finite connected
   poset with no three-element chain, over every field.
2. **Chains.** The conjecture holds for every finite chain, over every field.
3. **$T4a$ and $T4b$.** The conjecture holds for the two height-two
   four-point posets of dimension $8$, over every field. A height-two
   normalization criterion holds under (H1) no bad non-bridge cover
   projection and (H2) $t_{xv}(E)\ne0$ for every non-cover pair $(x,v)$.
4. In particular, all connected posets on at most three points are settled,
   and all connected four-point posets are settled over $\mathbb F_2$ and
   $\mathbb F_3$ by exact censuses.
5. **General obstruction.** If $c=(x,y)$ is a non-bridge cover and the
   subspace $E=\varphi(D)$ satisfies $t_c(E)=0$ and $u_c(E)\ne0$, then no
   shift and inner automorphism normalizes $E$. Here
   $t_c(a)=a_{xx}-a_{yy}$ and $u_c(a)=a_{xy}$.
6. **Finite checks.** Exact censuses over $\mathbb F_2$ and $\mathbb F_3$
   through four points found no counterexample; for $D9a,D9b,D9c$ over
   $\mathbb F_3$ the 243 spectrum candidates equal the 243 inner conjugates
   of $D$. The general conjecture stays open; its height-two case is open
   with (H1) and (H2) unproved over arbitrary fields.

The rest of this file gives the proofs of statements 1--3 and 5.

## Basic facts

For connected $X$ we have $Z(A)=K\delta$. Indeed, commuting with every
diagonal idempotent kills the radical coordinates. Commuting with every
radical basis element then forces the diagonal coordinates to agree along
each edge of the comparability graph $G$ of $X$. This graph is connected.

Let $\varphi$ be bijective and strong. For every $a$, the inclusion
$\varphi(C_A(a))\subseteq C_A(\varphi(a))$ follows from the strong condition.
It is an equality because $\varphi$ is onto. Also
$\varphi(Z(A))=Z(A)$. Hence $E=\varphi(D)$ has the following properties:

- $\dim E=n=|X|$, $E$ is abelian, and $Z(A)\subseteq E$;
- $C_A(E)=E$;
- the multiset of centralizer dimensions of the elements of $E$ equals that
  of $D$.

These conditions are necessary. They do not by themselves give a strong
preserver.

## Proof for height-one posets

Assume that $X$ has no chain $x<y<z$. Then $J^2=0$, every strict relation is
a cover, and

$$
[a,b]=\sum_c\bigl(t_c(a)u_c(b)-t_c(b)u_c(a)\bigr)e_c,\qquad
t_c(a)=a_{xx}-a_{yy},\quad u_c(a)=a_{xy}.
$$

Let $m$ be the number of strict relations and $Q=A/Z(A)$. Write a class in
$Q$ as $q=(t,u)$, where $t\in T=(D+Z)/Z$ has dimension $n-1$ and
$u\in K^m$. For $q,q'\in Q$ define $B_q(q')=[q,q']\in K^m$. Then
$B_q(t',u')_c=t_cu'_c-t'_cu_c$. A nonzero $q$ has
$\operatorname{rank}B_q=1$ exactly on the following points:

- the radical line $R_c=\{(0,\lambda e_c)\}$ for every edge $c$;
- the plane $P_b=\{(\lambda t^b,\mu e_b)\}$ for every bridge $b$ of $G$,
  where $t^b$ is the cut vector: $t^b$ is supported on $b$ only.

Here is the check. The $c$-th coordinate functional has $t_c$ as the
coefficient of $u'_c$ and $-u_c$ as the coefficient of $t'_c$. If $t_c\ne0$
for several edges $c$, these functionals are independent because each has a
unique $u'_c$ coordinate. If $t_c=0$, the functional is $-u_c t'_c$, where
$t'_c$ is an edge-difference functional on the diagonal quotient. These
functionals are pairwise non-proportional for distinct edges. Thus:

- if $t=0$, the rank is the number of nonzero coordinates of $u$, so rank one
  gives the lines $R_c$;
- if $t\ne0$, rank one forces exactly one $t_c\ne0$, and then $u$ is
  supported on $c$.

A diagonal difference supported on one edge $c$ exists exactly when $c$ is a
bridge. Then it is a multiple of the cut vector $t^c$. The maximal
two-dimensional subspaces of this locus are exactly the bridge planes $P_b$.

The map $\varphi$ induces a linear automorphism $L$ of $Q$. The strong
condition gives
$\ker B_{Lq}=L(\ker B_q)$, so the rank-one locus is preserved by $L$ and by
$L^{-1}$. Hence $L$ permutes the bridge planes $P_b$. It also permutes all
radical lines $R_c$. The line $R_b$ is the unique radical line inside $P_b$,
so a bridge line maps to a bridge line. A non-bridge radical line maps to a
non-bridge radical line.

**Claim.** No non-bridge edge $k$ has $t_k(a)=0$ for every $a\in E$.

Suppose it does. Choose a non-bridge edge $c$ with $L(R_c)=R_k$. For $a\in D$,
let $t$ be the class of $a$ in $T$. Then

$$
t_c(a)=0
\iff [a,R_c]=0 \text{ in } Q
\iff [\varphi(a),R_k]=0 \text{ in } Q
\iff t_k(\varphi(a))=0.
$$

Thus $t_c(a)=0$ for every $a\in D$. But $t_c(e_x)=1$. This is a
contradiction and proves the claim.

Now normalize $E$. For each edge $c$, the map
$\pi_c:E\to K^2$, $a\mapsto(t_c(a),u_c(a))$, has image of dimension at most
one. This holds because the $c$-coordinate of $[a,b]$ is the determinant
$t_c(a)u_c(b)-t_c(b)u_c(a)$, which is zero on the abelian space $E$.

Choose constants $C_c,\mu_c\in K$ as follows.

- If $\pi_c(E)=0$, put $C_c=\mu_c=0$.
- If $\pi_c(E)$ is a line spanned by $(t_0,u_0)$ with $t_0\ne0$, put
  $C_c=0$ and $\mu_c=u_0/t_0$.
- If $\pi_c(E)$ is the radical line, the claim shows that $c$ is a bridge.
  Put $C_c=\mu_c=1$.

For the third case, let $d_c$ be the diagonal idempotent with value $1$ on
the component of $G-c$ that contains $x$, and $0$ on the other component.
Define $\alpha:A\to D$ by $\alpha|_D=0$ and $\alpha(e_c)=C_cd_c$ on the
radical basis vectors. The other radical basis vectors map to zero.

We check (5)--(9). For $c'\ne c$, the diagonal element $d_c$ is constant on
the endpoints of $c'$, so $t_{c'}(d_c)=0$. Hence (5) holds. Equations (6)
and (7) hold because $\alpha|_D=0$. Equation (8) holds because
$[\alpha(e_x),e_c]=0\ne -e_c$. Equation (9) holds because
$\alpha(\delta)=0\ne-\delta$. So $S_\alpha$ is a bijective strong shift.

Let $w=\sum_c \mu_c e_c$ and $v=\delta+w$. Since $J^2=0$, we have
$v^{-1}=\delta-w$. Let $\psi(a)=vav^{-1}=a+[w,a]$. For a diagonal element
$d$, $[w,d]=-\sum_c \mu_c t_c(d)e_c$. For a radical element $a$,
$[w,a]=0$ because $J^2=0$. Therefore

$$
t_c(\psi(a))=t_c(a),\qquad
u_c(\psi(a))=u_c(a)-\mu_c t_c(a).
$$

For a shift $S_\alpha$, equation (5) and the definition of $\alpha$ give

$$
t_c(S_\alpha(a))=t_c(a)+C_cu_c(a),\qquad u_c(S_\alpha(a))=u_c(a).
$$

Hence on $E$, after $S_\alpha$ and $\psi$,

$$
t_c^+=t_c+C_cu_c,\qquad
u_c^+=u_c-\mu_c(t_c+C_cu_c).
$$

Check the three cases:

- zero projection: $t_c^+=u_c^+=0$;
- line with $t_0\ne0$: $C_c=0$, so $u_c^+=u_c-(u_0/t_0)t_c=0$;
- radical line: $t_c=0$, $C_c=\mu_c=1$, so $t_c^+=u_c$ and
  $u_c^+=u_c-(t_c+u_c)=-t_c=0$.

Thus $u_c=0$ on $\psi S_\alpha(E)$ for every edge $c$. Since $X$ is
height-one, every strict relation is a cover, so $\psi S_\alpha(E)\subseteq D$.
Both spaces have dimension $n$, so equality holds. This proves statement 1.

The same argument gives a sharp result for a height-one algebra: an abelian
$n$-space $E\supseteq Z(A)$ is normalizable by a shift and an inner
automorphism exactly when no non-bridge edge has a radical-line projection.

## Proof for chains

A finite chain $X$ of $n$ elements has $I(X,K)\cong T_n(K)$. For $n=1$ the
algebra is $K$ and the statement is immediate. For $n=2$ the poset is
height-one, so statement 1 applies.

Let $n\ge3$, and let $\varphi$ be a linear map of $T_n(K)$ that preserves
commutativity in both directions. Marcoux and Sourour, *Commutativity
preserving linear maps and Lie automorphisms of triangular matrix algebras*,
Linear Algebra Appl. 288 (1999), Theorem 4, state that over every field there
are $c\in K^\times$, a linear functional $f:T_n(K)\to K$, an invertible
$S\in T_n(K)$ and either

$$
\varphi(T)=cS^{-1}TS+f(T)I
\quad\text{or}\quad
\varphi(T)=cS^{-1}JT^tJS+f(T)I,
$$

where $J$ is the reversal permutation matrix. Take $\alpha=0$ for the shift
and $\psi=\operatorname{Ad}_S$. Then respectively

$$
\psi\varphi(T)=cT+f(T)I
\quad\text{or}\quad
\psi\varphi(T)=cJT^tJ+f(T)I.
$$

For diagonal $T$, both right sides are diagonal. Hence $\psi\varphi(D)=D$.
This proves statement 2.

## The non-bridge obstruction

Let $c=(x,y)$ be a cover. For every shift $\alpha$, equation (5) says that
$\alpha(e_c)$ is constant on the components of $G-c$. If $c$ is not a
bridge, then $G-c$ is connected, so $\alpha(e_c)\in K\delta$ and
$C_c=t_c(\alpha(e_c))=0$. Put $A_c=t_c(\alpha(e_x))$. Then
$t_c(S_\alpha(a))=(1+A_c)t_c(a)$ and $u_c(S_\alpha(a))=u_c(a)$ at $c$.

If $t_c(E)=0$ and $u_c(E)\ne0$, then after any shift the image still has
$t_c=0$ and some element with $u_c\ne0$. An inner automorphism preserves
$t_c$ and multiplies $u_c$ by the nonzero scalar $\lambda_c=v_{xx}/v_{yy}$
when $t_c=0$. So the image still has an element with $u_c\ne0$. This image
cannot lie in $D$. This proves statement 4.

A counterexample to the conjecture can be certified by a strong bijective
$\varphi$ with such a subspace $E=\varphi(D)$ and a non-bridge cover $c$. No
such subspace was found in the finite searches below.

## Proof for $T4a$ and $T4b$ and the height-two criterion

The two height-two four-point posets are

- $T4a$: strict relations $(0,1),(0,2),(0,3),(1,2)$;
- $T4b$: strict relations $(0,1),(0,2),(1,2),(3,2)$.

They are dual to each other, so the transpose anti-isomorphism reduces
$T4b$ to $T4a$; the argument below covers both at once. For $T4a$ put
$x=e_{01}$, $y=e_{12}$, $z=e_{02}$, $w=e_{03}$; for $T4b$ put
$x=e_{01}$, $y=e_{12}$, $z=e_{02}$, $w=e_{32}$. In both cases $xy=z$ and
all other products of two radical basis elements vanish. Put $Q=A/Z(A)$
and write a class $q\in Q$ as diagonal entries $(d_0,d_1,d_2,d_3)$ and
radical coefficients $(x,y,z,w)$.

For a second class $h$ with diagonal entries $(H_0,H_1,H_2,H_3)$ and
radical coefficients $(A,B,C,D)$ in the order $(x,y,z,w)$, the commutator
$[q,h]$ has radical coordinates

$$
\begin{aligned}
R_1&=-xH_0+xH_1+(d_0-d_1)A,\\
R_2&=-yH_1+yH_2+(d_1-d_2)B,\\
R_4&=-zH_0+zH_2-yA+xB+(d_0-d_2)C,
\end{aligned}
$$

and $R_3=-wH_0+wH_3+(d_0-d_3)D$ for $T4a$, respectively
$R_3=wH_2-wH_3+(d_3-d_2)D$ for $T4b$; the outputs are
$(0,1),(1,2),\text{leaf},(0,2)$. Let $M(q)$ be the coefficient matrix of
these four linear functionals of $h$. Then
$\rho(q)=\operatorname{rank}M(q)=8-\dim C_A(q)$.

**Lemma 1 (rank-one locus).** For either poset,
$\{q\in Q:\rho(q)\le1\}=P\cup R$, where $R=Ke_{02}+Z$ and $P$ is
$\operatorname{span}\{e_3+Z,e_{03}+Z\}$ for $T4a$ or
$\operatorname{span}\{e_3+Z,e_{32}+Z\}$ for $T4b$. Hence the linear
bijection $L$ of $Q$ induced by $\varphi$ satisfies $L(P)=P$ and
$L(R)=R$.

*Proof.* Every element of $P$ has only $R_3$ possibly nonzero and every
element of $R$ has only $R_4$ possibly nonzero. Conversely, if
$\rho(q)\le1$ and $R_3\ne0$, then $R_3$ has a private column ($H_3$ or
$D$) that no other row uses, so $R_1=R_2=R_4=0$; this gives $x=y=z=0$ and
$d_0=d_1=d_2$, so $q\in P$. If $R_3=0$, then $w=0$ and $d_0=d_3$
($T4a$) or $d_3=d_2$ ($T4b$). Put $a=d_0-d_1$ and $b=d_1-d_2$. The
$2\times2$ minors $\Delta^{H_0B}_{14}=-x^2$, $\Delta^{H_1A}_{24}=y^2$,
$\Delta^{AB}_{12}=ab$, $\Delta^{AC}_{14}=a(a+b)$ and
$\Delta^{BC}_{24}=b(a+b)$ vanish; over a field this gives $x=y=0$ and
$a=b=0$, so $q\in R$. $\square$

**Diagonal low-rank configuration.** On $T=D/Z(A)$ take the coordinates
$a=d_0-d_1$, $b=d_1-d_2$, and $c=d_0-d_3$ ($T4a$) or $c=d_3-d_2$
($T4b$). Then

$$
\rho=\mathbf 1_{a\ne0}+\mathbf 1_{b\ne0}+\mathbf 1_{a+b\ne0}+\mathbf 1_{c\ne0}.
$$

Thus $T\cap\{\rho\le2\}$ is the union of the four lines
$\ell_0=K(0,0,1)$, $\ell_1=K(1,0,0)$, $\ell_2=K(0,1,0)$,
$\ell_3=K(1,-1,0)$. The line $\ell_0$ is a rank-one line outside the plane
$H=\{c=0\}$; the lines $\ell_1,\ell_2,\ell_3$ are three distinct rank-two
lines in $H$. Also $T\cap R=0$ and $T\cap P=\ell_0$. For
$F=\bar E=L(T)$, $\ell_i'=L(\ell_i)$ and $H'=L(H)$ this gives:
$F\cap\{\rho\le2\}$ is the four lines $\ell_0',\dots,\ell_3'$; $\ell_0'$
is a rank-one line in $P$ and outside $H'$; $\ell_1',\ell_2',\ell_3'$ are
three distinct rank-two lines in $H'$; $F\cap R=0$ and
$F\cap P=\ell_0'$; and $x=0$ on $\ell_0'$.

**Lemma 2.** In either poset:

- if $\rho(q)\le2$, $d_0=d_1$ and $x\ne0$, then
  $q\in U_1=\operatorname{span}\{e_{01}+Z,e_{02}+Z\}$;
- if $\rho(q)\le2$, $d_1=d_2$ and $y\ne0$, then
  $q\in U_2=\operatorname{span}\{e_{12}+Z,e_{02}+Z\}$.

*Proof.* Scale to $x=1$; all $3\times3$ minors vanish. With $d_0=d_1$
the minors $\Delta^{H_0H_1A}_{124}=-y^2$ and
$\Delta^{H_0BC}_{124}=-(d_0-d_2)^2$, together with
$\Delta^{H_0H_1B}_{134}=w$ and $\Delta^{H_0BD}_{134}=d_0-d_3$ for $T4a$
(respectively $\Delta^{H_0H_3B}_{134}=w$ and
$\Delta^{H_0BD}_{134}=d_3-d_2$ for $T4b$), give $y=w=0$ and
$d_0=d_1=d_2=d_3$; so $q\in U_1$. With $d_1=d_2$ and $y=1$ the minors
$\Delta^{H_0H_1B}_{124}=x^2$ and $\Delta^{H_1AC}_{124}=(d_0-d_1)^2$,
together with $\Delta^{H_0H_1A}_{234}=w$ and
$\Delta^{H_1AD}_{234}=d_3-d_0$ for $T4a$ (respectively
$\Delta^{H_1H_2A}_{234}=w$ and $\Delta^{H_1AD}_{234}=d_1-d_3$ for
$T4b$), give $x=w=0$ and all diagonal values equal; so $q\in U_2$. All
identities hold over $\mathbb Z$, so characteristic $2$ is included.
$\square$

**Lemma 3.** Neither non-bridge cover has a bad projection on $F$. The
non-bridge covers are $(0,1)$ and $(1,2)$; the leaf $(0,3)$ for $T4a$ or
$(3,2)$ for $T4b$ is the unique bridge.

*Proof.* Suppose $d_0-d_1=0$ on $F$ and $x$ is not identically zero on
$F$. By Lemma 2 every $q\in F$ with $\rho(q)\le2$ and $x(q)\ne0$ lies in
$U_1$. Since $R\subset U_1$ and every line of $U_1$ other than $R$ has
$x\ne0$, and since $F\cap R=0$, we have $\dim(F\cap U_1)\le1$. Hence at
most one of the four lines $\ell_i'$ contains an element with $x\ne0$.
The line $\ell_0'$ does not, because $x=0$ on $P$. Let
$F_0=\ker(x|_F)$, a plane. If none of $\ell_1',\ell_2',\ell_3'$ has an
element with $x\ne0$, all three lie in $F_0$, so $H'=F_0$ and
$\ell_0'\subset H'$, a contradiction. If exactly one does, the other two
distinct lines lie in $H'\cap F_0$, which is a line because $H'\ne F_0$,
a contradiction. The argument for $y$ and $U_2$ is identical. $\square$

**Lemma 4.** $t_{02}(F)=d_0-d_2$ is not identically zero on $F$.

*Proof.* For every $q\in Q$, $[q,e_{02}]=(d_0-d_2)e_{02}$. If $t_{02}$
vanished on $F$, every element of $F$ would commute with $e_{02}$. Since
$L$ preserves zero commutators and $L(R)=R=Ke_{02}$, every element of
$T$ would commute with $e_{02}$, contradicting $t_{02}(e_0+Z)=1$.
$\square$

**Constructive normalization.** Let $E$ be an abelian $4$-space
containing $Z$ with no bad non-bridge cover projection and
$t_{02}(E)\ne0$; for $E=\varphi(D)$ these hold by Lemmas 3 and 4. At a
cover $c$ the projection of $E$ to the $(t_c,u_c)$-plane has dimension at
most $1$, because $[a,b]_c=t_c(a)u_c(b)-t_c(b)u_c(a)$ and $E$ is
abelian.

Let $\ell$ be the leaf cover. Define $\alpha|_D=0$ and
$\alpha(e_r)=0$ for every radical basis vector except possibly
$e_\ell$. If the projection of $E$ at $\ell$ is the radical line, set
$\alpha(e_\ell)=d_{\rm cut}$, where $d_{\rm cut}$ is the diagonal
idempotent of the cut: $(1,1,1,0)$ for $T4a$ and $(0,0,0,1)$ for
$T4b$. Otherwise set $\alpha=0$. The cut is constant on the endpoints of
every strict relation except $\ell$, and $t_\ell(d_{\rm cut})=1$.
Therefore equations (5)--(9) of Proposition 2.4 hold: (5) is the cut
property, (6)--(7) hold because $\alpha|_D=0$, (8) reads
$0\ne-e_\ell$, and (9) is $\alpha(\delta)=0\ne-\delta$. So $S_\alpha$ is
a bijective strong shift. On the $(t_c,u_c)$-plane at a cover $c$,
$S_\alpha$ keeps $u_c$ and sends $t_c$ to $t_c+C_cu_c$, with $C_c=1$
only at the leaf when the cut shift was used, and $C_c=0$ at the
non-leaf covers by Lemma 3.

Choose $\mu_c$ as follows: $\mu_c=0$ if the projection at $c$ is zero;
$\mu_c=u_0/t_0$ if it is the line of $(t_0,u_0)$ with $t_0\ne0$; and
$\mu_\ell=1$ in the radical-leaf case. Put
$v_0=\delta+\sum_c\mu_ce_c$; it is a unit. Direct convolution gives

$$
t_c(\operatorname{Ad}_{v_0}a)=t_c(a),\qquad
u_c(\operatorname{Ad}_{v_0}a)=u_c(a)-\mu_ct_c(a)
$$

at every cover $c$, because the other entries of $v_0$ do not enter the
interval $[x,y]$. Then $E_2=\operatorname{Ad}_{v_0}S_\alpha(E)$ has all
cover radical coordinates zero. Its only remaining radical coordinate is
$z=u_{02}$, and $t_{02}\ne0$ on $E_2$ because the cut has $d_0=d_2$ and
conjugation keeps diagonal entries. For $a,b\in E_2$ the length-two
commutator is $0=[a,b]_{02}=t_{02}(a)z(b)-t_{02}(b)z(a)$. Hence
$z(a)=\nu t_{02}(a)$ on $E_2$ for some $\nu\in K$. Put
$v_1=\delta+\nu e_{02}$; then
$u_{02}(\operatorname{Ad}_{v_1}a)=u_{02}(a)-\nu t_{02}(a)$, and the
cover coordinates and diagonal entries do not change. So
$\operatorname{Ad}_{v_1}E_2\subseteq D$, and the dimensions give
equality. Thus $\psi=\operatorname{Ad}_{v_1v_0}$ satisfies
$\psi\circ S_\alpha\circ\varphi(D)=D$. This proves the conjecture for
$T4a$ and $T4b$ over every field, including characteristic $2$.

**Height-two normalization criterion.** Let $X$ be a height-two poset
(every non-cover interval has one intermediate point), let $E$ be an
$n$-dimensional abelian subspace containing $Z$. Suppose

- **(H1)** for every non-bridge cover $c$, not both $t_c(E)=0$ and
  $u_c(E)\ne0$;
- **(H2)** for every non-cover pair $(x,v)$, the functional $t_{xv}$ is
  not identically zero on $E$.

Then there are a bijective strong shift $S_\alpha$ and an inner
automorphism $\psi$ with $\psi S_\alpha(E)=D$.

*Proof sketch.* Use the same construction with all covers and all
non-cover pairs at once. Abelianness gives a one-dimensional projection
at each cover; (H1) lets the inner unit remove the non-bridge cover
coordinates, and the cut shifts remove the radical-line bridge
coordinates. Because $X$ has height two, the commutator formula at a
non-cover pair involves only cover coordinates, so after they vanish it
reads $0=t_{xv}(a)u_{xv}(b)-t_{xv}(b)u_{xv}(a)$; by (H2) this gives
$u_{xv}=\nu_{xv}t_{xv}$. Since there is no four-element chain, products
of two non-cover basis elements vanish, and the unit
$v_1=\delta+\sum_{x<v}\nu_{xv}e_{xv}$ removes all non-cover
coordinates. $\square$

**Remaining wall.** For a general height-two poset with $J^2\ne0$, (H1)
and (H2) are unproved over arbitrary fields. For $D9a,D9b,D9c$ the
diagonal rank-$\le2$ locus has only two rank-two lines and no diagonal
rank-one point, so the $T4$ minor argument has no analogue; the
$\mathbb F_3$ plane counts inside the bad-cover hyperplanes are recorded
in `outputs/bd96-d9-lowrank-wall.txt`.

## Exact finite checks

All arithmetic is exact over $\mathbb F_2$ or $\mathbb F_3$. There is no
floating point and no randomization.

| Poset and field | Scope | Exact counts | Outcome |
|---|---|---|---|
| $T_2$, $\mathbb F_2$ | all invertible maps, dim $3$ | 168 invertible; 24 strong; 8 shifts; 2 units | 24/24 normalized |
| $T_2$, $\mathbb F_3$ | all invertible maps, dim $3$ | 11,232 invertible; 864 strong; 108 shifts; 12 units | 864/864 normalized |
| $V$, $\mathbb F_2$ | all strong maps, dim $5$ | 1,152 strong; 64 shifts; 4 units | 1,152/1,152 normalized |
| $V$, $\mathbb F_3$ | structured census, dim $5$ | 186,624 maps | 186,624/186,624 normalized |
| $T_3$, $\mathbb F_2$ | all spectrum candidates, dim $6$ | 23 abelian self-centralizing; 8 candidates; 32 shifts; 8 units | 0 blocked |
| $T_3$, $\mathbb F_3$ | all spectrum candidates, dim $6$ | 58 abelian self-centralizing; 27 candidates; 486 shifts; 216 units | 0 blocked |
| crown $K_{2,2}$, $\mathbb F_2$ | strong quotient maps on $Q$ | 384 maps | 384/384 normalized |
| crown $K_{2,2}$, $\mathbb F_2$ | all spectrum candidates, dim $8$ | 103 abelian; 72 self-centralizing; 16 candidates; 128 shifts; 16 units | 0 blocked |
| four points, dim $7$, $\mathbb F_2$ | 32 labeled connected posets | 864 candidates | 0 blocked |
| four points, dim $8$, $\mathbb F_2$ | 54 labeled connected posets | 1,248 candidates | 0 blocked |
| four points, dim $9$, $\mathbb F_2$ | 36 labeled connected posets | 1,152 candidates | 0 blocked |
| four points, dim $10$, $\mathbb F_2$ | 24 labeled connected posets | 1,536 candidates | 0 blocked |
| $T4a$, $\mathbb F_3$ | all spectrum candidates, dim $8$ | 232 abelian; 108 candidates; 26,244 shifts; 1,296 units; 81 inner conjugates | 108/108 normalized; 0 blocked |
| $T4b$, $\mathbb F_3$ | all spectrum candidates, dim $8$ | 232 abelian; 108 candidates; 26,244 shifts; 1,296 units; 81 inner conjugates | 108/108 normalized; 0 blocked |
| $T4a$, $\mathbb F_2$ | centred scan, dim $8$ | 69 abelian containing $Z$; 24 candidates | 24/24 normalized; 0 blocked |
| $T4b$, $\mathbb F_2$ | centred scan, dim $8$ | 69 abelian containing $Z$; 24 candidates | 24/24 normalized; 0 blocked |
| $D9a$, $\mathbb F_3$ | all spectrum candidates, dim $9$ | 877 abelian containing $Z$; 837 self-centralizing; 243 candidates; 13,122 shifts; 3,888 units; 243 inner conjugates | 243/243 normalized; 0 blocked |
| $D9b$, $\mathbb F_3$ | all spectrum candidates, dim $9$ | 868 abelian containing $Z$; 868 self-centralizing; 243 candidates; 13,122 shifts; 3,888 units; 243 inner conjugates | 243/243 normalized; 0 blocked |
| $D9c$, $\mathbb F_3$ | all spectrum candidates, dim $9$ | 877 abelian containing $Z$; 837 self-centralizing; 243 candidates; 13,122 shifts; 3,888 units; 243 inner conjugates | 243/243 normalized; 0 blocked |

For $D9a,D9b,D9c$ over $\mathbb F_3$ the 243 spectrum candidates equal the
243 inner conjugates of $D$, so each candidate normalizes with the identity
shift; `outputs/bd96-f3-D9a.json` and the sibling files store the candidate
spaces, the witnesses and the conjugating units. For $T4a,T4b$ over
$\mathbb F_3$, 81 of the 108 candidates are inner conjugates of $D$ and the
other 27 normalize by the constructive height-two normalizer of
`height_two_checks.py`. The height-two checks also verify the symbolic
minors of Lemmas 1--2 and the rank identity over all quotient elements of
$T4a,T4b$ over $\mathbb F_2$ and $\mathbb F_3$.

A connected four-point poset has at least three strict relations, so its
incidence algebra has dimension at least $7$. There are 146 labeled connected
posets on four points, in 10 isomorphism classes: 32 of dimension 7, 54 of
dimension 8, 36 of dimension 9 and 24 of dimension 10.

A **spectrum candidate** is an abelian $n$-dimensional self-centralizing
subspace $E$ whose multiset of centralizer dimensions equals that of $D$. The
spectrum scans test whether some bijective strong shift maps $E$ to an inner
conjugate of $D$. A candidate is **blocked** when no such shift exists. The
$T_2$, $V$ and crown quotient rows enumerate actual strong maps.

## Nonlinear maps over finite fields

For a finite field, the condition that $\varphi$ is not assumed additive can
also be tested. Let $S=\varphi(D)$. A bijective strong map sends maximal
commuting subsets to maximal commuting subsets. Since $D$ is maximal
commuting, $S$ is maximal commuting. Then $C_A(S)=S$, so $S$ is a subspace.
Also $|S|=|D|=|K|^n$, hence $\dim S=n$. Over $\mathbb F_2$ this was checked
exactly:

- $T_2$: 96 commuting-graph automorphisms, 72 of them nonlinear; all 96
  normalize to $D$.
- $V$: all 9 possible image spaces normalize to $D$. The commuting-graph
  automorphism group has order $72\cdot 2^{16}=4{,}718{,}592$.
- All ten connected four-point isomorphism types over $\mathbb F_2$: the
  orbits of $D$ under the commuting-graph automorphism group have sizes
  $27,27,27,24,24,16,32,32,32,64$. There are 305 image spaces in total, and
  all normalize to $D$.

Linearity is not a consequence of the strong condition. For example, any
permutation of the centre $K\delta$ that is the identity off the centre is a
bijective strong preserver when $|K|\ge2$. A field automorphism applied
entrywise is also a semilinear strong preserver. These maps still preserve
$D$.

## Characteristic-two note on Example 3.41

The source's Example 3.41 uses the shift
$\alpha(e_1)=\alpha(e_{12})=-\alpha(e_2)=e_1$. Over a field of
characteristic $2$, $[\alpha(e_1),e_{12}]=e_{12}=-e_{12}$, so condition (8)
fails. The replacement $\alpha(e_1)=\alpha(e_2)=0$, $\alpha(e_{12})=e_1$
satisfies (5)--(9) in every characteristic. With conjugation by
$\delta+e_{12}$ it normalizes Example 3.41. Thus Example 3.41 does not give a
characteristic-two counterexample.

## Reproduction

Dependencies: Python 3 (standard library only) and `sha256sum`.

The core command runs in about 3.5 minutes:

```bash
bash run_checks.sh
```

It verifies the checksums, re-runs the $T_2$, $V$, height-one, $T_3$, crown
and nonlinear checks, and compares each output with the stored file.

The height-two command re-runs the part-2 checks (about 20 minutes):

```bash
bash run_height_two.sh
```

It verifies the checksums, re-runs the $D9a$--$D9c$ $\mathbb F_3$ census,
the symbolic and finite height-two checks, the D9 low-rank wall and the
$T4a,T4b$ $\mathbb F_3$ scans, and compares each output with the stored
file. It prints `ALL BD96 HEIGHT-TWO CHECKS PASSED`.

The full command re-runs every check (about 35--60 minutes):

```bash
bash run_full.sh
```

The original Open Math OS script `research/bd96/all4_f2_full_graph_autos.py`
uses the external graph program `dreadnaut` to find quotient-graph
automorphisms. The script `verify_orbits.py` replaces that step with the
pure-Python color-refinement enumerator `aut_enum.py`. It returns the same
group orders and orbits as the recorded output.

## Sources

- É. Z. Fornaroli, M. Khrypchenko, E. A. Santulo Jr., *Commutativity
  preservers of incidence algebras*, arXiv:2207.10713v1 (2022), Proposition
  2.4 and the conjecture on p. 19. A 2024 journal version exists
  (DOI 10.1007/s10468-024-10265-x); this folder uses the preprint.
- L. W. Marcoux, A. R. Sourour, *Commutativity preserving linear maps and Lie
  automorphisms of triangular matrix algebras*, Linear Algebra Appl. 288
  (1999), 89--104, Theorem 4 (read in full).
