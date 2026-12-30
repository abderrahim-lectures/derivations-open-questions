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
3. In particular, all connected posets on at most three points are settled.
4. **General obstruction.** If $c=(x,y)$ is a non-bridge cover and the
   subspace $E=\varphi(D)$ satisfies $t_c(E)=0$ and $u_c(E)\ne0$, then no
   shift and inner automorphism normalizes $E$. Here
   $t_c(a)=a_{xx}-a_{yy}$ and $u_c(a)=a_{xy}$.
5. **Finite checks.** Exact censuses over $\mathbb F_2$ and $\mathbb F_3$
   through four points found no counterexample. The general conjecture stays
   open.

The rest of this file gives the complete proof of statements 1, 2 and 4.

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

The full command re-runs the heavy scans too (about 20--40 minutes):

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
