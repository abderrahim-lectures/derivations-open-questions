# Nonlocal unital dimension 6: a character-free Peirce exclusion

## Result

**Theorem.** Let $k$ be a field such that every unital $k$-algebra of
dimension at most $5$ has all its commutators in the linear span of its
square-zero elements. (This includes every algebraically closed field by the
part-2 lower-bound theorem.) If $A$ is a **unital, nonlocal** $k$-algebra of
dimension $6$, then

$$C(A)\subseteq\operatorname{span}_k S(A).$$

Thus a dimension-$6$ counterexample over an algebraically closed field, if
one exists, must be local. No character on $A$ is assumed, and the argument
is valid in every characteristic.

The proof below uses only associativity and Peirce multiplication. In
particular, it does not use the old dimension-$6$ character lemma or any SAT
computation.

## 1. A square-zero certificate for a cyclic pair

Consider orthogonal complementary idempotents $e,f$ and the Peirce spaces

$$B=eAe,\quad C=fAf,\quad M=eAf,\quad N=fAe.$$

For $u\in M$ and $v\in N$, put $p=uv\in B$ and $q=vu\in C$.
Associativity always gives

$$pu=uq,\qquad vp=qv. \tag{1}$$

**Scalar-cycle lemma.** Suppose that for some $t\in k$ the stronger
relations

$$p^2=tp,\quad q^2=tq,\quad
pu=uq=tu,\quad vp=qv=tv \tag{2}$$

hold. Then

$$s_{u,v}:=p-q+u-tv$$

is square-zero, and consequently

$$[u,v]=p-q=s_{u,v}-u+tv\in\operatorname{span}S(A). \tag{3}$$

*Proof.* All products not dictated by the Peirce rules vanish: in
particular $pq=qp=0$, $p$ does not multiply $v$ on the left, $q$ does not
multiply $u$ on the left, $Mp=0$, and $Nq=0$. Expanding with (2) gives

$$\begin{aligned}
s_{u,v}^2
&=p^2+q^2-tuv-tvu
  +(pu-uq)+t(qv-vp)\\
&=tp+tq-tp-tq+(tu-tu)+t(tv-tv)=0.
\end{aligned}$$

Finally $u,v\in S(A)$ because $M^2=N^2=0$, so $tv\in S(A)$ as well. This
proves (3). The certificate needs no square root and has no characteristic
restriction. $\square$

The rest of the proof verifies (2) in every dimension-$6$ bidirectional
Peirce pattern.

## 2. Four ways to obtain the scalar-cycle relations

### Type I: $\dim M=\dim N=1$

Choose bases $u,v$ of $M,N$. The one-dimensional corner actions are
characters $\lambda,\nu:B\to k$ and $\mu,\rho:C\to k$ defined by

$$bu=\lambda(b)u,\quad vb=\nu(b)v,\quad
uc=\mu(c)u,\quad cv=\rho(c)v.$$

By (1), there are $\alpha,\beta\in k$ such that

$$\alpha=\lambda(p)=\mu(q),\qquad \beta=\nu(p)=\rho(q).$$

Also

$$p^2=uqv=\mu(q)p=\alpha p,\qquad
q^2=vpu=\nu(p)q=\beta q.$$

If $p=0$, then $\alpha=\beta=0$; if $q=0$, likewise $\alpha=\beta=0$.
If both are nonzero, associativity gives, for every $b\in B$ and $c\in C$,

$$\lambda(b)q=v(bu)=(vb)u=\nu(b)q,$$

$$\mu(c)p=(uc)v=u(cv)=\rho(c)p.$$

Hence $\lambda=\nu$ and $\mu=\rho$, so
$\beta=\nu(p)=\lambda(p)=\alpha$. Put $t=\alpha=\beta$ in every case.
The relations (2) now follow directly from the displayed character actions.

### Type II: $\dim B=\dim C=1$

Here $B=ke$, $C=kf$. For arbitrary $u\in M,v\in N$, write $p=ae$ and
$q=bf$. If $u\ne0$, the first identity in (1) gives $au=bu$, hence $a=b$.
If $u=0$, then $p=q=0$ and we take $a=b=0$. Put $t=a=b$. Since $e,f$ are
the respective corner identities, all relations in (2) are immediate.

### Type III: $\dim B=\dim M=1$

Here $B=ke$, and $M=ku$ for a fixed $u$. The right action of $C$ on $M$ is
a character $\mu:C\to k$, $uc=\mu(c)u$. For arbitrary $v\in N$, write

$$p=uv=te,\qquad q=vu.$$

From $pu=uq$ we get $\mu(q)=t$, while $vp=qv$ gives $qv=tv$.
Furthermore $p^2=tp$ and

$$q^2=v(uv)u=vpu=tq.$$

Thus $pu=tu$, $uq=\mu(q)u=tu$, $vp=tv$, and $qv=tv$, proving (2).

### Type IV: $\dim B=\dim N=1$

Here $B=ke$, and $N=kv$ for a fixed $v$. The left action of $C$ on $N$ is
a character $\rho:C\to k$, $cv=\rho(c)v$. For arbitrary $u\in M$, write

$$p=uv=te,\qquad q=vu.$$

From $vp=qv$ we get $\rho(q)=t$, while $pu=uq$ gives $uq=tu$.
Again $p^2=tp$ and $q^2=vpu=tq$, so all relations in (2) hold.

Types III and IV do not require any hypothesis on $\dim C$.

## 3. Exhaustion of the nonlocal dimension-$6$ cases

Since $A$ is nonlocal, choose a nontrivial idempotent $e$ and put $f=1-e$.
Write

$$b=\dim B\ge1,\quad c=\dim C\ge1,\quad m=\dim M,\quad n=\dim N,
\qquad b+c+m+n=6.$$

Both corners are unital of dimension at most $5$, so by the hypothesis on
$k$ their commutators lie in the spans of their square-zero elements.
Those spans embed in $\operatorname{span}S(A)$. Also
$M,N\subseteq S(A)$.

If $n=0$, then $A$ is block triangular. A commutator has diagonal entries
$[b_1,b_2]$ and $[c_1,c_2]$ and its off-diagonal entry lies in $M$, so it
is in $\operatorname{span}S(A)$. The case $m=0$ is analogous, and
$m=n=0$ is the direct-product case.

Now suppose $m,n>0$. There are exactly ten ordered positive quadruples
$(b,c,m,n)$ with sum $6$:

$$\begin{gathered}
(3,1,1,1),(2,2,1,1),(1,3,1,1),\\
(1,1,1,3),(1,1,2,2),(1,1,3,1),\\
(1,2,1,2),(1,2,2,1),(2,1,2,1),(2,1,1,2).
\end{gathered}$$

The first three are Type I, the next three are Type II, and
$(1,2,1,2),(1,2,2,1)$ are Types III and IV respectively. Passing to the
opposite algebra preserves $S$ and $\operatorname{span}S$, negates
commutators, and sends $(b,c,m,n)$ to $(c,b,n,m)$; hence the final two
patterns reduce to the preceding two.

For a general commutator in the bidirectional case, all terms within a
corner are handled by the corner bound, all terms involving $B$ or $C$
and one off-diagonal space lie in $M\cup N$, and the remaining terms are
sums of terms $[u,v]$ with $u\in M,v\in N$. Types I--IV and the
scalar-cycle lemma put every such $[u,v]$ in $\operatorname{span}S(A)$.
Therefore $C(A)\subseteq\operatorname{span}S(A)$, as claimed. $\square$

## Consequence for BD-41 part 4

Over an algebraically closed field, the part-2 theorem supplies the corner
bound through dimension $5$. Hence every nonlocal unital algebra of
dimension $6$ has finite $N$ in the BD-41 sense. Combined with the part-2
filtration reduction, a unital dimension-$6$ example can only be split
local with radical dimension $5$ and Hilbert profile $(2,1,1,1)$. This is
a structural reduction, not a solution of that remaining local profile.
