# Nonlocal unital dimension 7: complete Peirce exclusion

## Main structural theorem

Let $k$ be an algebraically closed field, and assume the dimension-$6$
unital exclusion (proved by combining `peirce_nonlocal_dim6.md` with m11's
split-local lemma, attributed below). Then every **nonlocal unital**
$k$-algebra $A$ of dimension $7$ satisfies

$$C(A)\subseteq\operatorname{span}S(A).$$

Together with m12's split-local dimension-$7$ filtration lemma, this says
that there is no unital dimension-$7$ algebra with $N(A)=\infty$ over an
algebraically closed field. All arguments below are characteristic-free.

## 1. The weak scalar-cycle certificate

Let $e,f=1-e$ be nontrivial complementary idempotents and write

$$B=eAe,\quad C=fAf,\quad M=eAf,\quad N=fAe.$$

For $u\in M,v\in N$, put $p=uv\in B,q=vu\in C$. Associativity gives

$$pu=uq,\qquad vp=qv. \tag{1}$$

**Weak scalar-cycle lemma.** If there is $t\in k$ such that

$$p^2=tp,\qquad q^2=tq,\qquad pu=uq=tu, \tag{2}$$

then

$$s=p-q+u-tv\in S(A).$$

Consequently, since $M,N\subseteq S(A)$,

$$[u,v]=p-q=s-u+tv\in\operatorname{span}S(A). \tag{3}$$

Indeed, Peirce orthogonality and (1)--(2) give

$$\begin{aligned}
s^2&=p^2+q^2-tuv-tvu+(pu-uq)+t(qv-vp)\\
&=tp+tq-tp-tq=0.
\end{aligned}$$

Notice that (2) does **not** require $vp$ or $qv$ to be a scalar multiple
of $v$; their equality in (1) suffices.

## 2. Three relations patterns

### Pattern A: a scalar corner, $\dim B=1$ (or $\dim C=1$)

Suppose $B=ke$. For arbitrary $u\in M,v\in N$, write $p=uv=te$. Then

$$p^2=tp,\quad pu=tu,\quad vp=tv.$$

Using (1), $uq=pu=tu$ and $qv=vp=tv$. Also

$$q^2=v(uv)u=vpu=tq.$$

Thus (2) holds. If instead $C=kf$, pass to the opposite algebra; this
preserves $S$ and $\operatorname{span}S$ and negates commutators.

### Pattern B: $\dim M=\dim N=1$

Choose bases $u,v$ and define characters $\lambda,\nu:B\to k$ and
$\mu,\rho:C\to k$ by

$$bu=\lambda(b)u,\quad vb=\nu(b)v,\quad
uc=\mu(c)u,\quad cv=\rho(c)v.$$

Equation (1) gives scalars $\alpha,\beta$ with

$$\alpha=\lambda(p)=\mu(q),\qquad \beta=\nu(p)=\rho(q),$$

and direct expansion gives $p^2=\alpha p$, $q^2=\beta q$. If $p=0$ or
$q=0$, then $\alpha=\beta=0$. If both are nonzero, associativity yields

$$\lambda(b)q=v(bu)=(vb)u=\nu(b)q,$$

$$\mu(c)p=(uc)v=u(cv)=\rho(c)p$$

for all $b\in B,c\in C$. Hence $\lambda=\nu$, so
$\alpha=\lambda(p)=\nu(p)=\beta$. Put $t=\alpha=\beta$. Then
$pu=uq=tu$, $vp=qv=tv$, and (2) holds.

### Pattern C: $\dim M=1$ and $\dim C=2$

Write $M=ku$. The actions on $M$ give characters $\lambda:B\to k$ and
$\mu:C\to k$. For arbitrary $v\in N$, again put $p=uv,q=vu$. From (1),
there is $t\in k$ with

$$t=\lambda(p)=\mu(q),\qquad pu=uq=tu,\qquad vp=qv.$$

Also $p^2=uqv=\mu(q)p=tp$, and therefore

$$q^3=v p^2 u=t vpu=tq^2. \tag{4}$$

We now use a small exact lemma about the corner $C$.

**Two-dimensional corner lemma.** Let $C$ be unital of dimension $2$,
let $\mu:C\to k$ be a unital character, and suppose $\mu(q)=t$ and
$q^3=tq^2$. Then $q^2=tq$.

*Proof.* Put $w=q-t1_C$. Since $\mu(w)=0$ and $\ker\mu$ has dimension
$1$, $w^2=\nu w$ for some $\nu\in k$. Direct expansion gives

$$q^2-tq=(t+\nu)w,$$

and hence

$$0=q(q^2-tq)=(t+\nu)(tw+w^2)=(t+\nu)^2w.$$

Either $w=0$ or $t+\nu=0$; in both cases $q^2-tq=0$. $\square$

Thus Pattern C also supplies all the relations in (2).

## 3. Exhaustion at dimension 7

Choose a nontrivial idempotent $e$ in the nonlocal algebra $A$ and put

$$b=\dim B,\ c=\dim C,\ m=\dim M,\ n=\dim N,
\qquad b+c+m+n=7.$$

The corner algebras are unital of smaller dimension. By the dimension-at-
most-$6$ exclusion, all their commutators lie in their spans of square-zero
elements, which embed in $\operatorname{span}S(A)$.

If $m=0$ or $n=0$, $A$ is triangular (or a direct product when both vanish).
Every commutator is then a sum of corner commutators and an element of the
square-zero off-diagonal space, so it lies in $\operatorname{span}S(A)$.

Now let $m,n>0$. It remains only to handle the bidirectional commutators
$[u,v]$, since all other off-diagonal commutator components lie in
$M\cup N\subseteq S(A)$.

* If $b=1$ or $c=1$, Pattern A applies.
* If $m=n=1$, Pattern B applies.
* Otherwise $b,c\ge2$ and $m+n\ge3$. Since $b+c+m+n=7$, the only
  possibilities are $(b,c,m,n)=(2,2,1,2)$ and $(2,2,2,1)$. The first is
  Pattern C; the second reduces to it in the opposite algebra.

Therefore every $[u,v]$ lies in $\operatorname{span}S(A)$ by (3), proving
the main theorem. $\square$

## Combined dimension-7 conclusion

The hypothesis that every unital algebra of dimension at most $6$ has
finite $N$ is established as follows:

* dimensions at most $5$: part-2 structural theorem;
* nonlocal dimension $6$: `peirce_nonlocal_dim6.md` in this directory;
* local dimension $6$: m11's arbitrary-field split-local proof, copied as
  `local_dim6_split_by_m11.md` and checked before use.

For local dimension $7$, m12's filtration argument excludes all four
possible nilpotent radical profiles over an algebraically closed field;
his proof is copied as `local_filtration_by_m12.md`. It uses the
no-dimension-$6$ result for the two-generation reduction. Combining that
local result with the nonlocal theorem above yields:

> **No unital algebra of dimension $7$ over an algebraically closed field
> has $N=\infty$, in any characteristic.**

By unitization, there is also no nonunital (in particular no strictly
nonunital) dimension-$6$ algebra with $N=\infty$ over such a field. Hence
the current bounds become **unital minimum at least $8$** and **strictly
nonunital minimum at least $7$**, with the previous upper bounds $10$ and
$9$ respectively.
