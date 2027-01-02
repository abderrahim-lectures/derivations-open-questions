# A uniform Peirce lemma (all fields, all characteristics)

Let $A$ be unital, let $e,f=1-e$ be complementary idempotents, and put

$$B=eAe,\quad C=fAf,\quad M=eAf,\quad N=fAe.$$

Assume that both corner algebras have their commutators in the spans of
their square-zero elements. If $A$ is triangular for this decomposition
($M=0$ or $N=0$), or if one of the four spaces $B,C,M,N$ has dimension $1$,
then

$$C(A)\subseteq\operatorname{span}S(A).$$

The hypothesis $\dim C=1$ or $\dim N=1$ is covered after passing to the
opposite algebra.

## The two-line certificate

For $u\in M,v\in N$, write $p=uv,q=vu$. Associativity gives
$pu=uq$ and $vp=qv$. If, in addition, there is $t\in k$ with

$$p^2=tp,\qquad q^2=tq,\qquad pu=uq=tu,$$

then $s=p-q+u-tv$ is square-zero:

$$s^2=tp+tq-tp-tq+(tu-tu)+t(qv-vp)=0.$$

Since $M,N\subseteq S(A)$, this yields

$$[u,v]=p-q=s-u+tv\in\operatorname{span}S(A). \tag{$*$}$$

## One-dimensional off-diagonal: $\dim M=1$

Choose a basis $u$ of $M$. There are characters $\lambda:B\to k$ and
$\mu:C\to k$ with $bu=\lambda(b)u$ and $uc=\mu(c)u$. For any $v\in N$, put
$p=uv,q=vu$. From $pu=uq$, define

$$t:=\lambda(p)=\mu(q).$$

Then $pu=uq=tu$, $vp=qv$, and associativity directly gives

$$p^2=uqv=tuv=tp,\qquad q^2=vpu=tvu=tq.$$

Thus ($*$) applies. No dimension restriction on $B,C,N$ is needed. The case
$\dim N=1$ follows in the opposite algebra.

## One-dimensional corner: $\dim B=1$

Here $B=ke$. For arbitrary $u\in M,v\in N$, write $p=uv=te$. Then
$p^2=tp$, $pu=tu$, and $vp=tv$. Associativity gives $uq=pu=tu$,
$qv=vp=tv$, and

$$q^2=vpu=tvu=tq.$$

Thus ($*$) again applies. The case $\dim C=1$ follows in the opposite
algebra.

## Finishing the commutator calculation

The spans of square-zero elements in $B$ and $C$ embed in
$\operatorname{span}S(A)$, and $M,N\subseteq S(A)$. If $M=0$ or $N=0$, a
commutator is triangular, with diagonal corner commutators and an
off-diagonal component in $M$ or $N$; hence it belongs to the required
span.

If both are nonzero, expand a general commutator in the Peirce basis. The
corner terms are covered by hypothesis, terms involving a corner and an
off-diagonal space lie in $M\cup N$, and the only remaining terms are of
the form $[u,v]$ with $u\in M,v\in N$. Under any of the dimension-one
hypotheses, these are covered by ($*$). This proves the theorem. $\square$

## Consequence for small total dimensions

Suppose $b+c+m+n=8$ and $b,c,m,n>0$. If any block has dimension $1$, the
lemma applies. Otherwise all four dimensions are at least $2$, so their
sum is at least $8$, forcing

$$(b,c,m,n)=(2,2,2,2).$$

Thus, provided all smaller unital corners have the span property, the
**only** bidirectional dimension-$8$ Peirce pattern not covered by the
uniform lemma is $(2,2,2,2)$. All smaller bidirectional patterns are
covered completely.
