# Self-reading of the clean proof

Kind: `self` (the writer's reading, not an independent model check).

## Statement and hypotheses

- Theorem A quantifies over every field, every vector space, and every subspace of codimension at most two. The arbitrary-dimensional case is reduced by finite support to finite-dimensional $V$; no dual of an infinite-dimensional space is used.
- Theorem B assumes exactly $\dim_F[L,L]\le2$. Surjectivity of the bracket map onto $[L,L]$ gives the codimension hypothesis. The wedge criterion is used with the correct decomposable kernel, not the tensor kernel.
- Characteristic two is not excluded. The Plücker quadric is split with nondegenerate polar form in every characteristic, and all hyperbolic completions divide only by a polar value normalized to one.

## Case coverage

1. $\dim V\le3$: explicit decomposability.
2. $\dim V=4$: Q1/Q2 and the Plücker factorization.
3. $\dim V\ge5$: induction, with hyperplane restrictions handled by the $(n-1)$ case and star restrictions handled directly because all their elements are decomposable.
4. Dual obstruction: $r=\dim H^\circ$ may be $0,1,2$; the dimension bound for every restriction is $r+(2-r)=2$.
5. Covector fibre: dimensions three and two are separately ruled out, leaving exactly one by incidence (II).
6. Point fibre: dimensions three and two are separately ruled out, leaving exactly one by incidence (I).
7. Final cover: both alternatives $(c_1,c_2)=0$ and $(c_1,c_2)\ne0$ are included. The union-of-two-proper-subspaces argument includes finite fields, including $\mathbb F_2$.
8. Sharpness: the seven-dimensional algebra and an arbitrary abelian direct summand, finite or infinite, are covered by the same certificate.

## Steps specifically rechecked

- In A.4, the first two contraction vectors are independent because their images modulo $F\lambda$ are the independent covectors $\beta_1,\beta_2$. Projection from $V$ to $\ker\lambda$ along $Fe_0$ leaves $\iota_u\gamma$ unchanged, since $e_0$ is in the radical of $\gamma$; hence the contraction image on $\ker\lambda$ has rank at least two. The support of a nonzero two-form is its contraction image, giving $\gamma\in\Lambda^2S$.
- In A.5, after normalizing $c_3=1$, comparison in $\Lambda^3C\oplus(\lambda\wedge\Lambda^2C)$ gives exactly $c_1\gamma_1+c_2\gamma_2+\gamma_3=\theta\wedge\beta$. At $\theta=0$, $\gamma_3$ lies in the span of $\gamma_1,\gamma_2$, so the change of third basis vector is legitimate. The map $\theta\mapsto\theta\wedge\beta$ has one-dimensional kernel $F\beta$ and image dimension $n-2$.
- In A.6, $\beta_1,\beta_2$ are independent: a dependence would put a nontrivial combination of $\alpha_1,\alpha_2$ in $L\cap\Lambda^2C_1=F\gamma$, contradicting basis independence. The component decomposition uses $\lambda_1\notin C_1$.
- In Q2, when $u$ is in the polar radical of $H$, quotient dimensions are $5-1=4$ for $u^\perp/Fu$ and $4-1=3$ for $H/Fu$ in the codimension-two case. Lifts are corrected by multiples of $u$, which preserve the polar pairing.

## External results

Only the standard wedge criterion is cited for the zpd deduction. Menet's preprint is prior art for the general exterior-degree theorem, but no unproved statement from it is invoked: Appendix A supplies the complete degree-two proof. No classification or literature-novelty claim is made beyond the stated BD-35 contribution.

## Verdict

No gap found in this reading. The independent-model stage is not run inside this member task; the swarm reviewer remains the independent check.
