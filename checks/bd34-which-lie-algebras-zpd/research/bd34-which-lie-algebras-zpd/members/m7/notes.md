# Work notes

1. The target is the equality $\operatorname{span}K'=M'$, not merely a numerical experiment or a cohomology calculation. The base algebra may be infinite-dimensional. A complete result must handle arbitrary central extensions in the stated class and give a functional/wedge certificate for Virasoro.

2. If commuting elements of $L$ are dependent and $\widehat L=L\oplus Z$ is a central extension with cocycle $\omega$, a direct expansion proves $\operatorname{span}K'_{\widehat L}=Z\wedge\widehat L$ and $M'_{\widehat L}=(Z\wedge\widehat L)\oplus\ker(\omega|_{D_L})$. Thus $\widehat L$ is zpd exactly when $\omega|_{D_L}$ is injective. See `proof.md`, Theorem 1.

3. Over characteristic-zero fields, commuting Witt derivations are dependent by the rational Wronskian argument. The wedges $\eta_r=(2-r)e_0\wedge e_r+r e_1\wedge e_{r-1}$ for $r\geq3$ are independent and have zero bracket. Therefore every central extension of $W$ or $W^+$ with finite-dimensional central kernel is non-zpd. For Virasoro, $\eta=2e_1\wedge e_3-e_0\wedge e_4$ and the coordinate form on $e_1\wedge e_3$ give an exact certificate. See `proof.md`, Sections 3–5, and `verify.py`.

4. Positive characteristic remains outside the Witt application: the formal derivative has nonconstant kernel and integer coefficients can vanish. Infinite-dimensional central kernels require analysis of injectivity of $\omega|_{D_L}$ rather than a dimension obstruction. No claim is made for these cases.
