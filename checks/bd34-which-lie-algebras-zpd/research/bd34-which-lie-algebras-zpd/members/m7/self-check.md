# Self-reading audit of `proof.md`

Kind: self (the same model that wrote the proof).

- **Statement and quantifiers:** Theorem 1 applies over every field and permits arbitrary dimensions of $L$ and $Z$. It assumes precisely that commuting elements of the quotient $L$ are dependent. Theorem 5 restricts to characteristic zero and finite-dimensional $Z$; Corollary 6 restricts to characteristic zero. No positive-characteristic Witt claim is made.
- **Commuting-pair cases:** If either quotient component is zero, the wedge is central immediately. If both are nonzero, dependence gives $y=\lambda x$; the expansion in Theorem 1 uses $(x,u)\wedge(\lambda x,v)=(x,u)\wedge(0,v-\lambda u)$, so every commuting wedge lies in $Z\wedge\widehat L$. The reverse inclusion follows because every central element commutes with every element.
- **Kernel decomposition:** The section gives the direct sum $\Lambda^2\widehat L=\Lambda^2L\oplus(L\wedge Z)\oplus\Lambda^2Z$. The bracket kills the last two summands and is $(B_L,\omega)$ on the first. Hence both displayed formulas for $M'$ hold; no assumption that $\omega$ is surjective or that $B_L$ is surjective is used.
- **Zero central kernel:** If $Z=0$, the criterion reduces to zpd $\Leftrightarrow D_L=0$. The Witt application remains valid and recovers the base non-zpd statement.
- **Injective edge case:** If $D_L=0$, the zero map on $D_L$ is injective into every $Z$, so every central extension is zpd. This is exactly Corollary 2, not an assertion that $B_L$ is surjective in general.
- **Witt commuting argument:** For $f,g\neq0$, $fg'-f'g=0$ implies $(g/f)'=0$. The lowest-terms proof that $F(t)'=F$ uses characteristic zero essentially. Zero $f$ or $g$ is handled separately. The same argument applies to polynomial derivations.
- **Independent Witt kernel family:** $B(\eta_r)=((2-r)(-r)+r(2-r))e_r=0$. For $r\geq3$, $2-r\neq0$ in characteristic zero, and $e_0\wedge e_r$ is unique to $\eta_r$. All indices are admissible for $W^+$.
- **Virasoro certificate:** Both index sums in $\eta$ are $4$, so central terms vanish. The $W$-components give $2(-2e_4)-(-4e_4)=0$. The coordinate form vanishes on $c\wedge W=\operatorname{span}K'$ and has value $2\neq0$ on $\eta$.
- **Overclaim check:** The proof does not infer non-zpd from $H^2$, does not claim that central extensions never preserve zpd, and does not claim that the displayed $\eta_r$ form a basis of the whole kernel. It only claims that they are independent.

No logical gap was found in this reading. This is not an independent-model check; swarm review remains external to this file.
