# Exact recomputation

Kind: `compute`.

Command: `python3 verify.py` (also piped to `checks/recompute.out`). Exit status after correction: 0.

Covered:
- exact expansion of the decomposable Plücker identity;
- all six coefficients of the four-dimensional factorization;
- determinant $-1$ of the six-dimensional split-hyperbolic polar Gram matrix;
- reduction of the sharpness form to $-a_{14}^2$ on the commuting locus;
- bracket zero and value one for the kernel witness;
- exhaustive ordered-pair checks over $\mathbb F_2,\mathbb F_3,\mathbb F_5$, respectively $64,513,6625$ commuting pairs, all with $\varphi=0$.

The first run exposed a checker substitution error: $a_{24},a_{34}$ had not been set to zero in the test expression. That script error was corrected; it did not affect the proof. The final output is in `checks/recompute.out`.

Not covered by computation: the infinite-dimensional and arbitrary-field proof steps. They are proved symbolically in Appendix A, not inferred from finite-field evidence. No floating point or randomized test was used.
