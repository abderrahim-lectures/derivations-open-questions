# Exact recomputation record

All commands were run from `.ultramath/smycr318z/m10/` and exited with status 0.

## Production census and certificates

Command:

```bash
python3 work/zad_classification.py
```

Output: `work/zad_classification.out`.

It enumerated all 40 ordered action-matrix pairs over $\mathbf F_2$ and all 153 over $\mathbf F_3$, computed $\dim M_V$ and $\dim\operatorname{span}K_V$ by exact integer row reduction modulo the prime, and matched every result to the proved normal-form criterion. It checked the nilpotent $a=2$ certificate on all 513 commuting ordered pairs over $\mathbf F_3$ and the invertible certificate on all 64 commuting ordered pairs over $\mathbf F_2$. Final line: `ALL EXACT CHECKS PASSED`.

## Independent membership recomputation

Command:

```bash
python3 checks/recompute.py
```

Output: `checks/recompute.out`.

This second implementation does not import the first and does not use row reduction. It constructs $M_V$ as a finite set and computes $\operatorname{span}K_V$ by closure under scalar multiplication and addition. It independently passed all 193 matrix pairs and all counts. It checked 513 commuting ordered pairs for the normalized $a=2$ example, 513 for the original-coordinate ageing algebra over $\mathbf F_3$, and 64 for the invertible $\mathbf F_2$ example. Final line: `INDEPENDENT EXACT RECOMPUTATION PASSED`.

## Nondegenerate characteristic-two certificate over $\mathbf F_4$

Command:

```bash
python3 checks/f4_certificate.py
```

Output: `checks/f4_certificate.out`.

Using the exact multiplication table of $\mathbf F_4=\mathbf F_2[\omega]/(\omega^2+\omega+1)$, with $a=\omega$ and $\delta=t=1$, it verified $[B,E]=E$ and $\delta t^2=a(a+1)$. The module functional vanished on all 40 zero-action ordered pairs. The alternating form vanished on all 2176 commuting ordered pairs, and its $M'_G$ witness had bracket zero and nonzero value $\omega$. Final line: `F4 EXACT CERTIFICATE CHECK PASSED`.

No floating-point arithmetic, random number generation, or randomized testing is used in any script.
