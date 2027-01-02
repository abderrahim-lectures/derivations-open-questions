# BD-37: Proves universal necessary conditions for continuous Jordan derivations L^1(G)->L^1(G)* and exact finite countermodels; no proof or counterexample on any group algebra, so the full locally compact group question remains open.

Register item **BD-37**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Register wording and known case.** Corollary 6.13 holds for every locally compact G; p. 104 asks whether every continuous Jordan derivation L^1(G)->L^1(G)* is a derivation; amenable G is settled by Johnson 1996. Verification: Source-located: Bresar 2021 p. 104, lines 4591-4597; Johnson 1996 DOI 10.1017/S0305004100075010. Register row in OMM conjectures.md is already partly settled with this correction.
- **Lemma 4.1.** For any bounded two-sided approximate identity, D(e_lambda)->0 weak-* for continuous Jordan D. Verification: Proof read; complete argument presented, no gap stated.
- **Theorem 4.2.** If D is continuous Jordan and D(x)(y)=D(y)(x) for all x,y, then D=0. Verification: Proof read; complete argument presented, no gap stated.
- **Theorem 4.2B.** For discrete G, every continuous Jordan derivation is cyclic; Delta is alternating and vanishes on commuting coordinates; D(p)(q)=0 on singly generated closed unital subalgebras; D is a derivation iff D(x)(y)=0 for all commuting x,y in l^1(G). Verification: Proof read; uses Johnson 1996 and weak amenability; no gap stated.
- **Theorem 4.3.** If A is weakly amenable and zpd with a bounded two-sided approximate identity, and ab=ba=0 implies D(a)(b)=0, then D is an inner derivation. Verification: Proof read; uses source-located Bresar Theorem 6.6 and weak amenability; complete.
- **Theorem 4.4.** If Q(A,A) lies in the span of finitely many characters of L^1(G), then Q=0 and D is a derivation. Verification: Report labels the argument 'Sketch of proof' and leaves some inductive steps unexpanded; not a complete argument as written.
- **Theorems 4.5-4.6.** Multiplier extension to M(G) with defect vanishing on powers and amenable-subgroup restrictions; quotient symmetric-amenability criterion for A/closure(I(A^(3))). Verification: Proofs read; Theorem 4.5 cites Lemma 4.1 of arXiv:1709.09432; no gap stated modulo cited result.
- **Countermodels.** Exact countermodels on the free semigroup algebra l^1(S_2) and a 7-dimensional exterior algebra; finite group algebra tables; no counterexample on any group algebra L^1(G). Verification: Exact checkers check_semigroup_counterexample.py, exterior_zero_product_certificate.py, check_finite_group_algebras.py, finite_dual_check.py, character_defect_check.py, augmentation_squares.py ran and passed.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `bash research/bd37-jordan-derivation-l1g/reproduce.sh (run from its directory)`. Local run: exit code 0, about 28 s, outputs match the Open Math OS run: True.

Notes: Prints ALL BD37 REPRODUCTION CHECKS PASSED; output matches OMM exact-output file exactly (diff empty). All 9 files (~0.04 MB) downloaded; none skipped.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
