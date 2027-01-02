# BD-51: BD-51 partly settled: published weighted-Jordan theorem plus complete classifications for F^n, T_2(F), M_2(F) and exact finite-field tables; general zpd case open.

Register item **BD-51**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Published weighted-Jordan theorem.** Bresar-Godoy Theorem 2.3: if A is additively spanned by Jordan products of idempotents, B is unital with 1/2, and T: A -> B is surjective additive satisfying xy=yx=0 => T(x) o T(y)=0, then T is a weighted Jordan homomorphism with c=T(1) central and invertible. Verification: Full proof reproduced in report section 3.2; located citation DOI 10.1080/03081087.2022.2059434 / arXiv:2111.15232; not independently checked beyond the report.
- **(Z) versus (E).** For unital zpd A, (Z) implies (E) in every characteristic; (E) implies (Z) when B is 2-torsion-free; in characteristic 2 (E) is strictly weaker, with exact counterexamples. Verification: Proof in section 2; three characteristic-2 certificates checked by verify_bd51.py; output matched.
- **Complete classifications.** All solutions of (Z) are classified for A=F^n, Tri(F,F,M) including T_2(F), and M_2(F) to M_2(F) (Theorems 4.4-4.10); surjective solutions for unital B are weighted Jordan; exact solution counts over F_3, F_5, F_7. Verification: Report section 4; exact finite-field enumeration in verify_bd51.py: M_2 counts 1617/33985/251041, T_2 counts 219/1645/6055, F_3^3->T_2 solutions 315; reproduce.sh exit 0 and output matched OMM.
- **Counterexamples to missing hypotheses.** Non-surjectivity (invertible noncentral c), nonunital target, degenerate central c, non-zpd Grassmann G_2, and characteristic 2 each yield solutions not of weighted-Jordan form. Verification: Exact arithmetic checks over F_3, F_5, F_7 and F_2 in verify_bd51.py; output matched.
- **Open walls.** The general surjective zpd case without the additive Jordan-idempotent span hypothesis, finite-dimensional non-semisimple zpd domains, nonunital targets, characteristic 2, and prime rings in characteristics 3 and 5 remain open. Verification: Report section 7; stated as open, no proof.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g13-bd51 && bash research/bd51-jordan-maps-t1/reproduce.sh`. Local run: exit code 0, about 152 s, outputs match the Open Math OS run: True.

Notes: Ran 152 s (2m32s; report claims about 75 s); exit 0; stdout SHA-256 b26d9466d7a4e9d85b461d2e0de1403f905f5019cc588e629f97ef506f54ca58 identical to OMM exact-output (31 lines); master checker asserts counts and all three char-2 certificates.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
