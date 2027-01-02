# BD-64: BD-64 partly settled: published CKLZ matrix theorem verified and sharpened; complete matrix, triangular, chain-ring, quaternion and exterior-family classifications; unrestricted arbitrary-map problem open.

Register item **BD-64**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Published CKLZ theorem and field form.** For unital R with 1/2, n>=4, additive surjective zero-Jordan-product preservers M_n(R)->Q are lambda sigma with lambda=alpha(1) in Z(Q)^x and sigma a unital Jordan homomorphism; over a field of characteristic !=2, alpha(X)=lambda T omega(X) T^-1 or transpose with omega in Aut(F). Verification: Report recalls Lemma 7.19, Theorem 7.20 and Corollary 7.21 with specific locators; field form cites Gogic–Tomasevic 2025. Not reproved from scratch in this run.
- **Sharpness of hypotheses.** Additivity, surjectivity and 1/2 are all necessary: scalar twists and isolated-vertex swaps are bijective nonadditive; tr(X)E_12 is additive non-surjective; X+X_12 I_n in char 2 and X+2X_12 I_n over Z/4 are additive bijective nonstandard preservers. Verification: Proofs in §3.1 and §5 read; verify_bd64.py checks M_4(F_2), M_4(F_5), M_2(Z/4) and F_9 certificates and passes; literal reproduction matched exact output.
- **M_2 and M_3 in characteristic !=2.** For char F!=2, F-linear bijective preservers on M_2(F) are lambda(aI+L(Z)) with L an orthogonal similitude for tr(Z^2) on traceless H; over F_q odd the count is 2(q-1)q(q^2-1). On M_3(F), F-linear surjective preservers are lambda sigma with sigma a unital Jordan automorphism (associative automorphism or anti-automorphism). Verification: Proofs §3.2-3.3 read. Exhaustive M_2(F_3) census over 43,046,721 additive maps gives 1,617 preservers, rank distribution 1,320,624,576,96 and 96 bijective all standard; sl_2(F_3) cone check gives 48 of 11,232; outputs matched.
- **Characteristic-2 classifications.** In char 2, linear bijective preservers on M_2(F) are exactly maps with T(I) in FI, count (q-1)q^3|GL_3(q)|; on M_n(F), n>=3, F-linear bijective preservers are cS^-1XS+f(X)I or transpose with f(I)!=c, standard iff f(X)=a tr(X). Verification: Proofs §3.4-3.6 read; uses Pierce–Watkins classification cited via Li–Pierce 2001 p. 600. M_2(F_2) exact census gives 9,088 preservers, 1,344 bijective, 48 Jordan; matched exact output.
- **All arbitrary bijections on M_2(F_2).** Bijective arbitrary maps on M_2(F_2) preserving commuting pairs number 2*7!*2^7=1,290,240; among them 1,344 are additive and 48 are Jordan. Verification: Graph argument §3.5; main verifier computes 1,290,240 and separates additive 1,344; exact output matched.
- **Nonmatrix families.** Complete classifications or criteria are proved for T_2(K), finite chain rings (valuation threshold), square-zero local and exterior algebras, quaternion division algebras, direct products of fields, ZJ-domains, with exact enumerations and explicit nonstandard preservers. Verification: Member checkers m1, m2, m3, m4, m5, m6, m7, m8 ran and exited 0; m1 23 checks, m3 ring enumerations, m4 finite checks, m7 scalar twists; outputs matched exact output.
- **Proof completeness and remaining walls.** Case theorems have proofs in the report, while the unrestricted classification of arbitrary maps between arbitrary rings remains open; §9 lists precise walls including non-F-linear additive maps over nonprime fields. Verification: Read §7, §9 and §10.4. Report admits no full classification; some general proofs rely on cited classifications (CKLZ, Pierce–Watkins, Bresar–Semrl) and no Lean formalization is provided.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g16-bd64-anticommutativity-preservers/repo/research/bd64-anticommutativity-preservers && timeout 540 bash reproduce.sh`. Local run: exit code 0, about 67 s, outputs match the Open Math OS run: True.

Notes: Literal reproduce.sh exited 0 in 66.6 s. Merging stdout with the single stderr line ordered_nonzero_zero_Jordan_pairs 416 reproduces the OMM exact-output file exactly (259 lines; verified line-for-line). Individual member runs: m1 19.3 s, m3 12.8 s, m4 3.4 s, m5 0.7 s, m2 3.8 s, m7 18.7 s, m8 0.8 s, m6 5.7 s, all exit 0.
