# BD-49: BD-49 refuted: zero-product algebra Z2 already gives a non-inner cyclic derivation; minimal dimensions and exact tables verified.

Register item **BD-49**, status after local verification: **refuted** (2027-01-02).

## Main verified claims

- **Universal question refuted.** Not every continuous cyclic derivation A -> A* is inner. The 2-dimensional zero-product algebra Z2 over any field has non-inner cyclic derivation phi(e1,e2)=1, phi(e2,e1)=-1; minimum dimension over C is 2. Verification: Proof in report section 3.1; verify_bd49.py asserts associativity, derivation identity on all basis triples, non-membership in inner space and exact ranks; reproduce.sh ran exit 0 and output matched OMM exactly.
- **Minimal unital and characteristic-2 cases.** In char != 2 the minimal unital counterexample is A2 = F[x,y]/(x,y)^2 of dimension 3 with (CycDer, Inn)=(1,0); in char 2 the minima are dimension 1 (Z1) and unital dimension 2 (dual numbers). Verification: Proofs section 3.2-3.3; exact Gaussian elimination over Q and F_p for p=2,3,5,7,101,1000003 in verify_bd49.py; output matched.
- **Zpd counterexamples and dimension tables.** P2 (quiver 0<->1 mod paths of length 2) is a 4-dimensional unital zpd counterexample with (Der, CycDer, Inn)=(3,3,2); nonunital A0 has (11,5,1); Table 1 covers 16 algebras and the A_m family. Verification: Proofs sections 3.4-3.6; checker verifies associativity, idempotent generation for P2, zpd finite certificates for A0/N3, exact ranks and witnesses; output matched.
- **Continuity automatic (Proposition H).** Every linear cyclic map delta: A -> A* on a complex Banach algebra is bounded, so the word continuous in Question (2) is redundant. Verification: Proof in section 3.8 via uniform boundedness principle; not separately machine-checked.
- **Prior art.** Gronbaek 1992 Example 2.5 already states that a zero-product Banach algebra is cyclically amenable iff one-dimensional; arXiv:2610.35901 Example 3.4 gives a unital commutative counterexample. Verification: Specific located citations in report section 6; literature PDFs present in OMM literature dir but not independently opened by verifier.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g13-bd49 && bash research/bd49-cyclic-derivation-inner/reproduce.sh`. Local run: exit code 0, about 1 s, outputs match the Open Math OS run: True.

Notes: Ran in 0.55 s; exit 0; stdout SHA-256 4d3039b3e2f04acf4dac3ded3e86035b6296533f25a184c1d8910100948d2d18 identical to OMM exact-output (234 lines); certificate JSON SHA-256 55d27a4bf4b3c14560515bbc57096e02d74a8f6d671731e9997d7d07f2d35c35 identical; checker SHA-256 6498878d26d427cc4bc1ec7e32876e6575d49a486a60fc0d90033d86906791c1 matches report.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
