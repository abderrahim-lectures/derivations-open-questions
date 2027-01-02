# BD-88: Sharp orthogonal constant 1/4 and exact rational examples; general constant remains in [1/6,1/4].

Register item **BD-88**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **orthogonal case sharp constant 1/4.** For a prime C*-algebra and a,b in M(A) with ab=ba=0, ad_a o ad_b = -U_{a,b} and ||ad_a o ad_b|| >= ||a||||b||, giving ratio >= 1/4; attained in M_n(C) for n>=3 and in M_3,M_4. Verification: Report Theorem 3.3 combines Timoney 2003 Theorem 6 with exact examples; Theorem 6 is quoted, not reproved. The examples are checked exactly by verify_bd88.py.
- **general bounds and open wall.** The universal constant K* for products of two derivations satisfies 1/6 <= K* <= 1/4; the normalized inequality (W) and exact infima on M_2 and M_n remain open. Verification: Report reproves Bresar 1991 Theorem 1 (1/6 bound), proves the sharp square bound 1/2 (Theorem 3.2), and states the open wall in Section 6.2. No proof of a general bound better than 1/6 is given.
- **exact rational certificates.** Exact certificates cover the M_2 square ratio 1/2, M_3/M_4 orthogonal and M_4 diagonal ratio 1/4, embedded examples, and the unnormalized counterexample a=100I+E12. Verification: verify_bd88.py ran exit 0 in 0.21 s; output matches results/bd88-mathieu-norm-exact-output.txt byte-for-byte.
- **partial M_2 bound.** For traceless a=alpha.sigma, b=beta.sigma in M_2(C) with alpha.beta=0, the ratio is at least 1/2; the general M_2 case is left open. Verification: Report Proposition 4.2 proof; the report explicitly declines the general traceless claim.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g20-bd88-mathieu-norm && timeout 540 python3 verify_bd88.py`. Local run: exit code 0, about 0 s, outputs match the Open Math OS run: True.

Notes: Wall time 0.21 s. Output diffed byte-for-byte against /tmp/omm-loop-derivations-open-questions/bd88-mathieu-norm-exact-output.txt: identical. Canonical reproduce.sh runs this script and diffs against the results file. Downloaded verify_bd88.py, reproduce.sh, and literature-queries.txt.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
