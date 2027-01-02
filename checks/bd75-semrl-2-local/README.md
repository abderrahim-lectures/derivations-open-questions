# BD-75: Semrl's literal question is refuted over every field by the thin Lie algebra; char-0 classification and Tang corrections proved; general classification remains open.

Register item **BD-75**, status after local verification: **refuted** (2027-01-02).

## Main verified claims

- **source-Ayupov-Yusupov-2020.** Register question is Semrl's: is every 2-local derivation of an infinite-dimensional Lie algebra over a characteristic 0 field a derivation? Ayupov–Yusupov 2020 Theorem 4.8 gives the thin Lie algebra counterexample. Verification: Source-located: Ayupov–Yusupov, J. Algebra Appl. 19 (2020) 2050100, Zbl 1465.17022, DOI 10.1142/S0219498820501005, arXiv:1901.04261v1; report says arXiv full text read; register note itself cites Theorem 4.8.
- **Theorem-A-refutation.** Over every field, the thin Lie algebra L (basis e_1, e_2, ..., [e_1,e_n] = e_{n+1}, other basis brackets 0) has the 2-local derivation Delta_1(c e_1 + v) = 0 if c = 0 and v if c != 0, which is not additive and hence not a derivation. Verification: Proof read: derivations D_u^(1) (e_1 -> u, V -> 0) and D^(2) (e_1 -> 0, v -> v) match every pair; non-additivity witness x = e_1 + e_2, y = -e_1 + e_3 works in all characteristics; checker [3] exhaustive over F_2, F_3, F_5, F_7 and Q PASS.
- **Theorem-D-classification.** Over a characteristic 0 field, every 2-local derivation of L is D_0 + Delta_phi with unique D_0 in Der(L) matching at e_1, e_2 and unique phi:F[t] -> F[t], phi(0) = 0, (P-Q) | (phi(P)-phi(Q)), Delta_phi(c e_1+v) = c phi(v/c) for c != 0 and 0 on V; conversely every such pair gives a 2-local derivation. Verification: Proof read in full: reduction to Delta(e_1) = Delta(e_2) = 0, Delta(V) = 0 via intersections (v) intersect F*tv', phi(v) = Delta(e_1+v) in V, divisibility from matching at e_1+v and e_1+w; converse solves u + beta v = phi(v). No gap found; checker [4]/[5] verifies polynomial phi families.
- **Tang-corrections.** Tang 2021 (arXiv:2003.05627v1) Theorem 4.2 and Example 4.4 are corrected: the lambda-term is impossible for a 2-local derivation, Example 4.4 fails on (e_3, e_3+e_4), and nonlinear phi (e.g. phi(v) = v^2) is outside Tang's class. Verification: Proofs read (Corollaries 4.3–4.6); checker [6] finds the exact linear system for Example 4.4 inconsistent of rank 8 over Q, F_3, F_5, F_7 and [7] verifies phi = v^2 outside Tang's class; Tang text not re-downloaded here.
- **positive-results.** Over characteristic 0, every 2-local derivation of W, W^+, W^{>=0}, and W(2,2) is a derivation; all derivations of W are inner and of W^+, W^{>=0} are spatial (L_a). Verification: Proofs of Lemmas 5.1 and Theorems 5.2–5.4 read and checked (support/centralizer arguments); W(2,2) proof in w22-audit.md and finite checker check_w22.py output PASS; audit states finite checks are not a truncation proof.
- **exact-checker.** All BD-75 checkers pass: bd75_exact.py sections [1]–[8], check_w22.py JSON, and check_split_extensions.py. Verification: Executed reproduce.sh: exit 0, wall 21.94 s; output byte-identical (SHA-256 a1ef9160a46a0347cc7ca808eea910511940a24e6793106a9e496cb914a1a902, matching report) to the OMM file; checker SHA-256 prefixes 0d6e312e / bf2e110d / c0d80bd5 match report.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g18-bd75-semrl-2-local && timeout 540 bash research/bd75-semrl-2-local/reproduce.sh`. Local run: exit code 0, about 22 s, outputs match the Open Math OS run: True.

Notes: Staged under /tmp/verify-g18-bd75-semrl-2-local; reproduce.sh exits 0 and ends 'ALL BD-75 REPRODUCTION CHECKS FINISHED'; output SHA-256 identical to OMM results/bd75-semrl-2-local-exact-output.txt; all three checkers use Python 3 standard library only.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
