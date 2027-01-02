# BD-05: Refuted: prime-domain counterexample at d=2 separates (a) from (a'), (b), (b').

Register item **BD-05**, status after local verification: **refuted** (2027-01-02).

## Main verified claims

- **Prime-domain counterexample at d=2.** For every field F, A = F[t]*1 + I inside K<X,Y> (K=F(t), I the positive-length words) is a unital noncommutative prime domain where at d=2 conditions (a'), (b), (b') hold and (a) fails. Hence the four d-freeness conditions are not equivalent in prime or semiprime rings, refuting Bresar 2003 p. 2296. Verification: Proofs in Sections 3 and 5 read: complete. Checker ran exit 0; symbolic FI, 2304 ordered sample pairs, 30 noncentral words, and t*r=1 obstruction all pass.
- **Prime-order counterexample A_2.** A_2 = Z I_2 + 2 M_2(Z[sqrt(2)]) is a unital noncommutative prime ring failing (a) at d=2 via f(x)=sqrt(2)(x-r(x)I_2), while (a'), (b'), (b) hold. Verification: Proof in Section 4 read; checker Part 3 ran exit 0 on 24^2 sample pairs and parity check sqrt(2) notin Z+2O.
- **Positive classification at d=2.** Every noncommutative unital prime ring satisfies (a'), (b'), and (b) at d=2. Verification: Proof in Section 5 via L1-L3 read; complete.
- **Prior published refutation.** Bresar 2016, Proposition 4.1 and Corollary 4.2 already give a counterexample to 2-freeness, including F*1 + Fin_F(V). Verification: Source-located citation only: DOI 10.1007/s10468-016-9625-4, Zbl 1361.16014; paper not independently re-read in this verification.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g1-bd05-dfree-conditions && timeout 540 bash root/research/bd05-dfree-conditions/reproduce.sh`. Local run: exit code 0, about 6 s, outputs match the Open Math OS run: True.

Notes: Staged OMM files under temp root/research/<slug> so reproduce.sh's ../.. resolves locally. Exact wall 5.63 s. out.txt is byte-identical to OMM bd05-dfree-conditions-exact-output.txt. Research dir: reproduce.sh 119 B, verify_bd05.py 19.8 KB; no files skipped.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
