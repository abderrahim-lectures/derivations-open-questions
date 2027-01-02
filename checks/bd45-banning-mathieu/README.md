# BD-45: BD-45 (open question): improved Banning-Mathieu proved for 2-torsion-free direct products of prime rings; char-2 counterexample on M_2(F_2); S4 non-product case open.

Register item **BD-45**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Theorem 1.** For any (possibly infinite) family of 2-torsion-free prime rings A_i, every commuting trace q:A->A of a biadditive map on A=product A_i has the standard form q(x)=lambda x^2+mu(x)x+nu(x,x) with lambda in C, mu additive A->C, nu biadditive A x A -> C, with no S4 hypothesis. Verification: Proof in report section 3 (five steps plus Lemma 1 centroid embedding); read, not formally verified.
- **Corollary 1.** Every 2-torsion-free semisimple Artinian ring satisfies (SF), in particular every finite-dimensional semisimple algebra over a field of characteristic not 2. Verification: Artin-Wedderburn plus Theorem 1; exact finite-field tables: 12 characteristic!=2 cases all have T subset S and equal dimensions.
- **Theorem 2 and Lemma 2.** Commuting additive maps on a 2-torsion-free centrally closed unital semiprime ring have a unique decomposition beta x+zeta(x) with beta in e_B D and zeta into D; standard forms therefore patch over direct products of such rings. Verification: Proof in report section 3 using Corollary 5.28 and Lemma 5.21; read, not formally verified.
- **Proposition 1.** For a 2-torsion-free unital centrally closed semiprime ring A, the improved Banning-Mathieu statement reduces to its S4 direct summand (1-e)A from Lemma 5.21. Verification: Proof in report section 4 using Lemma 5.21 and Theorem 5.27; external FI book results cited.
- **Proposition 2.** On the prime ring M_2(F_2), q(a,b,c,d)=(0, b(a+b+d), c(a+c+d), 0) is a commuting trace of a biadditive map but not of standard form; the 2-torsion-free hypothesis cannot be dropped even in the prime case. Verification: Proof in report section 5.2; char2_m2f2.py checks all 16 matrices for commuting and trace and all 32768 standard-form parameter triples fail; finite_semisimple.py reports dim T=15 vs dim S=14 at p=2.
- **Remaining wall.** For a 2-torsion-free unital centrally closed semiprime S4 ring that is not a direct product of prime rings, does every commuting trace have standard form? Open. Verification: Report section 6; concrete testbeds named, no counterexample found.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g11-bd45 && timeout 540 bash research/bd45-banning-mathieu/reproduce.sh`. Local run: exit code 0, about 5 s, outputs match the Open Math OS run: True.

Notes: Three exact scripts (audit_direct_rank.py, finite_semisimple.py, char2_m2f2.py); wall 4.84 s; output byte-identical to /tmp/omm-loop-derivations-open-questions/bd45-banning-mathieu-exact-output.txt (diff exit 0); ends ALL BD-45 CHECKS PASSED. Downloaded 4 of 5 research-dir files (~22 KB); skipped ultramath-brief.md (4615 B).

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
