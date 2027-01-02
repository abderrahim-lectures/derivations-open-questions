# BD-55: BD-55: partial results proved for finite-dimensional C*-algebras and bounded-lift commutative cases; general C*-algebra question remains open.

Register item **BD-55**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Register item and located source.** BD-55 asks whether every Lie derivation from a C*-algebra A into a Banach A-bimodule M is standard without assuming continuity; register row state is open (concrete question); source passage Brešar-Chebotar-Martindale 2007, p. 188. Verification: Read report sections 1.1-1.2 and local register row ledger/projects/bresar-derivations/conjectures.md:69; report quotes the located passage and bibliography entries [1], [124].
- **Theorem 6.1 finite-dimensional case.** Every linear Lie derivation from a finite-dimensional complex C*-algebra into any Banach A-bimodule (not assumed unital) is standard, with no continuity or boundedness assumed. Verification: Read proof in report section 6 via exact symmetric diagonals; report attributes the argument to Ultramath member m10 and says the coordinator rechecked it line by line. The local checker verifies only three exact M_2(Q) module samples.
- **Lemmas 4.1-4.2 bounded symmetric cocycles.** For a unital commutative C*-algebra, every bounded symmetric 2-cocycle into a symmetric Banach module is a bounded coboundary, and every bounded derivation into a symmetric Banach module is zero. Verification: Read proofs in report section 4; uses a symmetric approximate diagonal, a weak-* cluster point in Z**, Ozawa's symmetric amenability theorem (arXiv:1304.3523, Theorem 2), and Ringrose automatic continuity. Not machine-checked.
- **Theorem 5.1 and Corollary 5.2 bounded-lift criterion.** For a commutative C*-algebra, a Lie derivation is standard if the bounded derivation into M/Z_A(M) has a bounded linear lift; this covers complemented Z_A(M), including Hilbert, finite-dimensional, or finite-codimensional Z_A(M) and M/Z_A(M). Verification: Read reduction Lemma 5.0 and proofs in report sections 3 and 5; complete conditional argument as written. Report gives an explicit C([0,1]) bimodule with non-complemented Z_A(M) showing complementability is not automatic.
- **Exact counterexample outside C*-class.** For A=Q[t]/(t^3) with twisted module φ(t)=t+t^2, dim LieDer=7, dim Der=2, dim Z_A(M)=2, dim Standard=6, and δ(1)=0, δ(t)=1, δ(t^2)=0 is a nonstandard Lie derivation. Verification: verify_bd55.py uses exact rational arithmetic; reproduced output exactly matches the OMM exact-output file.
- **Remaining wall.** General BD-55 remains open: the commutative case reduces to bounded lifting across 0→Z_A(M)→M→M/Z_A(M)→0; unbounded symmetric cocycles and general noncommutative C*-algebras are not settled, and existence of nonstandard Lie derivations for the C([0,1]) non-complemented center example is undetermined. Verification: Report section 8 states these gaps explicitly; literature search in report section 2 is limited to zbMATH/OpenAlex/arXiv/web queries and is said not to prove the problem is still open in 2027.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g15-bd55-lie-derivations-cstar/root && bash research/bd55-lie-derivations-cstar/reproduce.sh`. Local run: exit code 0, about 1 s, outputs match the Open Math OS run: True.

Notes: Ran in a /tmp fake repo root containing only the two OMM files research/bd55-lie-derivations-cstar/{reproduce.sh,verify_bd55.py} (~17 KB) plus the copied OMM results file. Output 32 lines; exact match to /tmp/omm-loop-derivations-open-questions/bd55-lie-derivations-cstar-exact-output.txt (sha256 7e036c111a220949aa4e8996f038054d5a04a5d5e5287a8f80051fee6f2bf955) after stripping trailing REPRODUCE_OK. No files over 40 MB; nothing skipped.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
