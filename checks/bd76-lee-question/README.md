# BD-76: Lee's one-sided-ideal Conjecture partially settled; new Theorem A (prime subrings of M_2(F), char 2), Theorem B semiprime counterexample, and exact censuses; general small-characteristic wall open.

Register item **BD-76**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Register item and current state.** BD-76 in OMM reports/conjectures.md line 90 is 'Lee's question: in a semiprime ring, is an additive map with [f(x),x]_n=0 of the form λx+μ(x)?', current state 'partly settled'. Report separates the whole-ring semiprime form (W), the Lie-ideal form (L), and Lee's one-sided-ideal Conjecture (C, Lee 1997 p.334). Verification: Read downloaded OMM reports/conjectures.md (/tmp/verify-g19-shared/conjectures.md) line 90 and report Sections 1 and 2; (W) is settled YES by Liu 2020, (L) by Liu-Pu 2021 except char 2 R⊆M_2(F), and (C) is settled only in partial classes.
- **Theorem A.** For a field F of characteristic 2 and a prime subring R⊆M_2(F), every nonzero right ideal ρ and additive f:ρ→U with [f(x),x]_n=0 (n≥2) have f(x)=λx+μ(x), λ∈C, μ:ρ→C additive, except R≅M_2(F_2) with ρ a minimal right ideal (where [ρ,ρ]ρ=0 and an explicit nonstandard map exists); n=1 is Lee 1997 Theorem 2. Thus Lee's Conjecture holds for all prime subrings of M_2(F) in characteristic 2. Verification: Read complete proof in report Section 4: Lemmas 4.1 (trace identity [y,x]_n=Tr(x)^{n-1}[y,x]), 4.2 (centralizer), 4.3, 4.4, 4.5 (constancy in cases a-c), completion, and finite classification; explicit nonstandard witness on M_2(F_2) checked by reproduced checker. Proof is complete modulo cited Posner/Cayley-Hamilton theorems (Functional Identities book C.1-C.2).
- **Theorem B (semiprime counterexample).** The semiprime one-sided-ideal form is false: R=M_2(F)×M_2(F), ρ=M_2(F)×0, f(x,0)=(0,x) satisfies [f(z),z]_n=0 for all n, [ρ,ρ]ρ≠0, and is not of standard form for any field F. Verification: Algebraic proof read in report Section 5; exhaustive F_2 verification in check_bd76.py reproduced (semiprime=True, right_ideal=True, bracket_nonzero=True, engel_n1_to_5=True, standard=False).
- **Exact finite censuses.** For one representative of each GL-conjugacy class of nonzero right ideals of M_2(F_2), M_2(F_3), M_2(F_5), M_2(F_4), M_2(F_8), M_3(F_2), M_4(F_2), the space S_n of additive maps with [f(x),x]_n=0 equals the standard-form space T whenever [ρ,ρ]ρ≠0, for the tested n (table gives n=1..4 generally, n=1..6 for M_2(F_2)); exceptions occur only in the allowed [ρ,ρ]ρ=0 class. Verification: check_bd76.py and independent_audit (independent_bd76.py special/basic and additional_checks.py) reproduced; normalized exact output matches the OMM results/bd76-lee-question-exact-output.txt modulo timing numbers.
- **Proof completeness and admitted limits.** The report admits no internal gap in Theorems A and B; its stated walls are the general small-characteristic one-sided-ideal case and the finite-only scope of the censuses. It explicitly notes that Beidar-Fong-Lee-Wong 1997 and Liu-Pu 2021 were read only via zbMATH reviews/abstracts. Verification: Read report Sections 7 and 8 ('What was not verified'); no Lean formalization claimed.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g19-bd76/repo && timeout 540 bash research/bd76-lee-question/reproduce.sh`. Local run: exit code 0, about 27 s, outputs match the Open Math OS run: True.

Notes: Wall time 27.3 s (checker 15.9 s + independent audit); report claims ~8 s. Diff against OMM bd76-lee-question-exact-output.txt differs only in timing values (time=...s and summary line 4.8s vs 15.9s), identical otherwise. First scratch run exited 1 because results/ was absent (tee failed); rerun after mkdir results exited 0.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
