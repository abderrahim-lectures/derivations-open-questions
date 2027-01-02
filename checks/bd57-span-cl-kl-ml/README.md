# BD-57: BD-57: complete structural description and comparison of span C_L, span K_L and M_L; residual classification questions stay open.

Register item **BD-57**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Register item and located source.** BD-57 asks to describe and compare span C_L, span K_L and M_L for a Lie algebra L; register row state is open (direction); source Brešar-Guo-Liu-Lü-Zhao 2019 Remark 2.4 p. 4 (Zbl 1473.17017, arXiv:1610.07178). Verification: Read report section 1 and local register row ledger/projects/bresar-derivations/conjectures.md:71; source passage quoted with locators.
- **Theorem A description over every field and dimension.** The spaces satisfy inclusions and canonical quotient identifications M_L/S_L ≅ Z_2(L), (span K_L)/S_L ≅ K'_L, C_L^+/S_L ≅ B_2(L), with stated finite-dimensional dimension formulas and a characteristic-2 formula for span C_L. Verification: Read proof in report section 3; implemented in bd57_core.py and exercised by check_examples.py.
- **Theorem B comparison dictionary.** L is zpd iff span K_L=M_L iff K'=Z_2; L is centrally closed iff C_L^+=M_L iff B_2=Z_2; the obstruction delta=codim(B_2+K',Z_2)=dim ker rho in finite dimension, with delta <= min(dim H^2, dim M_L-dim span K_L). Verification: Read proof in report section 4 via annihilator duality; exact checker examples and censuses agree.
- **Theorem C and C' direct sums and finite codimensions.** Direct sums decompose Z_2, K' and B_2 and make delta additive; L_5 has delta=1 and L_5^⊕k has delta=k; every nonnegative integer r occurs as delta for a finite-dimensional two-step nilpotent Lie algebra over every field. Verification: Read proofs in report sections 5 and 7 and of Theorem C'; check_examples.py and check_two_step.py verify L_5, L_5⊕L_5 and the m=2,r=1 two-step example over F_2.
- **Theorem D characteristic-2 correction.** The printed characteristic-2 implication 'centrally closed => span C_L=M_L' is false; for the one-dimensional F_2 abelian algebra span C_L=0, C_L^+=M_L, H^2=0. The correct characteristic-free statement is C_L^+=M_L iff H^2=0. Verification: Read proof in report section 6; check_examples.py verifies the F_2^1 and related examples exactly.
- **Theorem E exact examples and censuses.** Exact examples realize the stated relative positions; all 23 GL_4(F_2) four-dimensional orbits and all labeled Lie tables in dimension <=3 over F_2,F_3 are audited; in L_5, dim C_L^+=19 < dim span K_L=21 < dim M_L=22 and delta=1. Verification: reproduce.sh ran exit 0 in 69 s; its 116-line output exactly matches the OMM exact-output file (sha256 ce9cf6b92401d64a37786514ad6e8167e1c59c8565d777508785a26d19bb040f); census JSON SHA-256 checked.
- **Remaining wall.** Not settled: classification of realized relative positions (no example of strict K'⊊B_2⊊Z_2 or B_2=K'⊊Z_2), minimal dimension/characteristic, a homological interpretation in characteristic 2, and complete computations for infinite-dimensional W_1 and higher Cartan-type algebras. Verification: Report section 13 lists these explicitly as open; the structural description and comparison formulas themselves are proved.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g15-bd57-span-cl-kl-ml/root && bash research/bd57-span-cl-kl-ml/reproduce.sh`. Local run: exit code 0, about 69 s, outputs match the Open Math OS run: True.

Notes: Downloaded all five checkers plus bd57_core.py and reproduce.sh (~70 KB), and copied results/bd34-f2-dim4-census.json into the /tmp fake repo root (required by check_f2_dim4_census.py). Ran all four scripts: exit 0, 69 s. 116-line output exactly matches /tmp/omm-loop-derivations-open-questions/bd57-span-cl-kl-ml-exact-output.txt (sha256 ce9cf6b92401d64a37786514ad6e8167e1c59c8565d777508785a26d19bb040f). No files over 40 MB; skipped literature/zbmath-queries.txt as not needed to run.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
