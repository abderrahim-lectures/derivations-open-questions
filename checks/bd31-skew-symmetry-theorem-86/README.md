# BD-31: Skew-symmetry removed for n=2 (published Ke-Chebotar 2003 plus independent proof and integer certificate); n=3 alternating and symmetric components proved quasi-polynomial; n=3 standard component and n>=4 open.

Register item **BD-31**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Theorem 1 (n=2).** For every unital ring Q and 4-free Lie subring L, every multiadditive f:L^2->Q satisfying (8.25_2) is a quasi-polynomial of degree at most 2, with no skew-symmetry and no characteristic restriction. Verification: Read the proof (Lemma 1 degree-4 identity, two applications of book Theorem 4.13). Exact free-Lie certificate check_n2_identity.py ran and matched; also located in Ke-Chebotar 2003 Theorem 2.
- **Theorem 2 (n=3 symmetric).** On a 5-free Lie subring, every symmetric multiadditive solution of (8.25_3) is a quasi-polynomial of degree at most 3; the alternating component is quasi-polynomial as well. Verification: Read Lemma 2 (cyclic identity cancellation) and the Theorem 4.13 application; proof written in full, no gap stated. Depends on the book's Theorem 4.13.
- **n=3 standard-component wall.** No degree-5 structured cyclic-curl identity exists for p=C_3(f); the remaining S_3 standard isotypic component is open. Verification: Read the exact F7 free-Lie computation description; check_n3_structured.py ran and matched (nullity 95, structured candidates 0). Report explicitly says the degree-5 search is not a complete nonexistence proof.
- **Section 5 exact tables.** n=2 and n=3 solution dimensions for M_m(F_p), plus characteristic-0 Weyl-character dimensions for Hom_{sl_m}(M_m^{tensor n},M_m). Verification: All five checkers ran: exit 0, 132.11 s, output identical to OMM exact-output with zero diff.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g6-bd31-skew-symmetry-theorem-86 && for c in check_n2_identity check_n2_matrix check_n3_m2 check_n3_structured check_weyl_dim; do echo "=== $c.py ==="; python3 $c.py; done`. Local run: exit code 0, about 132 s, outputs match the Open Math OS run: True.

Notes: ran each of the five python3 checkers directly (reproduce.sh itself writes ../results outside the slug work dir) and prepended the same banner; output is byte-identical to OMM bd31-skew-symmetry-theorem-86-exact-output.txt (34 lines).

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
