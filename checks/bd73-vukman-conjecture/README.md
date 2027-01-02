# BD-73: Vukman's conjecture is true (indeed D = 0 without any trace hypothesis for noncommutative prime rings of characteristic not 2); exact checker passed and matched.

Register item **BD-73**, status after local verification: **settled** (2027-01-02).

## Main verified claims

- **source-Vukman-1990.** Vukman 1990 defines symmetric bi-derivations on prime rings, proves the n = 2 case (Theorem 2, p. 184), and states the conjecture for arbitrary n (p. 189). Verification: Source-located: Vukman, Aequationes Math. 40 (1990) 181–189, Zbl 0716.16013, DOI 10.1007/BF02112294; report quotes p. 189 verbatim; full text read via GDZ PPN 356261603_0040 (page images not re-fetched in this verification).
- **main-theorem-char-not-2.** For every prime ring R of characteristic not 2, every symmetric bi-derivation has the form D(x,y) = mu[x,y]; if R is noncommutative then D = 0, for all n >= 1 and with no hypothesis on the trace. Characteristic 3 is not needed. Verification: Proof read and checked: Martindale's lemma, biderivation classification D = mu[x,y] (re-proved via the Bresar–Martindale–Miers classification), symmetry forces 2D = 0 and primeness gives D = 0. Report admits the classification result is from Bresar–Martindale–Miers 1993 (per zbMATH review of Deng 1997).
- **sharpness-counterexamples.** Characteristic 2 (M_2(F_2), D = [x,y], trace 0, f_n = 0) and commutativity (F_3[x], D(p,q) = p'q', f_1 = (p')^2 central, f_n = 0 for n >= 2) are exact counterexample classes. Verification: Examples checked by hand and by the exact checker; exhaustive PASS lines verify symmetry, both Leibniz laws, trace/f_n values on all elements (256/4096 triples; 27-element polynomial truncation).
- **exact-checker.** Exact modular RREF gives dim(general biderivations, symmetric biderivations) on M_2(F_2) = (1,1), M_2(F_3/F_5/F_7) = (1,0), M_3(F_2) = (1,1), matching scalar multiples of [x,y]. Verification: Executed check_bd73.py via reproduce.sh: exit 0, wall 4.11 s; output byte-identical (SHA-256 abd0e42c20f1ce3d57758b7277a88b39444ebd27bbc557f922b3442e4ed796a0) to the OMM exact-output file.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g18-bd73-vukman-conjecture && timeout 540 bash research/bd73-vukman-conjecture/reproduce.sh`. Local run: exit code 0, about 4 s, outputs match the Open Math OS run: True.

Notes: Staged the exact relative layout under /tmp/verify-g18-bd73-vukman-conjecture; reproduce.sh prints 'ALL BD-73 EXACT CHECKS PASSED'. Output SHA-256 identical to OMM results/bd73-vukman-conjecture-exact-output.txt. Python 3 standard library only.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
