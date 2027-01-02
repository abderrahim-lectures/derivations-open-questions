# BD-41 part 4: BD-41 part 4: exact minima sit in {8,9} unital and {7,8} strictly nonunital; two 7-dimensional nilpotent profiles remain open

Register item **BD-41 part 4**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **A9_upper_bound.** Over every field and every characteristic, A9 (dimension 9, unital) and its augmentation ideal (dimension 8, strictly nonunital) satisfy N = infinity; S(A9) = span{v,r,p,q,w}, dim 5, phi = coefficient of u = xy, phi([x,y]) = 1. Verification: verify_a9.py ran inside reproduce.sh (exit 0): 729 associativity triples verified, symbolic z^2 classification, F2 |S|=32, F3 |S|=243, dim span S=5, phi([x,y])=1; regenerated a9_certificate.json byte-identical to OMM.
- **closed_field_lower_bounds.** Over an algebraically closed field, no unital algebra of dimension at most 7 and no strictly nonunital algebra of dimension at most 6 has N = infinity; nonlocal unital dimension 8 and strictly nonunital dimension 7 are excluded by Peirce analyses. Verification: Proofs are in prose proof files under research/bd41/part4/proofs/; I read local_dim6_split.md, local_filtration.md and profile_2212.md, which give complete arguments. verify_peirce.py and verify_local_cases.py ran (exit 0); I did not independently re-derive every step of all nine proof files.
- **wall_profiles.** The exact minima over algebraically closed fields are decided by the existence of a 7-dimensional nilpotent 2-generated J with N = infinity and profile (2,2,2,1) or (2,2,1,1,1): if none exists the minima are 9 and 8, if one exists they are 8 and 7. Verification: Report sections 4, 5 and 9 explicitly state that profiles (2,2,2,1) and (2,2,1,1,1) remain open, with partial obstructions only; no proof is claimed.
- **base_change_warning.** N = infinity does not ascend to field extensions: the 6-dimensional skew algebra D = F4[t;sigma]/(t^3) over F2 has N = infinity, while its F4 scalar extension does not. Verification: verify_base_change.py ran (exit 0): F2 |S|=4, dim span S=2, N_inf=True; F4 |S|=112, dim span S=4, N_inf=False; matches the report table.
- **literature_no_minimum.** No published value of the minimal dimension over an algebraically closed field was found; zbMATH queries located the Bresar book (Zbl 1505.16001) and related papers only. Verification: Specific zbMATH locators are printed in results/bd41-part4-literature.md (Zbl 1345.46040, 1389.46058, 1523.16045, 1459.16022, 1578.16019, 1505.16001). I did not re-query zbMATH or inspect those full texts.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g10-bd41-part4 && timeout 300 bash research/bd41/part4/reproduce.sh`. Local run: exit code 0, about 8 s, outputs match the Open Math OS run: True.

Notes: Ran via /usr/bin/time (wall 7.91 s). stdout file results/bd41-part4-exact-output.txt is identical to OMM bd41-part4-exact-output.txt (diff empty); regenerated a9_certificate.json, local_cases.json and peirce_certificate.json are byte-identical to OMM. Report says under 2 s; observed 7.91 s.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
