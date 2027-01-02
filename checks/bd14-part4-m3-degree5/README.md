# BD-14 (part 4): Degree-5 multilinear Nullstellensatz on M_3(F): all size-9 supports proved rigid over every field and 2,193,360 size 10-16 supports added as an all-field class; the rest of sizes 10-78 stays open.

Register item **BD-14 (part 4)**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Theorem A (size 9).** For every field F, every S subset of S_5 with |S|=9 and all f,g in P_5(F) with supp(f)=S, Z_{M_3(F)}(f) subset Z_{M_3(F)}(g) implies g=lambda f. Verification: verify_size9.py passed in reproduce.sh (SKIP_EXTENSION=1, exit 0): 6,757 residual supports, 670 orbits, 659 outside C_9, 10,050 cut matrices (12 full rank), 752 eligible cases, 911 template edges.
- **Theorem B (sizes 10-16).** The class E_{10,16} of 2,193,360 supports (9,891 seeds, 9,189 orbits, disjoint from C_{9,16}) is rigid over every field. Verification: verify_residual_extensions.py exited 0 in 355 s; all closure counts, orbits, old-intersection 0 and sha256 lines match the OMM exact output.
- **part-3 extension.** Together with part 3 (all |S|<=8 and C_{9,16}), degree-5 rigidity on M_3(F) holds for every support of size at most 9 over every field. Verification: Part-3 results used not reproved; C_9 11-orbit/2,280-support identification recomputed in verify_size9.py.
- **wall.** Remaining open: sizes 10-16 outside C_{9,16} union E_{10,16}, and sizes 17-78; an exact search frontier has 137 seeds, 121 orbits, 28,140 supports. Verification: verify_wall.py exited 0; wall.json sha256 lines match OMM output; report explicitly says this is a search frontier, not a residual census.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g2-bd14 && SKIP_EXTENSION=1 timeout 540 bash research/bd14/part4/reproduce.sh; timeout 560 python3 research/bd14/part4/extension10_16/verify_residual_extensions.py; timeout 120 python3 research/bd14/part4/extension10_16/verify_wall.py`. Local run: exit code 0, about 619 s, outputs match the Open Math OS run: True.

Notes: Full reproduce.sh (with extension verifier) would exceed the 9-minute cap, so components were run separately: size-9 primary 156 s, extension verifier 355 s, wall 108 s. After removing timing/progress lines, all three outputs match /tmp/omm-loop-derivations-open-questions/bd14-part4-exact-output.txt (size-9, sha256/closure, wall lines). Had to fetch sibling research/bd14/part2/templates_m3_d5.tsv for verify_size9.py.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
