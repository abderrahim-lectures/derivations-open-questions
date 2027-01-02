Status: PROVED for the two finite-field degree-3 classifications below
(the general L'vov–Kaplansky conjecture remains open).

# BD-84 part 2 ledger

1. PROVED #1: Degree-3 classification on M_3(F_4): among 4^6=4096 forms,
   1 zero form; 255 nonzero W forms (E=O=0) have image sl_3(F_4) size 65536
   (trace criterion + Mesyan since 4>=3); the other 3840 forms have image
   M_3(F_4) size 262144. The 3072 forms with S!=0 are elementary; the 768
   residual forms normalize to 256 forms / 31 S_3 x reversal orbits, each
   certified by 84 witnesses covering all 84 GL_3(F_4) conjugacy classes
   (2604 representative + 21504 transferred = 24108 exact evaluations) —
   results/bd84-part2-lvov-kaplansky.md
2. CHECK #1 [compute]: PASS: bash research/bd84/part2/reproduce.sh exits 0
   and prints M12_M3F4_VERIFY_OK, GL_order=181440, conjugacy_classes=84,
   coefficient_orbits=31, direct_witness_evaluations=24108,
   ALL BD84 PART2 CHECKS PASSED — results/bd84-part2-exact-output.txt
3. PROVED: Degree-3 classification on M_4(F_2): among 64 masks, 1 zero;
   15 nonzero W forms image sl_4(F_2) size 32768; 48 remaining masks image
   M_4(F_2) size 65536. Proof: 32 elementary S=1 forms; 7 S_3 x reversal
   orbits for S=0 (31 masks): rank-16 witnesses masks 05/27, rank-15 witness
   mask 15, commutator specialization mask 06, 244-A double-commutator cover
   of sl_4 for mask 30, rank-normal-form commutator construction for mask 10,
   and block construction for standard s_3 mask 63 — same report
4. CHECK #3 [compute]: PASS: direct rank witnesses, exact union equals sl_4
   (32768), symbolic identities, all 65536 rank normal forms P W Q=D_r, and
   exact 64-mask classification bytes reproduced — results/bd84-part2-exact-output.txt
5. CHECK #1,#3 [self]: PASS: read both member reports and verifier sources;
   audited the trace/symmetry reductions, conjugacy-class sufficiency,
   trace-zero/rank-15 containment, Albert-Muckenhoupt uses, and all exact
   count arithmetic — research/bd84/part2/
