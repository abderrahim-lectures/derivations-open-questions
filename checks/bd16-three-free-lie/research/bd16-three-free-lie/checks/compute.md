# Coordinator recomputation check

Command run from the project root:

    bash research/bd16-three-free-lie/reproduce.sh

Exit status 0; wall time about 41 s; final line `ALL BD-16 REPRODUCTION CHECKS PASSED`.
The exact output is `results/bd16-three-free-lie-exact-output.txt`.

Covered, all exact:
- integer matrix identities for sl_2 in M_3, so_3 in M_3, so_4 in M_4, T_n(F) n=2..6, and so_n matrix-unit generation n=3..10;
- PBW Fraction certificates for Heisenberg and class-3 free nilpotent Lie algebras;
- 25 orbit representatives of multilinear functional identities for sl_3 in M_3 at m<=4 over F_101, 19 for m<=3, plus the listed small suites (failures expected where recorded; passes for sl_3, M_3, so_5, sp_4, so_6 are only multilinear-range statements);
- arbitrary-map census of all Lie subspaces of M_2(F_p), T_2(F_p) for p=2,3: 42, 13, 71, 21 Lie subspaces; every F_2 survivor refuted at m=1 or m=2 with a witness; F_3 survivors zero.
