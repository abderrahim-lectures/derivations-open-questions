# BD-18: Proved a skew-adjoint derivation criterion, extended zero symmetric biderivations to Hamiltonian simple algebras H_N' and Laurent Witt W_1, and certified 23 finite-field algebras; the general simple-Lie question stays open.

Register item **BD-18**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Theorem 1 (skew-adjoint derivation criterion).** Let L be a Lie algebra over a field F of characteristic not 2 with a nondegenerate invariant symmetric form <.,.>. If every derivation D satisfies <Dx,y>+<x,Dy>=0, then every symmetric biderivation B:L×L→L is zero. Verification: Proof read in full: C(x,y,z)=<B(x,y),z> is skew in (y,z) by skew-adjointness of D_x and symmetric in (x,y); y=x gives C(x,x,z)=0, then polarization and char≠2 give C=0; nondegeneracy gives B=0. Complete.
- **Corollary 2 (complete quadratic simple Lie algebras).** If L is simple over char≠2 with a nondegenerate invariant symmetric form and every derivation is inner (e.g. finite-dimensional semisimple over char 0, or any complete simple quadratic Lie algebra), every symmetric biderivation of L is zero. Verification: Proof read: inner derivations are skew-adjoint for every invariant form, so Theorem 1 applies. Complete.
- **Theorem 3 (Hamiltonian simple Lie algebras H_N').** For N=2m≥2 even and K algebraically closed of characteristic 0, the simple derived Hamiltonian algebra H_N' has no nonzero symmetric biderivation H_N'×H_N'→H_N'. Verification: Proof read: invariant form <h_r,h_s>=δ_{r+s,0} is nondegenerate and invariant; all derivations (inner plus degree derivations δ_u) are skew-adjoint; depends on Bisht–Rani–Tantubay 2026 Prop 4/Thm 17 for simplicity and Der(H_N'); SymPy residue-form check (N=2,4) passed.
- **Proposition 4 (Laurent Witt W_1).** Every symmetric biderivation of the char-0 Laurent Witt algebra W=⊕_{i∈Z}F e_i is zero (and over C all biderivations of W_n are inner by Tang–Yang 2018). Verification: Coefficient proof read: recurrence (9), p=0 specialization (10), cases k≠0 and k=0 checked; SymPy recurrence identity check passed via reproduce.sh.
- **Proposition 5 (supported-extension obstruction).** For L=p⊕V with p a subalgebra, V an ideal, if a symmetric biderivation B satisfies B(p,p)⊆V and B(p,V)=B(V,V)=0, then B≠0 produces a nonzero proper abelian ideal W; such L is not simple. Verification: Proof read: [M_r,V]=0 by induction on M_{r+1}=[p,M_r]; W⊆V is abelian, proper since p≠0, and an ideal. Complete.
- **Finite-field exact table (23 algebras).** Over F_3, F_5, F_7, all 23 listed algebras (sl_2, sl_4, sp_4, sp_6, so_5, so_6, so_7, psl_3, psl_5, W(1;1), W(1;2), W(2;1), and truncated current algebras) have dim SymBiDer=0, with the stated dim Der values. Verification: Ran bash reproduce.sh (17 s, exit 0): C++ checker verifies antisymmetry and Jacobi, computes Der nullspace and symmetric-biderivation nullspace by exact F_p Gaussian elimination; stdout byte-identical to OMM exact-output.
- **Open status of BD-18.** The general question remains open for infinite-dimensional simple Lie algebras other than H_N' and for positive characteristic p≥3. Verification: Report Section 5 walls and literature record inspected; no published resolution located.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `bash research/bd18-symmetric-biderivation-lie/reproduce.sh`. Local run: exit code 0, about 17 s, outputs match the Open Math OS run: True.

Notes: Executed as cd /tmp/verify-g4-bd18/repo/research/bd18-symmetric-biderivation-lie && timeout 540 bash reproduce.sh. Compiled g++ -O2 check_bd18.cpp and ran SymPy verify_theory.py. Stdout identical to /tmp/omm-loop-derivations-open-questions/bd18-symmetric-biderivation-lie-exact-output.txt; all 23 rows dim SymBiDer=0 and ALL BD-18 FINITE/THEORY SYMBOLIC CHECKS PASSED.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
