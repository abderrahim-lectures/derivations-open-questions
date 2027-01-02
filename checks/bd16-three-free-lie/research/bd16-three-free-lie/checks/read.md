# Coordinator reading check

I read the report `results/bd16-three-free-lie.md` against the local sources:
Bresar--Chebotar--Martindale 2007 Definition 3.1/Lemma 3.3/Corollaries 2.22, 5.12, 5.14, 5.16, 5.18, 5.19; Bresar 2016 Theorem 3.2/Corollary 3.3/Example 4.1 (local copy refs/FItensor_2016.txt); the 2019 source Section 9 p. 22; and Bresar 2023 survey Example 3.33.

Checks made:
- Definitions (3.4), (3.5), (3.6), conditions (a),(b) match BCM exactly, including m=1 convention.
- Theorem 1 uses only F-linearity of L and finite dimensionality of S, with S commutative added only for Lie closure; valid.
- Theorem 2 identifies T_d(F) tensor M_n(R) with T_d(M_n(R)) and applies BCM Cor 2.22 to M_n(R), valid for every unital F-algebra R and every characteristic.
- Theorem 3 uses S=F^r, valid; Corollary 3.1 uses BCM Lemma 3.3(vi), valid.
- Theorem 5 covers abelian and nonabelian nilpotent cases in generated unital envelopes; the central FI and non-standardness are checked line by line; the scope restriction to generated envelopes is stated.
- Theorem 6 certificates are integer identities, hence valid over every field; the unstable-standard-form argument (I empty forces F_j=0 for condition (a), and central condition (b) forces standard form) matches Definition 3.1.
- Theorem 7 and the odd-characteristic degree argument match Lemma 3.3(vii) and the computed census.
- Section 6 does not overclaim sl_3, so_5, sp_4, so_6 or the multilinear checks as proofs.

No gap found in the recorded positive and negative claims. The general BD-16 goal remains open.
